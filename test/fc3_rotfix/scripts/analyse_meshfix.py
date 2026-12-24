#!/usr/bin/env python3
"""Ordered mesh-correction analysis for the rotfix FC3.

Input: RTA runs with new (rotfix) FC3, isotopes on, T = 100 150 200 300 400 500 700 K,
per-mode kappa written:
  MnIn2Se4  30^3  results/ordered_mesh/run_MnIn2Se4_new_m30/kappa-m303030.hdf5
  Mn2In2Se5 32^3  results/ordered_mesh/run_Mn2In2Se5_new_m32/kappa-m323232.hdf5
written by test/fc3_rotfix/jobs/ordered_mesh.sh (run_rta.py --write-kappa).

For each T it reports in-plane RTA, kappa_zz total, the first Gamma-Z q-point term and
kappa_zz rest = total - first point (same definition as test/MnIn2Se4/kappa_zz_decompose.py),
and the per-phonon-branch contributions (mode_kappa summed over q for each band).
The hdf5 (> 50 MB) is not committed: its MD5 and size are recorded in MD5SUMS.txt.

Outputs in test/fc3_rotfix/results/ordered_mesh/:
  meshfix_summary.json
  meshfix_modes_<MAT>_m<mesh>.csv
  ordered_mesh_table.md
  MD5SUMS.txt
"""
import hashlib
import json
import os

import h5py
import numpy as np
from phonopy.interface.vasp import read_vasp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT = os.path.join(ROOT, "test", "fc3_rotfix", "results", "ordered_mesh")
CFG = {
    "MnIn2Se4": {"mesh": 30, "expect300": 4.517,
                 "poscar": os.path.join(ROOT, "test/MnIn2Se4/fit/POSCAR"),
                 "pmat": [1, 1, 2, -1, -2, -1, 1, 1, 1]},
    "Mn2In2Se5": {"mesh": 32, "expect300": 3.369,
                  "poscar": os.path.join(ROOT, "Mn2In2Se5/POSCAR_relaxed"),
                  "pmat": [1, 0, 0, 0, 1, 0, 0, 0, 1]},
}
T_EVAL = [100.0, 150.0, 200.0, 300.0, 400.0, 500.0, 700.0]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for blk in iter(lambda: f.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def reciprocal_rows(poscar, pmat):
    cell = read_vasp(poscar)
    lat_p = (np.asarray(cell.cell).T @ np.reshape(pmat, (3, 3))).T
    return np.linalg.inv(lat_p).T


def min_image_cart(q_red, rec):
    q = np.asarray(q_red, float)
    q = q - np.round(q)
    shifts = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
    cand = (q[:, None, :] + shifts[None]) @ rec
    best = np.argmin(np.linalg.norm(cand, axis=2), axis=1)
    return cand[np.arange(len(q)), best]


def analyse(material):
    cfg = CFG[material]
    mesh = cfg["mesh"]
    d = os.path.join(OUT, f"run_{material}_new_m{mesh}")
    h5 = os.path.join(d, f"kappa-m{mesh}{mesh}{mesh}.hdf5")
    res = json.load(open(os.path.join(d, "result.json")))
    T = np.asarray(res["T_K"], float)
    with h5py.File(h5, "r") as f:
        mk = np.asarray(f["mode_kappa"], float)          # (nT, nir, nb, 6)
        w = np.asarray(f["weight"], int)
        qpoint = np.asarray(f["qpoint"], float)
        freq = np.asarray(f["frequency"], float)          # (nir, nb)
        kappa = np.asarray(f["kappa"], float)             # (nT, 6)
        temp = np.asarray(f["temperature"], float)
    n_bz = int(w.sum())
    mk = mk / n_bz                                        # weighted mode kappa
    rec = reciprocal_rows(cfg["poscar"], cfg["pmat"])
    qc = min_image_cart(qpoint, rec)
    qn = np.linalg.norm(qc, axis=1)
    q_inplane = np.linalg.norm(qc[:, :2], axis=1)
    on_line = (q_inplane < 1e-6 * max(qn.max(), 1)) & (qn > 1e-9)
    line = np.where(on_line)[0]
    line = line[np.argsort(qn[line])]
    first = int(line[0])
    wq = w / n_bz
    fmean = (freq * wq[:, None]).sum(axis=0)              # weighted mean frequency per band (THz)

    rows = []
    modes = []
    for it, t in enumerate(T):
        kip = 0.5 * (mk[it, :, :, 0] + mk[it, :, :, 1])
        kzz = mk[it, :, :, 2]
        tot_ip = float(kip.sum())
        tot_zz = float(kzz.sum())
        first_zz = float(kzz[first].sum())
        rest = tot_zz - first_zz
        rows.append({
            "T_K": float(t),
            "inplane_rta": round(tot_ip, 6),
            "kappa_zz_total": round(tot_zz, 6),
            "kappa_zz_first_gamma_z_point": round(first_zz, 6),
            "kappa_zz_rest": round(rest, 6),
            "first_over_total": round(first_zz / tot_zz, 4),
            "kappa_xy_stored": [round(float(x), 6) for x in kappa[it, :3]],
            "first_qpoint_reduced": [round(float(x), 6) for x in qpoint[first]],
            "first_q_cart_invA": round(float(qn[first]), 6),
        })
        b_ip = kip.sum(axis=0)                            # per band
        b_zz = kzz.sum(axis=0)
        for b in range(len(b_ip)):
            modes.append({"T_K": float(t), "band": b + 1,
                          "mean_freq_THz": round(float(fmean[b]), 4),
                          "inplane": round(float(b_ip[b]), 6),
                          "kappa_zz": round(float(b_zz[b]), 6)})
    out = {
        "material": material, "fc3_set": "new (rotfix)", "method": "RTA, isotopes on",
        "mesh": mesh,
        "fc3": res.get("fc3"), "fc3_md5": res.get("fc3") and None,
        "fc2": res.get("fc2"),
        "T_K": [float(x) for x in T],
        "hdf5": {"path": os.path.relpath(h5, ROOT), "size_bytes": os.path.getsize(h5),
                 "md5": md5(h5), "committed": False},
        "result_json_md5": md5(os.path.join(d, "result.json")),
        "first_gamma_z_qpoint_reduced": [round(float(x), 6) for x in qpoint[first]],
        "by_T": rows,
        "expected_300K_inplane": cfg["expect300"],
        "note": "kappa_zz rest = total - first Gamma-Z q-point (same definition as "
                "test/MnIn2Se4/kappa_zz_decompose.py); per-branch values = mode_kappa "
                "summed over q for each band, already weighted/n_bz.",
    }
    i300 = int(np.argmin(np.abs(T - 300.0)))
    out["dev_300K_pct"] = round(100 * (rows[i300]["inplane_rta"] / cfg["expect300"] - 1), 3)
    out["pass_300K_0p5pct"] = abs(out["dev_300K_pct"]) <= 0.5
    csv = os.path.join(OUT, f"meshfix_modes_{material}_m{mesh}.csv")
    with open(csv, "w") as f:
        f.write("T_K,band,mean_freq_THz,inplane,kappa_zz\n")
        for m in modes:
            f.write("%.0f,%d,%.4f,%.6f,%.6f\n" % (m["T_K"], m["band"], m["mean_freq_THz"],
                                                  m["inplane"], m["kappa_zz"]))
    out["modes_csv"] = os.path.relpath(csv, ROOT)
    out["modes_csv_md5"] = md5(csv)
    return out, modes


def main():
    os.makedirs(OUT, exist_ok=True)
    summary = {"materials": {}}
    for mat in CFG:
        out, modes = analyse(mat)
        summary["materials"][mat] = out
        print(f"{mat} m{CFG[mat]['mesh']}: 300 K in-plane {out['by_T'][3]['inplane_rta']:.4f} "
              f"(expected {CFG[mat]['expect300']}, {out['dev_300K_pct']:+.3f} %, "
              f"{'PASS' if out['pass_300K_0p5pct'] else 'FAIL'}); hdf5 "
              f"{out['hdf5']['size_bytes']/1e6:.1f} MB md5 {out['hdf5']['md5']}")
    sp = os.path.join(OUT, "meshfix_summary.json")
    json.dump(summary, open(sp, "w"), indent=1)
    # markdown table
    lines = ["# Ordered mesh correction (new rotfix FC3, RTA, isotopes on)", "",
             "MnIn2Se4 at 30^3, Mn2In2Se5 at 32^3. kappa_zz rest = total minus the first",
             "Gamma-Z q-point (kappa_zz_decompose.py definition).", ""]
    for mat in CFG:
        o = summary["materials"][mat]
        lines += [f"## {mat}, mesh {CFG[mat]['mesh']}^3", "",
                  "| T (K) | in-plane RTA | kappa_zz total | first Gamma-Z | kappa_zz rest | rest/total |",
                  "|---:|---:|---:|---:|---:|---:|"]
        for r in o["by_T"]:
            lines.append("| %.0f | %.4f | %.4f | %.4f | %.4f | %.1f%% |" % (
                r["T_K"], r["inplane_rta"], r["kappa_zz_total"],
                r["kappa_zz_first_gamma_z_point"], r["kappa_zz_rest"],
                100 * r["kappa_zz_rest"] / r["kappa_zz_total"]))
        lines += ["", f"300 K in-plane {o['by_T'][3]['inplane_rta']:.4f} vs expected "
                      f"{o['expected_300K_inplane']} ({o['dev_300K_pct']:+.3f} %, "
                      f"{'PASS' if o['pass_300K_0p5pct'] else 'FAIL'}); per-branch data: "
                      f"`{os.path.basename(o['modes_csv'])}`; hdf5 MD5 "
                      f"`{o['hdf5']['md5']}` ({o['hdf5']['size_bytes']/1e6:.1f} MB, not committed).", ""]
    open(os.path.join(OUT, "ordered_mesh_table.md"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    # MD5SUMS for the committed artefacts + the (not committed) hdf5
    md5lines = []
    for mat in CFG:
        o = summary["materials"][mat]
        for rel in [o["modes_csv"], "meshfix_summary.json", "ordered_mesh_table.md"]:
            md5lines.append(f"{md5(os.path.join(ROOT, rel))}  {os.path.basename(rel)}")
        md5lines.append(f"{o['hdf5']['md5']}  {os.path.basename(o['hdf5']['path'])}  # not committed (>{50} MB) kept in {os.path.dirname(o['hdf5']['path'])}")
    open(os.path.join(OUT, "MD5SUMS.txt"), "w").write("\n".join(md5lines) + "\n")


if __name__ == "__main__":
    main()
