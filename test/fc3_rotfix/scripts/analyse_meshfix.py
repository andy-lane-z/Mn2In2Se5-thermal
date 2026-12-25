#!/usr/bin/env python3
"""Ordered mesh-correction analysis for the rotfix FC3.

Input: RTA runs with new (rotfix) FC3, isotopes on, T = 100 150 200 300 400 500 700 K,
per-mode kappa written:
  MnIn2Se4  30^3  results/ordered_mesh/run_MnIn2Se4_new_m30/kappa-m303030.hdf5
  Mn2In2Se5 32^3  results/ordered_mesh/run_Mn2In2Se5_new_m32/kappa-m323232.hdf5
(or part directories run_<MAT>_new_m<mesh>_partA/_partB if the run was split over two
jobs; their temperatures are merged).  Runs come from
test/fc3_rotfix/jobs/ordered_mesh.sh (run_rta.py --write-kappa) or run_rta.py directly.

For each T: in-plane RTA, kappa_zz total, the first Gamma-Z q-point term and
kappa_zz rest = total - first point (same definition as kappa_zz_decompose.py), and
the per-phonon-branch contributions (mode_kappa summed over q for each band).
hdf5 files > 50 MB are not committed: their MD5 and size are recorded in MD5SUMS.txt.

Outputs in test/fc3_rotfix/results/ordered_mesh/:
  meshfix_summary.json, meshfix_modes_<MAT>_m<mesh>.csv, ordered_mesh_table.md, MD5SUMS.txt
"""
import glob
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
                 "pmat": [1, 1, 2, -1, -2, -1, 1, 1, 1],
                 "fc2": "test/MnIn2Se4/fc2_442_phonon/fc2.hdf5",
                 "fc3": "test/fc3_rotfix/mninse_fc3_rotfix/fc3_MnIn2Se4_rotfix.hdf5",
                 "structure": "test/MnIn2Se4/fit/POSCAR"},
    "Mn2In2Se5": {"mesh": 32, "expect300": 3.369,
                  "poscar": os.path.join(ROOT, "Mn2In2Se5/POSCAR_relaxed"),
                  "pmat": [1, 0, 0, 0, 1, 0, 0, 0, 1],
                  "fc2": "Mn2In2Se5/fc/fc2.hdf5",
                  "fc3": "test/fc3_rotfix/mninse_fc3_rotfix/fc3_Mn2In2Se5_rotfix.hdf5",
                  "structure": "Mn2In2Se5/POSCAR_relaxed",
                  # agreed fallback if the 32^3 runs do not finish: T >= 200 K =
                  # 16^3 RTA(T) x (32^3/16^3 at 300 K = 1.0426); 100 and 150 K blank
                  "fallback": {"ratio": 1.0426,
                               "rta16": "test/fc3_rotfix/results/kappa_inplane_Mn2In2Se5_new.json"}},
}
EXPECTED_T = [100.0, 150.0, 200.0, 300.0, 400.0, 500.0, 700.0]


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


def run_dirs(material, mesh):
    base = os.path.join(OUT, f"run_{material}_new_m{mesh}")
    if os.path.isfile(os.path.join(base, "result.json")):
        return [base]
    parts = sorted(glob.glob(base + "_part*"))
    return [p for p in parts if os.path.isfile(os.path.join(p, "result.json"))]


def analyse(material):
    cfg = CFG[material]
    mesh = cfg["mesh"]
    rec = reciprocal_rows(cfg["poscar"], cfg["pmat"])
    rows_by_t, modes_by_t, h5info, first_q, fc3, fc2 = {}, {}, [], None, None, None
    for d in run_dirs(material, mesh):
        res = json.load(open(os.path.join(d, "result.json")))
        fc3, fc2 = res.get("fc3"), res.get("fc2")
        h5 = os.path.join(d, f"kappa-m{mesh}{mesh}{mesh}.hdf5")
        with h5py.File(h5, "r") as f:
            mk = np.asarray(f["mode_kappa"], float)
            w = np.asarray(f["weight"], int)
            qp = np.asarray(f["qpoint"], float)
            freq = np.asarray(f["frequency"], float)
            kappa = np.asarray(f["kappa"], float)
            T = np.asarray(f["temperature"], float)
        n_bz = int(w.sum())
        mk = mk / n_bz
        qc = min_image_cart(qp, rec)
        qn = np.linalg.norm(qc, axis=1)
        qin = np.linalg.norm(qc[:, :2], axis=1)
        on = (qin < 1e-6 * max(qn.max(), 1)) & (qn > 1e-9)
        line = np.where(on)[0]
        line = line[np.argsort(qn[line])]
        first = int(line[0])
        first_q = [round(float(x), 6) for x in qp[first]]
        wq = w / n_bz
        fmean = (freq * wq[:, None]).sum(axis=0)
        h5info.append({"path": os.path.relpath(h5, ROOT), "size_bytes": os.path.getsize(h5),
                       "md5": md5(h5), "committed": os.path.getsize(h5) <= 50 * 1024 * 1024,
                       "T_K": [float(x) for x in T]})
        for it, t in enumerate(T):
            kip = 0.5 * (mk[it, :, :, 0] + mk[it, :, :, 1])
            kzz = mk[it, :, :, 2]
            tot_ip = float(kip.sum())
            tot_zz = float(kzz.sum())
            first_zz = float(kzz[first].sum())
            rows_by_t[float(t)] = {
                "T_K": float(t), "fallback": False, "inplane_rta": round(tot_ip, 6),
                "kappa_zz_total": round(tot_zz, 6),
                "kappa_zz_first_gamma_z_point": round(first_zz, 6),
                "kappa_zz_rest": round(tot_zz - first_zz, 6),
                "first_over_total": round(first_zz / tot_zz, 4),
                "kappa_xy_stored": [round(float(x), 6) for x in kappa[it, :3]],
                "first_qpoint_reduced": first_q,
                "first_q_cart_invA": round(float(qn[first]), 6),
            }
            b_ip = kip.sum(axis=0)
            b_zz = kzz.sum(axis=0)
            for b in range(len(b_ip)):
                modes_by_t[(float(t), b + 1)] = {
                    "T_K": float(t), "band": b + 1,
                    "mean_freq_THz": round(float(fmean[b]), 4),
                    "inplane": round(float(b_ip[b]), 6),
                    "kappa_zz": round(float(b_zz[b]), 6)}
    # fill temperatures that the runs did not deliver (timeout) with the agreed fallback
    if "fallback" in cfg:
        fb = cfg["fallback"]
        r16 = {}
        if fb.get("rta16"):
            j16 = json.load(open(os.path.join(ROOT, fb["rta16"])))
            r16 = dict(zip(j16["T_K"], j16["RTA"]["inplane"]))
        for t in EXPECTED_T:
            if t in rows_by_t:
                continue
            if t >= 200.0 and t in r16:
                rows_by_t[t] = {
                    "T_K": t, "fallback": True, "fallback_rule": "16^3 RTA(T) x 1.0426 (32^3/16^3 at 300 K)",
                    "inplane_rta": round(r16[t] * fb["ratio"], 6),
                    "kappa_zz_total": None, "kappa_zz_first_gamma_z_point": None,
                    "kappa_zz_rest": None, "first_over_total": None,
                    "note": "fallback (32^3 run did not finish): in-plane from 16^3 RTA x 1.0426; "
                            "32^3 per-mode data (and hence kappa_zz rest) not available"}
            else:
                rows_by_t[t] = {
                    "T_K": t, "fallback": True, "fallback_rule": "left blank (T < 200 K, no fallback)",
                    "inplane_rta": None, "kappa_zz_total": None,
                    "kappa_zz_first_gamma_z_point": None, "kappa_zz_rest": None,
                    "first_over_total": None, "note": "left blank: 32^3 run did not finish"}
    if not rows_by_t:
        raise SystemExit(f"{material}: no ordered-mesh runs found under {OUT}")
    T = sorted(rows_by_t)
    rows = [rows_by_t[t] for t in T]
    modes = [modes_by_t[k] for k in sorted(modes_by_t)]
    out = {
        "material": material, "fc3_set": "new (rotfix)", "method": "RTA, isotopes on",
        "mesh": mesh,
        # actual MD5s of the inputs used (paths relative to the repo root; the
        # cluster run records absolute paths, the MD5s are computed here from the
        # repository copies of the same files)
        "fc3": cfg["fc3"], "fc3_md5": md5(os.path.join(ROOT, cfg["fc3"])),
        "fc2": cfg["fc2"], "fc2_md5": md5(os.path.join(ROOT, cfg["fc2"])),
        "structure": cfg["structure"],
        "structure_md5": md5(os.path.join(ROOT, cfg["structure"])),
        "run_fc3_recorded_by_run": fc3, "run_fc2_recorded_by_run": fc2,
        "T_K": T, "hdf5": h5info,
        "first_gamma_z_qpoint_reduced": first_q, "by_T": rows,
        "expected_300K_inplane": cfg["expect300"],
        "note": "kappa_zz rest = total - first Gamma-Z q-point (same definition as "
                "test/MnIn2Se4/kappa_zz_decompose.py); per-branch values = mode_kappa "
                "summed over q for each band, already weighted/n_bz.",
    }
    i300 = int(np.argmin(np.abs(np.array(T) - 300.0)))
    out["dev_300K_pct"] = round(100 * (rows[i300]["inplane_rta"] / cfg["expect300"] - 1), 3)
    out["pass_300K_0p5pct"] = abs(out["dev_300K_pct"]) <= 0.5
    out["300K_is_fallback"] = bool(rows[i300].get("fallback"))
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
        r300 = next(r for r in out["by_T"] if abs(r["T_K"] - 300) < 1e-6)
        print(f"{mat} m{CFG[mat]['mesh']}: 300 K in-plane {r300['inplane_rta']:.4f} "
              f"(expected {CFG[mat]['expect300']}, {out['dev_300K_pct']:+.3f} %, "
              f"{'PASS' if out['pass_300K_0p5pct'] else 'FAIL'})")
        for h in out["hdf5"]:
            print(f"   hdf5 {h['path']} {h['size_bytes']/1e6:.1f} MB md5 {h['md5']} "
                  f"{'committed' if h['committed'] else 'NOT committed (>50 MB)'}")
    json.dump(summary, open(os.path.join(OUT, "meshfix_summary.json"), "w"), indent=1)
    lines = ["# Ordered mesh correction (new rotfix FC3, RTA, isotopes on)", "",
             "MnIn2Se4 at 30^3, Mn2In2Se5 at 32^3. kappa_zz rest = total minus the first",
             "Gamma-Z q-point (kappa_zz_decompose.py definition). 300 K expected in-plane:",
             "4.517 (MnIn2Se4) and 3.369 (Mn2In2Se5), tolerance 0.5 %.",
             "Rows marked (f) are the agreed fallback if a 32^3 run did not finish:",
             "T >= 200 K = 16^3 RTA(T) x 1.0426 (the 32^3/16^3 ratio at 300 K); 100 and 150 K",
             "are left blank; kappa_zz rest is left blank for fallback rows (no 32^3 per-mode data).", ""]
    for mat in CFG:
        o = summary["materials"][mat]
        lines += [f"## {mat}, mesh {CFG[mat]['mesh']}^3", "",
                  "| T (K) | in-plane RTA | kappa_zz total | first Gamma-Z | kappa_zz rest | rest/total |",
                  "|---:|---:|---:|---:|---:|---:|"]
        def f(v, n=4):
            return "" if v is None else ("%.*f" % (n, v))
        for r in o["by_T"]:
            mark = " (f)" if r.get("fallback") else ""
            rt = "" if r["kappa_zz_rest"] is None else "%.1f%%" % (
                100 * r["kappa_zz_rest"] / r["kappa_zz_total"])
            lines.append("| %.0f%s | %s | %s | %s | %s | %s |" % (
                r["T_K"], mark, f(r["inplane_rta"]), f(r["kappa_zz_total"]),
                f(r["kappa_zz_first_gamma_z_point"]), f(r["kappa_zz_rest"]), rt))
        r300 = [r for r in o["by_T"] if abs(r["T_K"] - 300) < 1e-6][0]
        h5txt = "; ".join(f"hdf5 MD5 `{h['md5']}` ({h['size_bytes']/1e6:.1f} MB, "
                          f"{'committed' if h['committed'] else 'not committed'})" for h in o["hdf5"]) or "no per-mode hdf5"
        fbrows = [r for r in o["by_T"] if r.get("fallback")]
        extra = ""
        if fbrows:
            extra = (" Fallback rows (f): " + "; ".join(
                f"{int(r['T_K'])} K {r['fallback_rule']}" for r in fbrows) + ".")
        lines += ["", f"300 K in-plane {r300['inplane_rta']:.4f} vs expected "
                      f"{o['expected_300K_inplane']} ({o['dev_300K_pct']:+.3f} %, "
                      f"{'PASS' if o['pass_300K_0p5pct'] else 'FAIL'}"
                      f"{'; fallback value, by construction' if o.get('300K_is_fallback') else ''}); "
                      f"per-branch data: `{os.path.basename(o['modes_csv'])}`; {h5txt}.{extra}",
                  f"Inputs: FC3 `{o['fc3']}` MD5 `{o['fc3_md5']}`; FC2 `{o['fc2']}` MD5 "
                  f"`{o['fc2_md5']}`; structure `{o['structure']}` MD5 `{o['structure_md5']}`.", ""]
    open(os.path.join(OUT, "ordered_mesh_table.md"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    md5lines = []
    for mat in CFG:
        o = summary["materials"][mat]
        for rel in [o["modes_csv"], "meshfix_summary.json", "ordered_mesh_table.md"]:
            md5lines.append(f"{md5(os.path.join(OUT, os.path.basename(rel)))}  {os.path.basename(rel)}")
        for h in o["hdf5"]:
            md5lines.append(f"{h['md5']}  {os.path.basename(h['path'])}" +
                            ("" if h["committed"] else f"  # not committed (>50 MB, {h['size_bytes']/1e6:.1f} MB), kept at {os.path.dirname(h['path'])}"))
    md5lines = list(dict.fromkeys(md5lines))
    open(os.path.join(OUT, "MD5SUMS.txt"), "w").write("\n".join(md5lines) + "\n")


if __name__ == "__main__":
    main()
