#!/usr/bin/env python3
"""VCA (Mn/In antisite, virtual-crystal) kappa(T) with the rotfix (new) FC3.

Reads the result JSONs under test/fc3_rotfix/results/vca/ produced by
test/figures/kappa_vs_T/jobs_lbte_wigner/run_lbte_wigner.py (--fc3 old|new):

  old-FC3 300 K reproduction (20^3 RTA, VCA):     run_<MAT>_vca_old_m20_rta_T300
  new-FC3 20^3 RTA (ordered and VCA, 9 T):        run_<MAT>_{ordered,vca}_new_m20_rta_T30-...
  new-FC3 VCA LBTE/RTA (14^3 / 12^3):             run_<MAT>_vca_new_m{14,12}_rta-lbte_T...
  new-FC3 VCA coherence (14^3 / 16^3, both):      run_<MAT>_vca_new_m{14,16}_rta-coherence_T...
  new-FC3 20^3 RTA sensitivity (300 K):           run_<MAT>_vca_new_m20_x*_rta_T300

Coherence: SMM19 primary, IBDB19 recorded too. For each T the VCA table has:
  in-plane RTA (20^3), LBTE/RTA, coherence SMM19 (IBDB19 too),
  total = RTA * LBTE/RTA + coherence(SMM19), and kappa_zz rest = 20^3 total minus
  the first Gamma-Z q-point (kappa_zz_decompose.py definition, from the per-mode hdf5).

Outputs: results/vca/vca_summary.json, results/vca/vca_tables.md.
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
VCA = os.path.join(ROOT, "test", "fc3_rotfix", "results", "vca")
CFG = {
    "MnIn2Se4": {"mesh_lbte": 14, "mesh_coh": 14, "poscar": os.path.join(ROOT, "test/MnIn2Se4/fit/POSCAR"),
                 "pmat": [1, 1, 2, -1, -2, -1, 1, 1, 1], "old_ref": 1.4879, "new_ref": 1.72,
                 "x_lit": 0.44, "x_swap": 0.19},
    "Mn2In2Se5": {"mesh_lbte": 12, "mesh_coh": 16, "poscar": os.path.join(ROOT, "Mn2In2Se5/POSCAR_relaxed"),
                  "pmat": [1, 0, 0, 0, 1, 0, 0, 0, 1], "old_ref": 1.4611, "new_ref": 1.58,
                  "x_lit": 0.19, "x_swap": 0.44},
}
T9 = [30.0, 60.0, 100.0, 150.0, 200.0, 300.0, 400.0, 500.0, 700.0]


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


def h5_rest(path, poscar, pmat):
    """kappa per T from a per-mode hdf5: in-plane total, kappa_zz total, first Gamma-Z, rest."""
    rec = reciprocal_rows(poscar, pmat)
    with h5py.File(path, "r") as f:
        mk = np.asarray(f["mode_kappa"], float)
        w = np.asarray(f["weight"], int)
        qp = np.asarray(f["qpoint"], float)
        T = np.asarray(f["temperature"], float)
        kappa = np.asarray(f["kappa"], float)
    n_bz = int(w.sum())
    mk = mk / n_bz
    qc = min_image_cart(qp, rec)
    qn = np.linalg.norm(qc, axis=1)
    qin = np.linalg.norm(qc[:, :2], axis=1)
    on = (qin < 1e-6 * max(qn.max(), 1)) & (qn > 1e-9)
    line = np.where(on)[0]
    line = line[np.argsort(qn[line])]
    first = int(line[0])
    out = {}
    for it, t in enumerate(T):
        kip = 0.5 * (mk[it, :, :, 0] + mk[it, :, :, 1])
        kzz = mk[it, :, :, 2]
        tot_zz = float(kzz.sum())
        first_zz = float(kzz[first].sum())
        out[float(t)] = {
            "inplane": round(float(kip.sum()), 5),
            "kappa_zz_total": round(tot_zz, 5),
            "kappa_zz_first_gamma_z_point": round(first_zz, 5),
            "kappa_zz_rest": round(tot_zz - first_zz, 5),
            "stored_kappa": [round(float(x), 5) for x in kappa[it]],
        }
    return out, [round(float(x), 6) for x in qp[first]]


def find(pattern):
    return sorted(d for d in glob.glob(os.path.join(VCA, pattern)) if os.path.isdir(d))


def load_json(d, mat, case, mesh):
    p = os.path.join(d, f"result_{mat}_{case}_m{mesh}.json")
    return json.load(open(p)) if os.path.isfile(p) else None


def collect(mat, cfg):
    m_l, m_c = cfg["mesh_lbte"], cfg["mesh_coh"]
    out = {"material": mat, "x_literature": cfg["x_lit"], "x_swap": cfg["x_swap"],
           "old_fc3_300K_20cube": None, "rta20_ordered": {}, "rta20_vca": {},
           "vca_20cube_rest": {}, "ordered_20cube_rest": {},
           "lbte_over_rta": {}, "coherence_smm19": {}, "coherence_ibdb19": {},
           "sensitivity": {}, "files": {}}
    # old-FC3 300 K gate
    for d in find(f"run_{mat}_vca_old_m20_rta_T300"):
        j = load_json(d, mat, "vca", 20)
        if j:
            out["old_fc3_300K_20cube"] = {
                "inplane_rta": j["rta"]["population"]["inplane"][0],
                "x": j["vca"]["x"], "fc3_md5": j["fc3_md5"],
                "dir": os.path.basename(d)}
    # new FC3 20^3 RTA (ordered and VCA, 9 T) + rest from hdf5
    for case, key in (("ordered", "rta20_ordered"), ("vca", "rta20_vca")):
        for d in find(f"run_{mat}_{case}_new_m20_rta_T30-*"):
            j = load_json(d, mat, case, 20)
            if not j:
                continue
            for t, v in zip(j["T_K"], j["rta"]["population"]["inplane"]):
                out[key][float(t)] = {"inplane_rta": v}
            h5 = os.path.join(d, f"kappa_{case}_rta_m20.hdf5")
            if os.path.isfile(h5):
                rest, first_q = h5_rest(h5, cfg["poscar"], cfg["pmat"])
                out["vca_20cube_rest" if case == "vca" else "ordered_20cube_rest"] = rest
                out["files"][f"kappa_{case}_rta_m20.hdf5"] = {"md5": md5(h5),
                                                               "size_bytes": os.path.getsize(h5),
                                                               "dir": os.path.basename(d)}
                out["first_gamma_z_qpoint_reduced"] = first_q
    # LBTE/RTA (VCA)
    for d in find(f"run_{mat}_vca_new_m{m_l}_rta-lbte_T*"):
        j = load_json(d, mat, "vca", m_l)
        if not j or "lbte" not in j:
            continue
        rat = j.get("ratios", {}).get("lbte_over_rta", {}).get("inplane")
        if rat is None:
            r = j["rta"]["population"]["inplane"]
            lb = j["lbte"]["population"]["inplane"]
            rat = [b / a for a, b in zip(r, lb)]
        for t, v in zip(j["T_K"], rat):
            out["lbte_over_rta"][float(t)] = v
        out["files"][os.path.basename(d)] = os.path.basename(d)
    # coherence (VCA): 124 14^3, 215 16^3.  SMM19 primary; IBDB19 recorded too.
    # The 4.4.0 SMM19 coherence is invalid for MnIn2Se4 (REPORT §7), so for MnIn2Se4 the
    # SMM19 value comes from the 3.24.0 run (jzzn) and the 4.4.0 IBDB19 value is the 4.4.0
    # cross-check.  For Mn2In2Se5 the 4.4.0 SMM19 is the production choice.
    smm, ibd, srcs = {}, {}, {}
    for d in find(f"run_{mat}_vca_new_m{m_c}_rta-coherence*"):
        j = load_json(d, mat, "vca", m_c)
        if not j or "coherence" not in j:
            continue
        ver = str(j.get("phono3py", "?"))
        tag = "jzzn" if (ver.startswith("3.") or "jzzn" in os.path.basename(d)) else "hanhai"
        srcs.setdefault(tag, {})["phono3py"] = ver
        srcs[tag]["dir"] = os.path.basename(d)
        T = j["T_K"]
        coh = j["coherence"]
        for t, v in zip(T, coh["coherence"]["inplane"]):
            smm.setdefault(tag, {})[float(t)] = v
        if "coherence_IBDB19" in coh:
            for t, v in zip(T, coh["coherence_IBDB19"]["inplane"]):
                ibd.setdefault(tag, {})[float(t)] = v
        r = j.get("rta", {}).get("population", {}).get("inplane")
        if r:
            srcs[tag]["rta_inplane"] = r
        srcs[tag]["smm19_inplane"] = [round(x, 5) for x in coh["coherence"]["inplane"]]
        if "coherence_IBDB19" in coh:
            srcs[tag]["ibdb19_inplane"] = [round(x, 5) for x in coh["coherence_IBDB19"]["inplane"]]
        if "coherence_IBDB19" in coh:
            srcs[tag]["coherence_over_rta_smm19"] = [round(b / a, 4) for a, b in
                                                     zip(r, coh["coherence"]["inplane"])] if r else None
    # primary SMM19: 3.24.0 for MnIn2Se4, 4.4.0 (HanHai) for Mn2In2Se5
    primary = "jzzn" if mat == "MnIn2Se4" else "hanhai"
    for T, v in smm.get(primary, {}).items():
        out["coherence_smm19"][T] = v
    for T, v in ibd.get("hanhai", ibd.get(primary, {})).items():
        out["coherence_ibdb19"][T] = v
    out["coherence_sources"] = srcs
    out["coherence_smm19_source"] = (primary + " (phono3py " +
                                     str(srcs.get(primary, {}).get("phono3py", "?")) + ")")
    out["coherence_ibdb19_source"] = "hanhai (phono3py 4.4.0)" if "hanhai" in ibd else "?"
    if mat == "MnIn2Se4" and "hanhai" in smm:
        out["coherence_smm19_4p4_invalid"] = smm["hanhai"]
    for tag in srcs:
        out["files"][srcs[tag]["dir"]] = srcs[tag]["dir"]
    # sensitivity
    for xkey, xval in (("x_lit", cfg["x_lit"]), ("x_swap", cfg["x_swap"])):
        for d in find(f"run_{mat}_vca_new_m20_x{xval}_rta_T300"):
            j = load_json(d, mat, "vca", 20)
            if j:
                out["sensitivity"][f"x={xval}"] = {
                    "x": j["vca"]["x"],
                    "inplane_rta": j["rta"]["population"]["inplane"][0],
                    "dir": os.path.basename(d)}
    return out


def main():
    summary = {"note": "VCA (Mn/In antisite, virtual crystal) with the rotfix FC3; "
                       "SMM19 primary coherence, IBDB19 also recorded; "
                       "kappa_zz rest = 20^3 total minus first Gamma-Z q-point.",
               "materials": {}}
    for mat, cfg in CFG.items():
        summary["materials"][mat] = collect(mat, cfg)
    json.dump(summary, open(os.path.join(VCA, "vca_summary.json"), "w"), indent=1)
    lines = ["# VCA (Mn/In antisite) kappa with the rotfix FC3", ""]
    # gate
    lines += ["## Old-FC3 reproduction (300 K, 20^3 RTA, in-plane VCA)", "",
              "| material | x | computed | reference | dev | pass (<=1 %) |", "|---|---:|---:|---:|---:|---|"]
    for mat, cfg in CFG.items():
        g = summary["materials"][mat]["old_fc3_300K_20cube"]
        if not g:
            lines.append(f"| {mat} | {cfg['x_lit']} | - | {cfg['old_ref']} | - | missing |")
            continue
        dev = 100 * (g["inplane_rta"] / cfg["old_ref"] - 1)
        lines.append(f"| {mat} | {g['x']} | {g['inplane_rta']:.4f} | {cfg['old_ref']} | {dev:+.3f} % | "
                     f"{'PASS' if abs(dev) <= 1 else 'FAIL'} |")
    # VCA table per material
    for mat, cfg in CFG.items():
        m = summary["materials"][mat]
        lines += ["", f"## {mat}: VCA kappa(T) (new rotfix FC3)", "",
                  f"x = {cfg['x_lit']}; in-plane RTA on 20^3; LBTE/RTA on {cfg['mesh_lbte']}^3; "
                  f"coherence on {cfg['mesh_coh']}^3 (SMM19 primary: {m.get('coherence_smm19_source','?')}; "
                  f"IBDB19: {m.get('coherence_ibdb19_source','?')}); "
                  f"total = RTA x LBTE/RTA + coherence(SMM19); kappa_zz rest on 20^3.", "",
                  "| T (K) | VCA RTA (20^3) | LBTE/RTA | RTA x LBTE/RTA | coherence SMM19 | coherence IBDB19 | total | kappa_zz rest (20^3) |",
                  "|---:|---:|---:|---:|---:|---:|---:|---:|"]
        for t in T9:
            rta = m["rta20_vca"].get(t, {}).get("inplane_rta")
            rat = m["lbte_over_rta"].get(t)
            coh = m["coherence_smm19"].get(t)
            cohi = m["coherence_ibdb19"].get(t)
            rest = m["vca_20cube_rest"].get(t, {}).get("kappa_zz_rest")
            if rta is None:
                continue
            lb = rta * rat if rat is not None else None
            tot = (lb + coh) if (lb is not None and coh is not None) else None
            lines.append("| %.0f | %.4f | %s | %s | %s | %s | %s | %s |" % (
                t, rta,
                "-" if rat is None else "%.4f" % rat,
                "-" if lb is None else "%.4f" % lb,
                "-" if coh is None else "%.4f" % coh,
                "-" if cohi is None else "%.4f" % cohi,
                "-" if tot is None else "%.4f" % tot,
                "-" if rest is None else "%.4f" % rest))
        # ordered 20^3 reference
        if m["rta20_ordered"]:
            lines += ["", f"Ordered 20^3 RTA (same run, for reference): " + ", ".join(
                f"{int(t)} K {m['rta20_ordered'][t]['inplane_rta']:.4f}" for t in sorted(m["rta20_ordered"]))]
        if m["ordered_20cube_rest"]:
            lines += ["", "Ordered 20^3 kappa_zz rest: " + ", ".join(
                f"{int(t)} K {m['ordered_20cube_rest'][t]['kappa_zz_rest']:.4f}"
                for t in sorted(m["ordered_20cube_rest"]))]
        sens = m["sensitivity"]
        if sens:
            lines += ["", "Sensitivity (300 K, 20^3 RTA, in-plane VCA): " + "; ".join(
                f"{k}: {v['inplane_rta']:.4f}" for k, v in sorted(sens.items()))]
    # reference check (new FC3 300 K RTA)
    lines += ["", "## Reference check (new FC3, 300 K, 20^3 RTA in-plane VCA)", "",
              "| material | computed | reference | dev | within 10 % |", "|---|---:|---:|---:|---|"]
    for mat, cfg in CFG.items():
        m = summary["materials"][mat]
        v = m["rta20_vca"].get(300.0, {}).get("inplane_rta")
        if v is None:
            lines.append(f"| {mat} | - | {cfg['new_ref']} | - | missing |")
            continue
        dev = 100 * (v / cfg["new_ref"] - 1)
        lines.append(f"| {mat} | {v:.4f} | {cfg['new_ref']} | {dev:+.2f} % | "
                     f"{'PASS' if abs(dev) <= 10 else 'FAIL'} |")
    open(os.path.join(VCA, "vca_tables.md"), "w").write("\n".join(lines) + "\n")
    # MD5 list of every file under results/vca (hdf5 > 50 MB are recorded but not committed)
    md5lines = []
    for p in sorted(glob.glob(os.path.join(VCA, "**", "*"), recursive=True)):
        if not os.path.isfile(p) or os.path.basename(p) == "MD5SUMS.txt":
            continue
        rel = os.path.relpath(p, VCA)
        big = p.endswith(".hdf5") and os.path.getsize(p) > 50 * 1024 * 1024
        md5lines.append(f"{md5(p)}  {rel}" + (f"  # not committed (>50 MB, {os.path.getsize(p)/1e6:.1f} MB)" if big else ""))
    open(os.path.join(VCA, "MD5SUMS.txt"), "w").write("\n".join(md5lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
