#!/usr/bin/env python3
'''Analyse the bond-length-splitting Gamma-phonon test (first step).

Reuses analyse.py's read_outcar, check_run, gamma_modes, and the same force-constant
construction (displaced forces minus ref forces, central differences, translational
invariance). Modes are tracked by eigenvectors, not by index:
  doublet subspace overlap  S = 1/2 * sum_{i in ref doublet} sum_{j in candidate pair} |<e_i|e_j>|^2
  (S < 0.9 -> all candidates are listed, no forced match).

  python analyse_split.py --repo <clone> --work <workdir> [--prev-work <spin_phonon_gamma_run>]
Writes <workdir>/results_split.json and prints the log.
'''
import argparse, json, sys
from pathlib import Path

import numpy as np
import h5py
import phonopy
from phonopy.interface.vasp import read_vasp

N_ACOUSTIC = 3
NOISE_WIN = 3.0          # doublets below this frequency define the noise
DBL_TOL = 0.05           # modes closer than this form a candidate doublet
S_MIN = 0.90             # required subspace overlap for a forced match
PATH_215 = [("215_l0.0_FM", 0.0), ("215_l0.5_FM", 0.5), ("215_l1.5_FM", 1.5)]   # + prev FM = 1.0
PATH_124 = [("124_d0.0000_FM", 0.0), ("124_d0.0589_FM", 0.0589), ("124_d0.1177_FM", 0.1177)]


def _mn_se_bonds(cell, mn_index):
    lat = np.array(cell.cell, float); frac = np.array(cell.scaled_positions, float)
    d = []
    for j, s in enumerate(cell.symbols):
        if s != "Se": continue
        for n1 in (-1, 0, 1):
            for n2 in (-1, 0, 1):
                for n3 in (-1, 0, 1):
                    d.append(float(np.linalg.norm((frac[j] + np.array([n1, n2, n3]) - frac[mn_index]) @ lat)))
    return sorted(d)[:6]


def _imp(repo):
    sys.path.insert(0, str(repo / "dft" / "spin_phonon_gamma"))
    import analyse as A
    return A


def compute_config(A, work, name, extra_dirs=None):
    '''Gamma modes of one configuration: ref info, checks, frequencies, eigenvectors.'''
    d = work / name
    natom = 9 if name.startswith("215") or name in ("FM", "AFM") else 7
    man = json.load(open(d / "displacements.json"))
    disps = man["displacements"]; mag = man["magmom"]
    cell = read_vasp(str(d / "ref" / "POSCAR"))
    assert len(cell.symbols) == natom, (name, len(cell.symbols))
    ref = A.read_outcar(d / "ref" / "OUTCAR", natom)
    probs = []
    A.check_run(ref, mag, f"{name}/ref", probs)
    forces = []
    for k in range(1, len(disps) + 1):
        r = A.read_outcar(d / f"disp-{k:03d}" / "OUTCAR", natom)
        A.check_run(r, mag, f"{name}/disp-{k:03d}", probs)
        if "forces" not in r:
            probs.append(f"{name}/disp-{k:03d}: no forces")
            forces.append(np.zeros((natom, 3)))
        else:
            forces.append(r["forces"] - ref["forces"])
    w, e = A.gamma_modes(cell, disps, forces)
    return {"name": name, "natom": natom, "w": w, "e": e, "ref": ref, "probs": probs,
            "cell": cell, "magmom": mag}


def doublets(w):
    out = []
    i = N_ACOUSTIC
    while i < len(w) - 1:
        if abs(w[i + 1] - w[i]) < DBL_TOL:
            out.append((i, i + 1)); i += 2
        else:
            i += 1
    return out


def noise_of(w):
    return max((abs(w[j] - w[i]) for i, j in doublets(w) if 0.5 * (w[i] + w[j]) < NOISE_WIN), default=0.0)


def track_pair(wr, er, i0, ws, es):
    '''Track a reference doublet (i0, i0+1) in another structure by 2-dim subspace overlap.'''
    o = np.abs(er[:, i0:i0 + 2].conj().T @ es) ** 2          # (2, n_modes)
    cands = []
    for p in range(N_ACOUSTIC, len(ws) - 1):
        for q in range(p + 1, len(ws)):
            S = 0.5 * (o[:, p].sum() + o[:, q].sum())
            cands.append((float(S), p, q))
    cands.sort(reverse=True)
    S, p, q = cands[0]
    res = {"S": round(S, 4), "matched": bool(S >= S_MIN),
           "branches_THz": [round(float(ws[p]), 4), round(float(ws[q]), 4)],
           "mean_THz": round(float(0.5 * (ws[p] + ws[q])), 4),
           "splitting_THz": round(float(abs(ws[q] - ws[p])), 4)}
    if S < S_MIN:
        res["candidates"] = [{"S": round(c[0], 4), "modes": [c[1], c[2]],
                              "freq_THz": [round(float(ws[c[1]]), 4), round(float(ws[c[2]]), 4)]}
                             for c in cands[:5]]
    return res


def track_single(wr, er, i0, ws, es):
    o = np.abs(er[:, i0].conj().T @ es) ** 2
    j = int(np.argmax(o))
    return {"S": round(float(o[j]), 4), "matched": bool(o[j] >= S_MIN),
            "freq_THz": round(float(ws[j]), 4), "mode": j}


def nearest_pair(w, target):
    '''index i of the mode nearest target such that (i, i+1) is a doublet; fallback nearest.'''
    i = int(np.argmin(abs(w - target)))
    for a, b in doublets(w):
        if a == i or b == i:
            return a
    return i


def fc2_modes(repo):
    d = repo / "test" / "MnIn2Se4" / "fc2_442_phonon"
    cell = read_vasp(str(d / "POSCAR"))
    with h5py.File(d / "fc2.hdf5") as f:
        fc = f["force_constants"][()]
    ph = phonopy.Phonopy(cell, np.diag([4, 4, 2]), primitive_matrix=np.eye(3), is_symmetry=False)
    ph.force_constants = fc
    ph.run_qpoints([[0, 0, 0]], with_eigenvectors=True)
    return np.array(ph.qpoints.frequencies[0]), np.array(ph.qpoints.eigenvectors[0])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True); ap.add_argument("--work", required=True)
    ap.add_argument("--prev-work", default=None, help="previous spin_phonon_gamma_run (FM/AFM, lambda=1)")
    a = ap.parse_args()
    repo, work = Path(a.repo).resolve(), Path(a.work)
    prev = Path(a.prev_work) if a.prev_work else None
    if prev is not None and not prev.exists():
        raise SystemExit(f"--prev-work {prev} does not exist (need FM/AFM OUTCARs of the lambda=1 reference)")
    A = _imp(repo)
    log = []
    def P(*xs):
        s = " ".join(str(x) for x in xs); log.append(s); print(s)
    man = json.load(open(work / "manifest.json"))
    P("=== bond-length-splitting Gamma-phonon analysis")
    P("configs:", ", ".join(man["configs"]))
    P("config           short/long Mn-Se (A)")
    for n, c in man["configs"].items():
        P(f"  {n:16s} {c['bonds_short_A'][0]:.4f} / {c['bonds_long_A'][0]:.4f}  (delta_bond = {c['bonds_long_A'][0]-c['bonds_short_A'][0]:+.4f} A)")

    # ---------------- compute all configurations
    cfgs = {}
    for n in man["configs"]:
        cfgs[n] = compute_config(A, work, n)
    if prev is not None:
        for n in ("FM", "AFM"):
            cfgs[n] = compute_config(A, prev, n)
    probs = []
    for n, c in cfgs.items():
        probs += c["probs"]
    if probs:
        P("PROBLEMS:", *probs, sep="\n  ")

    for n, c in cfgs.items():
        P(f"--- {n}: E={c['ref']['energy_eV']:.7f} eV  M_tot={c['ref']['total_magnetization']:.4f}  "
          f"m(Mn)={[round(x,3) for x in c['ref']['site_moments'][:c['natom'] if c['natom']==7 else 2]]}  "
          f"n_el={c['ref']['n_elec_steps']}")
        P(f"    Gamma (THz): " + " ".join(f"{x:.4f}" for x in c["w"]))

    # ---------------- 124: check delta=0 against the existing 4x4x2 FC2
    P("")
    P("=== 124 delta=0 vs existing 4x4x2 FC2 Gamma frequencies (expect within 3 %)")
    w_fc2, e_fc2 = fc2_modes(repo)
    c0 = cfgs["124_d0.0000_FM"]
    opt_fc2 = [i for i in range(N_ACOUSTIC, len(w_fc2))]
    cmp_rows = []; worst = 0.0; gate_idx = []
    for i in opt_fc2:
        # match via overlap (doublet-aware: single-mode max overlap is enough for a listing)
        o = np.abs(e_fc2[:, i].conj().T @ c0["e"]) ** 2
        j = int(np.argmax(o))
        rel = abs(c0["w"][j] - w_fc2[i]) / w_fc2[i]
        cmp_rows.append({"fc2_THz": round(float(w_fc2[i]), 4), "new_THz": round(float(c0["w"][j]), 4),
                         "rel_diff": round(float(rel), 5), "overlap": round(float(o[j]), 4)})
        for tgt in (2.244, 2.848, 4.190, 5.007):
            if abs(w_fc2[i] - tgt) < 0.01:
                gate_idx.append(len(cmp_rows) - 1)
    for r in cmp_rows:
        P(f"  FC2 {r['fc2_THz']:8.4f}  new {r['new_THz']:8.4f}  diff {100*r['rel_diff']:+6.2f} %  overlap {r['overlap']:.3f}")
    gate_max = max((cmp_rows[k]["rel_diff"] for k in gate_idx), default=0.0)
    P(f"  modes at 2.244/2.848/4.190/5.007 (FC2): max |diff| = {100*gate_max:.2f} % -> " + ("OK (<=3 %)" if gate_max <= 0.03 else "FAIL (>3 %) -> STOP"))
    if gate_max > 0.03:
        probs.append(f"124 delta=0 vs FC2 gate failed: {100*gate_max:.2f} % > 3 %")
    # identify the ~2.85 THz Eg doublet in delta=0
    i124 = nearest_pair(c0["w"], 2.848)
    P(f"  124 tracked Eg doublet at delta=0: modes {i124},{i124+1} = {c0['w'][i124]:.4f}, {c0['w'][i124+1]:.4f} THz")
    track124 = [{"config": "124_d0.0000_FM", "delta_A": 0.0,
                 "S": 1.0, "matched": True,
                 "branches_THz": [round(float(c0["w"][i124]), 4), round(float(c0["w"][i124 + 1]), 4)],
                 "mean_THz": round(float(0.5 * (c0["w"][i124] + c0["w"][i124 + 1])), 4),
                 "splitting_THz": round(float(abs(c0["w"][i124 + 1] - c0["w"][i124])), 4)}]
    for n, dl in PATH_124[1:]:
        tr = track_pair(c0["w"], c0["e"], i124, cfgs[n]["w"], cfgs[n]["e"]); tr.update({"config": n, "delta_A": dl})
        track124.append(tr)

    # ---------------- 215: track from lambda=1 (previous FM run)
    track215 = {}; track215_partner = {}
    if "FM" in cfgs:
        ref = cfgs["FM"]
        w1, e1 = ref["w"], ref["e"]
        targets = {"Eg": (1.536, True), "Eu": (2.466, True), "A1g": (1.738, False)}
        for tname, (tval, is_pair) in targets.items():
            P("")
            if is_pair:
                i0 = nearest_pair(w1, tval); i1 = i0 + 1
                P(f"=== 215 {tname} tracked from lambda=1 (prev FM): doublet modes {i0},{i1} = {w1[i0]:.4f}, {w1[i1]:.4f} THz")
                row = [{"config": "FM (lambda=1)", "lambda": 1.0, "S": 1.0, "matched": True,
                        "branches_THz": [round(float(w1[i0]), 4), round(float(w1[i1]), 4)],
                        "mean_THz": round(float(0.5 * (w1[i0] + w1[i1])), 4),
                        "splitting_THz": round(float(abs(w1[i1] - w1[i0])), 4)}]
                for n, lam in PATH_215:
                    tr = track_pair(w1, e1, i0, cfgs[n]["w"], cfgs[n]["e"]); tr.update({"config": n, "lambda": lam})
                    row.append(tr)
                row.sort(key=lambda r: r["lambda"])
                track215[tname] = row
                for r in row:
                    P(f"  lambda={r['lambda']:<4} {r['config']:16s} {r['branches_THz']}  mean={r['mean_THz']:.4f}  split={r['splitting_THz']:.4f}  S={r['S']:.3f} {'OK' if r['matched'] else 'MATCH<0.9'}"
                      + ("" if r["matched"] else "  candidates: " + str(r.get("candidates"))))
            else:
                i0 = int(np.argmin(abs(w1 - tval)))
                P(f"=== 215 {tname} (singlet) tracked from lambda=1 (prev FM): mode {i0} = {w1[i0]:.4f} THz")
                row = [{"config": "FM (lambda=1)", "lambda": 1.0, "S": 1.0, "matched": True,
                        "freq_THz": round(float(w1[i0]), 4), "mode": i0}]
                for n, lam in PATH_215:
                    tr = track_single(w1, e1, i0, cfgs[n]["w"], cfgs[n]["e"]); tr.update({"config": n, "lambda": lam})
                    tr["mean_THz"] = tr["freq_THz"]
                    row.append(tr)
                row.sort(key=lambda r: r["lambda"])
                track215[tname] = row
                for r in row:
                    P(f"  lambda={r['lambda']:<4} {r['config']:16s} {r['freq_THz']:.4f} THz  S={r['S']:.3f} {'OK' if r['matched'] else 'MATCH<0.9'}  mode={r.get('mode')}")
        # AFM: lambda=1 (prev AFM) -> 0.5
        if "AFM" in cfgs:
            wa = cfgs["AFM"]["w"]; ea = cfgs["AFM"]["e"]
            ia = nearest_pair(wa, 1.490)
            P("")
            P(f"=== 215 AFM Eg tracked from lambda=1 (prev AFM): modes {ia},{ia+1} = {wa[ia]:.4f}, {wa[ia+1]:.4f} THz")
            row = [{"config": "AFM (lambda=1)", "lambda": 1.0, "S": 1.0, "matched": True,
                    "branches_THz": [round(float(wa[ia]), 4), round(float(wa[ia + 1]), 4)],
                    "mean_THz": round(float(0.5 * (wa[ia] + wa[ia + 1])), 4),
                    "splitting_THz": round(float(abs(wa[ia + 1] - wa[ia])), 4)}]
            tr = track_pair(wa, ea, ia, cfgs["215_l0.5_AFM"]["w"], cfgs["215_l0.5_AFM"]["e"])
            tr.update({"config": "215_l0.5_AFM", "lambda": 0.5}); row.append(tr); row.sort(key=lambda r: r["lambda"])
            track215_partner["AFM_Eg"] = row
            for r in row:
                P(f"  lambda={r['lambda']:<4} {r['config']:16s} {r['branches_THz']}  mean={r['mean_THz']:.4f}  split={r['splitting_THz']:.4f}  S={r['S']:.3f} {'OK' if r['matched'] else 'MATCH<0.9'}")

    # ---------------- noise & criteria
    noise_all = {n: round(float(noise_of(c["w"])), 4) for n, c in cfgs.items()}
    noise = max(noise_all.values())
    P("")
    P(f"=== noise: max doublet splitting below {NOISE_WIN} THz over all structures = {noise:.4f} THz")
    P("  per structure: " + ", ".join(f"{n}: {v:.4f}" for n, v in noise_all.items()))

    crit = {}
    def mono(row, key="mean_THz"):
        vals = [r[key] for r in row]
        diffs = [vals[i] - vals[i + 1] for i in range(len(vals) - 1)]
        return all(d > 5.0 * noise for d in diffs), diffs
    if "Eg" in track215:
        row = track215["Eg"]
        ok, diffs = mono(row)
        crit["215_Eg_monotone_decreasing_diff_gt_5x_noise"] = {
            "成立": bool(ok and all(r["matched"] for r in row)),
            "values_THz": [r["mean_THz"] for r in row],
            "adjacent_diffs_THz": [round(float(d), 4) for d in diffs],
            "5x_noise_THz": round(5.0 * noise, 4)}
    row = track124
    ok, diffs = mono(row)
    crit["124_Eg_monotone_decreasing_diff_gt_5x_noise"] = {
        "成立": bool(ok and all(r["matched"] for r in row)),
        "values_THz": [r["mean_THz"] for r in row],
        "adjacent_diffs_THz": [round(float(d), 4) for d in diffs],
        "5x_noise_THz": round(5.0 * noise, 4)}
    if "AFM_Eg" in track215_partner:
        row = track215_partner["AFM_Eg"]
        v05 = [r for r in row if r["lambda"] == 0.5][0]["mean_THz"]
        v1 = [r for r in row if r["lambda"] == 1.0][0]["mean_THz"]
        crit["215_AFM_Eg_lambda0.5_gt_lambda1"] = {"成立": bool(v05 > v1), "lambda0.5_THz": v05, "lambda1_THz": v1}
    P("")
    P("=== criteria (fixed in advance)")
    for k, v in crit.items():
        P(f"  {k}: " + json.dumps(v, ensure_ascii=False))

    # ---------------- nu^2 vs bond-length difference table
    P("")
    P("=== tracked mode frequency and nu^2 vs bond-length difference (long - short)")
    bond = {}
    for n, c in man["configs"].items():
        bond[n] = c["bonds_long_A"][0] - c["bonds_short_A"][0]
    for n in ("FM", "AFM"):
        if n in cfgs:
            d = sorted(float(x) for x in _mn_se_bonds(cfgs[n]["cell"], 0))
            bond[n] = d[3] - d[0]
    for tname in ("Eg", "Eu", "A1g"):
        if tname not in track215: continue
        P(f" 215 {tname}:")
        for r in track215[tname]:
            n = r["config"].split(" ")[0]; db = bond.get(n)
            nu = r.get("mean_THz", r.get("freq_THz")); extra = "" if tname != "A1g" else " (singlet)"
            P(f"   lambda={r['lambda']:<4} {r['config']:16s} nu={nu:.4f} THz  nu^2={nu**2:.4f}  d_bond={'' if db is None else f'{db:+.4f}'} A{extra}")
    P(" 124 Eg:")
    for r in track124:
        db = bond.get(r["config"])
        P(f"   delta={r['delta_A']:<7} {r['config']:16s} nu={r['mean_THz']:.4f} THz  nu^2={r['mean_THz']**2:.4f}  d_bond={'' if db is None else f'{db:+.4f}'} A")

    out = {"manifest": man, "ref": {n: {"energy_eV": c["ref"]["energy_eV"],
                                        "total_magnetization": c["ref"]["total_magnetization"],
                                        "site_moments": [float(x) for x in c["ref"]["site_moments"][:c["natom"]]],
                                        "mn1_Fz": float(c["ref"]["forces"][0, 2]),
                                        "mn2_Fz": (float(c["ref"]["forces"][1, 2]) if c["natom"] == 9 else None),
                                        "n_elec_steps": c["ref"]["n_elec_steps"]}
                                    for n, c in cfgs.items()},
           "gamma_THz": {n: [round(float(x), 4) for x in c["w"]] for n, c in cfgs.items()},
           "noise_THz": noise, "noise_per_structure": noise_all,
           "fc2_124_comparison": cmp_rows, "fc2_124_gate_max_rel_diff": gate_max,
           "track_215": track215, "track_215_AFM": track215_partner, "track_124": track124,
           "criteria": crit, "problems": probs}
    (work / "results_split.json").write_text(json.dumps(out, indent=1, ensure_ascii=False))
    (work / "analyse_split.log").write_text("\n".join(log) + "\n")
    if probs:
        P(""); P("!! PROBLEMS: " + "; ".join(probs))
        sys.exit(1)


if __name__ == "__main__":
    main()
