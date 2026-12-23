#!/usr/bin/env python3
'''Fit the 9-frame supercell FC2 of lambda=0.0 and 0.5 (Mn2In2Se5, 4x4x1, 144 atoms) and check it.

  python analyse_split_fc2.py --repo <clone> --work <split_fc2 run dir> --step1-work <split_gamma run dir>

Reuses dft/spin_disorder_fc2/analyse.py (read_outcar, check_run, fit_fc2, predict, rel_rms,
new_ph) and dft/split_gamma/analyse_split.py (eigenvector tracking of the 9-atom modes).
- forces: displaced OUTCAR minus the same set's ref; all 9 FM_ctl frames (-frame 1 included);
- fit residual = rel_rms(predict(fc, U), F); even/odd = rms((F1+F9)/2)/rms((F1-F9)/2);
- Gamma frequencies of the fitted FC2, Eg/Eu tracked by eigenvector from step 1 (gate <= 2 %);
- writes the fitted FC2 and the difference FC2 prod + (fit - FM_ctl) to <work>/results/.
Writes <work>/results_split_fc2.json and <work>/analyse_split_fc2.log.
'''
import argparse, json, sys
from pathlib import Path

import numpy as np
import h5py
from phonopy.file_IO import write_force_constants_to_hdf5

SETS = ["l0.0", "l0.5"]
STEP1 = {"l0.0": {"name": "215_l0.0_FM", "Eg": 1.7434, "Eu": 2.8993},
         "l0.5": {"name": "215_l0.5_FM", "Eg": 1.6529, "Eu": 2.7408}}
FM_CTL_FC2 = "dft/spin_disorder_fc2/results/fc2_FM_ctl.hdf5"
PROD_FC2 = "Mn2In2Se5/fc/fc2.hdf5"


def read_fc(path, key=None):
    with h5py.File(path) as f:
        k = key if key else ("force_constants" if "force_constants" in f else "fc2")
        return f[k][()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True); ap.add_argument("--work", required=True)
    ap.add_argument("--step1-work", required=True)
    ap.add_argument("--sets", nargs="+", default=["l0.5"], help="sets to fit (l0.5 only since 2026-12-23)")
    a = ap.parse_args()
    sets = list(a.sets)
    repo, work, s1work = Path(a.repo).resolve(), Path(a.work), Path(a.step1_work)
    sys.path.insert(0, str(repo / "dft" / "spin_disorder_fc2"))
    import analyse as A
    sys.path.insert(0, str(repo / "dft" / "split_gamma"))
    import analyse_split as S1
    # spin_phonon_gamma/analyse.py under its own module name (avoid the 'analyse' name clash)
    import importlib.util
    sp1 = importlib.util.spec_from_file_location("spin_phonon_analyse", repo / "dft" / "spin_phonon_gamma" / "analyse.py")
    A1 = importlib.util.module_from_spec(sp1); sp1.loader.exec_module(A1)

    log = []
    def P(*x):
        s = " ".join(str(i) for i in x); log.append(s); print(s)
    tpl = A.template(repo)
    fc_fmctl = read_fc(repo / FM_CTL_FC2)
    fc_prod = read_fc(repo / PROD_FC2)
    fc3 = read_fc(repo / "Mn2In2Se5/fc/fc3.hdf5", "fc3")
    P(f"FC2 shapes: FM_ctl {fc_fmctl.shape}, production {fc_prod.shape}; fc3 {fc3.shape}")
    for nm, f in (("FM_ctl", fc_fmctl), ("production", fc_prod)):
        ph = A.new_ph(tpl, f); ph.run_qpoints([[0, 0, 0]], with_eigenvectors=False)
        w = np.array(ph.qpoints.frequencies[0])
        P(f"Gamma optical (THz) {nm:10s}: " + " ".join(f"{x:.4f}" for x in w[3:]))

    out = {"sets": {}, "problems": []}
    fit_fc, diff_fc = {}, {}
    for s in sets:
        d = work / s
        man = json.load(open(d / "displacements.json"))
        spins = np.array(man["spins"], int)
        U = np.array(man["displacements_A"], float)
        ref = A.read_outcar(d / "ref" / "OUTCAR")
        probs = []
        A.check_run(ref, spins, f"{s}/ref", probs)
        F = []
        for k in range(1, 10):
            r = A.read_outcar(d / f"disp-{k:02d}" / "OUTCAR")
            A.check_run(r, spins, f"{s}/disp-{k:02d}", probs)
            if r.get("forces") is None:
                probs.append(f"{s}/disp-{k:02d}: no forces"); F.append(np.zeros((144, 3)))
            else:
                F.append(r["forces"] - ref["forces"])
        F = np.array(F)
        fc = A.fit_fc2(tpl, U, F)
        resid = A.rel_rms(A.predict(fc, U), F)
        fp, fm = F[0], F[-1]
        even_odd = float(np.sqrt(np.mean(((fp + fm) / 2) ** 2) / np.mean(((fp - fm) / 2) ** 2)))
        # Gamma modes of the fitted FC2 (primitive 9-atom cell)
        ph = A.new_ph(tpl, fc); ph.run_qpoints([[0, 0, 0]], with_eigenvectors=True)
        wf = np.array(ph.qpoints.frequencies[0]); ef = np.array(ph.qpoints.eigenvectors[0])
        # step-1 modes (9-atom, from the split_gamma work dir) and eigenvector tracking
        s1 = S1.compute_config(A1, s1work, STEP1[s]["name"])
        w1, e1 = s1["w"], s1["e"]
        cmp_rows = {}
        for tname in ("Eg", "Eu"):
            i0 = S1.nearest_pair(w1, STEP1[s][tname])
            tr = S1.track_pair(w1, e1, i0, wf, ef)
            ref_mean = round(float(0.5 * (w1[i0] + w1[i0 + 1])), 4)
            rel = tr["mean_THz"] / ref_mean - 1
            cmp_rows[tname] = {"step1_THz": ref_mean, "fit_THz": tr["mean_THz"],
                               "rel_diff": round(float(rel), 5), "S": tr["S"], "matched": tr["matched"],
                               "branches_fit_THz": tr["branches_THz"]}
            if not tr["matched"] or abs(rel) > 0.02:
                probs.append(f"{s} {tname}: fit {tr['mean_THz']} vs step1 {ref_mean} (rel {100*rel:+.2f} %, S {tr['S']})")
        # low modes below 1 THz: report only (tracked by eigenvector from step 1)
        low = []
        for i in range(3, len(w1)):
            if w1[i] < 1.0:
                # single-mode tracking
                o = np.abs(e1[:, i].conj().T @ ef) ** 2
                j = int(np.argmax(o))
                low.append({"step1_THz": round(float(w1[i]), 4), "fit_THz": round(float(wf[j]), 4),
                            "rel_diff": round(float(wf[j] / w1[i] - 1), 5), "overlap": round(float(o[j]), 3)})
        # write FC2
        rdir = work / "results"; rdir.mkdir(exist_ok=True)
        write_force_constants_to_hdf5(fc, filename=str(rdir / f"fc2_{s}.hdf5"))
        fcd = fc_prod + (fc - fc_fmctl)
        write_force_constants_to_hdf5(fcd, filename=str(rdir / f"fc2_diff_{s}.hdf5"))
        fit_fc[s] = fc; diff_fc[s] = fcd
        P("")
        P(f"=== {s}: E_ref={ref['energy_eV']:.6f} n_el={ref['n_elec_steps']} M_tot={ref['total_magnetization']:.4f} "
          f"min|m_Mn|={min(ref['site_moments'][:32]):.3f}")
        P(f"    fit residual (9 frames, 144 atoms): {100*resid:.2f} %")
        P(f"    even/odd force ratio (frame 1 vs frame 9 = -frame 1): {100*even_odd:.2f} %")
        P(f"    Gamma optical (fitted FC2, THz): " + " ".join(f"{x:.4f}" for x in wf[3:]))
        for tname in ("Eg", "Eu"):
            r = cmp_rows[tname]
            P(f"    {tname}: step1 {r['step1_THz']:.4f}  fit {r['fit_THz']:.4f}  diff {100*r['rel_diff']:+.2f} %  S={r['S']:.3f}  "
              + ("OK (<=2 %)" if abs(r["rel_diff"]) <= 0.02 else "FAIL (>2 %)"))
        P("    modes < 1 THz (report only, eigenvector-tracked): " + ", ".join(
            f"{x['step1_THz']:.4f}->{x['fit_THz']:.4f} ({100*x['rel_diff']:+.1f}%, ov {x['overlap']:.3f})" for x in low))
        P(f"    lowest optical Gamma frequency (fitted FC2): {min(wf[3:]):.4f} THz")
        out["sets"][s] = {"energy_ref_eV": ref["energy_eV"], "n_elec_steps": ref["n_elec_steps"],
                          "total_magnetization": ref["total_magnetization"],
                          "min_mn_moment": float(min(ref["site_moments"][:32])),
                          "fit_residual": float(resid), "even_over_odd": even_odd,
                          "gamma_optical_THz": [round(float(x), 4) for x in wf[3:]],
                          "low_modes_below_1THz": low, "tracked": cmp_rows,
                          "lowest_optical_THz": round(float(min(wf[3:])), 4),
                          "steps_1_bonds_A": [man["bonds_short_A"], man["bonds_long_A"]],
                          "problem_list": probs}
        out["problems"] += [f"{s}: {p}" for p in probs]
    (work / "results_split_fc2.json").write_text(json.dumps(out, indent=1, ensure_ascii=False))
    (work / "analyse_split_fc2.log").write_text("\n".join(log) + "\n")
    if out["problems"]:
        P(""); P("!! PROBLEMS: " + "; ".join(out["problems"]))
        sys.exit(1)


if __name__ == "__main__":
    main()
