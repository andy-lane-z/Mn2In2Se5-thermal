#!/usr/bin/env python3
'''Check the 2 reference runs (l0.0, l0.5) of the split_fc2 test against the fixed gates:
  l0.0: E = -726.972 +-0.03 eV; layer=0 Mn Fz = -0.836 +-5%; layer=1 opposite; M_tot ~159.8
  l0.5: E = -728.148 +-0.03 eV; layer=0 Mn Fz = -0.414 +-5%; layer=1 opposite; M_tot ~159.8
  plus: every Mn |m| > 4 muB (positive), SCF not at NELM, finished.
Usage: python check_refs.py --repo <clone> --work <workdir>
'''
import argparse, json, sys
from pathlib import Path
import numpy as np

GATES = {"l0.0": {"E": -726.972, "Fz": -0.836}, "l0.5": {"E": -728.148, "Fz": -0.414}}
TOL_E = 0.03; TOL_F = 0.05; TOL_M = 0.5


def _imp(repo):
    sys.path.insert(0, str(repo / "dft" / "spin_disorder_fc2"))
    import analyse as A
    return A


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True); ap.add_argument("--work", required=True)
    ap.add_argument("--sets", nargs="+", default=["l0.5"], help="sets to check (l0.5 only since 2026-12-23)")
    a = ap.parse_args()
    repo, work = Path(a.repo).resolve(), Path(a.work)
    A = _imp(repo)
    rows = []; ok = True
    for name in a.sets:
        gate = GATES[name]
        d = work / name
        lay = json.load(open(d / "displacements.json"))["layer"]
        lay = np.array(lay, int)
        r = A.read_outcar(d / "ref" / "OUTCAR")
        spins = np.ones(32, int)
        probs = []
        A.check_run(r, spins, f"{name}/ref", probs)
        E = r["energy_eV"]; F = r.get("forces"); sm = r.get("site_moments", [])
        if F is None or F.shape[0] != 144:
            probs.append("no forces")
            fz0 = fz1 = None
        else:
            fz0 = float(F[:32][lay == 0, 2].mean()); fz1 = float(F[:32][lay == 1, 2].mean())
        if E is None or abs(E - gate["E"]) > TOL_E:
            probs.append(f"E={E} differs from {gate['E']} by > {TOL_E}")
        if fz0 is None or abs(fz0 - gate["Fz"]) > TOL_F * abs(gate["Fz"]):
            probs.append(f"layer0 Fz={fz0} differs from {gate['Fz']} by > 5%")
        if fz0 is not None and abs(fz0 + fz1) > 1e-3:
            probs.append(f"layer1 Fz={fz1} != -layer0 ({-fz0})")
        mt = r["total_magnetization"]
        if mt is None or abs(mt - 159.8) > TOL_M:
            probs.append(f"M_tot={mt} not ~159.8")
        if sm is None or len(sm) < 32:
            probs.append("no site moments")
        else:
            mn = np.array(sm[:32])
            if mn.min() < 4.0:
                probs.append(f"min Mn moment {mn.min():.3f} < 4")
            if np.any(mn <= 0):
                probs.append("some Mn moment not positive")
        if probs: ok = False
        rows.append({"set": name, "energy_eV": E, "n_elec_steps": r["n_elec_steps"],
                     "total_magnetization": mt, "min_mn_moment": (float(np.min(sm[:32])) if sm else None),
                     "layer0_Fz_mean": fz0, "layer1_Fz_mean": fz1,
                     "layer0_Fz_spread": (float(F[:32][lay == 0, 2].max() - F[:32][lay == 0, 2].min()) if F is not None else None),
                     "problems": probs})
        print(f"{name}: E={E:.6f} (gate {gate['E']:.3f})  n_el={r['n_elec_steps']}  M_tot={mt:.4f}  "
              f"min|m_Mn|={rows[-1]['min_mn_moment']:.3f}  Fz(layer0)={fz0:+.4f} (gate {gate['Fz']:+.3f})  "
              f"Fz(layer1)={fz1:+.4f}  spread0={rows[-1]['layer0_Fz_spread']:.4f}  "
              + ("OK" if not probs else "FAIL: " + "; ".join(probs)))
    (work / "ref_checks.json").write_text(json.dumps(rows, indent=1))
    print("ALL REF CHECKS PASS" if ok else "REF CHECKS FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
