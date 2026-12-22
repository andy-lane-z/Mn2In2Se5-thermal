#!/usr/bin/env python3
'''Check the 7 reference runs of the bond-length-splitting test against the fixed gates:
  - finished, SCF converged (not NELM)
  - every Mn |moment| > 4 muB with the intended sign
  - total magnetization: 215 FM ~10, 124 ~5, 215 AFM ~0
  - Mn1 z force: sign matches the reference table, magnitude within 15%
    (124 d0: |Fz| < 0.005); 215 Mn2 force = -Mn1; AFM group: report only, no threshold.
Usage: python check_refs.py --repo <clone> --work <workdir>
'''
import argparse, json, sys
from pathlib import Path
import numpy as np

def _imp(repo):
    sys.path.insert(0, str(repo / "dft" / "spin_phonon_gamma"))
    import analyse as A
    return A

REF_FZ = {"215_l0.0_FM": -0.84, "215_l0.5_FM": -0.42, "215_l1.5_FM": +0.40,
          "215_l0.5_AFM": None, "124_d0.0000_FM": 0.0,
          "124_d0.0589_FM": -0.32, "124_d0.1177_FM": -0.64}
# expected total magnetization (0 = AFM)
EXP_M = {"215_l0.0_FM": 10.0, "215_l0.5_FM": 10.0, "215_l1.5_FM": 10.0, "215_l0.5_AFM": 0.0,
         "124_d0.0000_FM": 5.0, "124_d0.0589_FM": 5.0, "124_d0.1177_FM": 5.0}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True); ap.add_argument("--work", required=True)
    a = ap.parse_args()
    repo, work = Path(a.repo).resolve(), Path(a.work)
    A = _imp(repo)
    man = json.load(open(work / "manifest.json"))
    ok = True; rows = []
    for name in REF_FZ:
        natom = 9 if name.startswith("215") else 7
        mag = [5, -5 if name.endswith("AFM") else 5] + [0] * 7 if natom == 9 else [5] + [0] * 6
        r = A.read_outcar(work / name / "ref" / "OUTCAR", natom)
        probs = []
        A.check_run(r, mag, f"{name}/ref", probs)
        e = r["energy_eV"]; nel = r["n_elec_steps"]; mt = r["total_magnetization"]
        sm = r.get("site_moments", [])
        F = r.get("forces")
        fz1 = float(F[0, 2]) if F is not None else None
        fz2 = float(F[1, 2]) if (F is not None and natom == 9) else None
        # gates
        expm = EXP_M[name]
        if expm == 0.0:
            if mt is None or abs(mt) > 0.10: probs.append(f"total M={mt} not ~0 (AFM)")
        else:
            if mt is None or abs(mt - expm) > 0.5: probs.append(f"total M={mt} not ~{expm}")
        reff = REF_FZ[name]
        if reff is not None:
            if reff == 0.0:
                if fz1 is None or abs(fz1) > 0.005: probs.append(f"Mn1 Fz={fz1} not ~0 (|.|<0.005)")
            else:
                if fz1 is None or np.sign(fz1) != np.sign(reff): probs.append(f"Mn1 Fz={fz1:+.3f} wrong sign (ref {reff:+.2f})")
                elif abs(fz1 - reff) > 0.15 * abs(reff): probs.append(f"Mn1 Fz={fz1:+.3f} differs from ref {reff:+.2f} by >15%")
        if fz2 is not None and fz1 is not None and abs(fz1 + fz2) > 0.05:
            probs.append(f"215 Mn2 Fz={fz2:+.3f} != -Mn1 ({-fz1:+.3f})")
        if probs: ok = False
        rows.append((name, e, nel, mt, sm[:2] if natom == 9 else sm[:1], fz1, fz2, probs))
    print(f"{'config':16s} {'E (eV)':>13s} {'n_el':>5s} {'M_tot':>8s} {'m(Mn) uB':>18s} {'Mn1 Fz':>8s} {'Mn2 Fz':>8s}  check")
    for name, e, nel, mt, mm, fz1, fz2, probs in rows:
        print(f"{name:16s} {e:13.7f} {str(nel):>5s} {mt:8.4f} {str([round(x,3) for x in mm]):>18s} {fz1:+8.3f} {('' if fz2 is None else f'{fz2:+.3f}'):>8s}  {'OK' if not probs else 'FAIL: '+'; '.join(probs)}")
    print("ALL REF CHECKS PASS" if ok else "REF CHECKS FAILED")
    (work / "ref_checks.json").write_text(json.dumps(
        [{"config": n, "energy_eV": e, "n_elec_steps": nel, "total_magnetization": mt,
          "mn_moments_uB": mm, "mn1_Fz_eV_A": fz1, "mn2_Fz_eV_A": fz2, "problems": p}
         for n, e, nel, mt, mm, fz1, fz2, p in rows], indent=1))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
