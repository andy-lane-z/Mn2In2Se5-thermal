#!/usr/bin/env python3
'''Set up the bond-length-splitting Gamma-phonon test (first step).

Reuses prepare.py's INCAR/KPOINTS/write_run; only the Mn coordinates and MAGMOM change
(lattice and all other atoms are kept; no relaxation).

Groups (out/<name>/{ref,disp-*}):
  215_l0.0_FM, 215_l0.5_FM, 215_l1.5_FM   9-atom Mn2In2Se5 cell, Mn1 moved along the
  215_l0.5_AFM                            off-centering axis (lambda = fraction of the
                                          original off-centering; 1 = POSCAR_relaxed)
  124_d0.0000_FM, 124_d0.0589_FM,         7-atom MnIn2Se4 cell, Mn moved along c by delta A
  124_d0.1177_FM
215: Mn2 = -Mn1 (mod 1).  215 lambda=1 FM/AFM are the existing spin_phonon_gamma runs.

  python prepare_split.py --repo <clone> --out <workdir> [--potcar <Mn In Se POTCAR>]
'''
import argparse, json, re, shutil, sys
from pathlib import Path

import numpy as np

REPO = None
def _prepare_module(repo):
    global REPO
    REPO = repo
    sys.path.insert(0, str(repo / "dft" / "spin_phonon_gamma"))
    import prepare as P
    return P

# Mn1 fractional coordinates (from the task table); 215 lambda=1 = Mn2In2Se5/POSCAR_relaxed
M215 = {
    "215_l0.0_FM": ((0.2149843, 0.7850157, 0.9112382), [5, 5]),
    "215_l0.5_FM": ((0.2101535, 0.7898465, 0.9076151), [5, 5]),
    "215_l1.5_FM": ((0.2004919, 0.7995081, 0.9003689), [5, 5]),
    "215_l0.5_AFM": ((0.2101535, 0.7898465, 0.9076151), [5, -5]),
}
M124 = {
    "124_d0.0000_FM": ((0.0, 0.0, 0.0), [5]),
    "124_d0.0589_FM": ((0.0059432, 0.9940568, 0.0044574), [5]),
    "124_d0.1177_FM": ((0.0118762, 0.9881238, 0.0089072), [5]),
}
# expected Mn-Se bond lengths: (3 short, 3 long) in A (task table, tolerance 0.0005 A)
BONDS = {
    "215_l0.0_FM": (2.7369, 2.7369),
    "215_l0.5_FM": (2.7063, 2.7683),
    "215_l1.5_FM": (2.6482, 2.8338),
    "215_l0.5_AFM": (2.7063, 2.7683),
    "124_d0.0000_FM": (2.7084, 2.7084),
    "124_d0.0589_FM": (2.6797, 2.7381),
    "124_d0.1177_FM": (2.6520, 2.7686),
}
TOL = 0.0005


def mn_se_bonds(cell, mn_index):
    """6 shortest Mn-Se distances of Mn atom mn_index, sorted; returns 3 short / 3 long."""
    lat = np.array(cell.cell, float)
    frac = np.array(cell.scaled_positions, float)
    syms = list(cell.symbols)
    d = []
    for j, s in enumerate(syms):
        if s != "Se":
            continue
        for n1 in (-1, 0, 1):
            for n2 in (-1, 0, 1):
                for n3 in (-1, 0, 1):
                    v = (frac[j] + np.array([n1, n2, n3]) - frac[mn_index]) @ lat
                    d.append(float(np.linalg.norm(v)))
    d = sorted(d)[:6]
    return d[:3], d[3:]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--potcar")
    ap.add_argument("--check-only", action="store_true", help="only check bonds/counts; do not write")
    a = ap.parse_args()
    repo, out = Path(a.repo).resolve(), Path(a.out)
    P = _prepare_module(repo)
    if not a.check_only and out.exists():
        raise SystemExit(f"{out} exists; choose a new directory")

    # same production-INCAR consistency check as prepare.py
    prod = P.incar_tags((repo / "Mn2In2Se5/data/dft_inputs/step2_static/INCAR").read_text())
    mine = P.incar_tags(P.INCAR.format(tag="x", istart=0, icharg=2, lwave=".FALSE.", magmom="1"))
    bad = [k for k in P.SHARED if prod.get(k) != mine.get(k)]
    if bad:
        raise SystemExit("INCAR differs from production S2 in " + ", ".join(
            f"{k}: {prod.get(k)} vs {mine.get(k)}" for k in bad))
    if a.potcar:
        titles = re.findall(r"TITEL\s*=\s*\S+\s+(\S+)", Path(a.potcar).read_text())
        if [t.split("_")[0] for t in titles] != ["Mn", "In", "Se"]:
            raise SystemExit(f"POTCAR species {titles}, expected Mn, In, Se in that order")

    base215 = P.read_vasp(str(repo / "Mn2In2Se5/POSCAR_relaxed"))
    base124 = P.read_vasp(str(repo / "test/MnIn2Se4/fit/POSCAR"))
    assert list(base215.symbols) == ["Mn", "Mn", "In", "In", "Se", "Se", "Se", "Se", "Se"]
    assert list(base124.symbols) == ["Mn", "In", "In", "Se", "Se", "Se", "Se"]
    # original 215 Mn1 should be the lambda=1 off-centering
    print("215 POSCAR_relaxed Mn1 =", np.round(base215.scaled_positions[0], 7))

    manifest = {"distance_A": P.DIST, "kmesh": [8, 8, 2], "configs": {}}
    ok = True
    for name, (mn1, mnmag) in list(M215.items()) + list(M124.items()):
        if name.startswith("215"):
            cell0 = base215
            pos = np.array(cell0.scaled_positions, float)
            mn1 = np.array(mn1, float) % 1.0
            pos[0] = mn1
            pos[1] = (-mn1) % 1.0
            mag = list(mnmag) + [0] * 7
        else:
            cell0 = base124
            pos = np.array(cell0.scaled_positions, float)
            pos[0] = np.array(mn1, float) % 1.0
            mag = list(mnmag) + [0] * 6
        cell = P.PhonopyAtoms(symbols=list(cell0.symbols), cell=np.array(cell0.cell, float),
                              scaled_positions=pos)
        # ---- bond-length check for every Mn atom
        n_mn = 2 if name.startswith("215") else 1
        exp_s, exp_l = BONDS[name]
        vals = []
        for im in range(n_mn):
            s3, l3 = mn_se_bonds(cell, im)
            vals.append((s3, l3))
            for x, e in zip(s3 + l3, [exp_s] * 3 + [exp_l] * 3):
                if abs(x - e) > TOL:
                    ok = False
        print(f"{name:16s} Mn1={np.round(pos[0],7)}  " + "  ".join(
            f"Mn{i+1}: short {np.round(v[0],4)} long {np.round(v[1],4)}" for i, v in enumerate(vals))
            + f"  expected {exp_s:.4f}/{exp_l:.4f}")
        if len(mag) != len(cell.symbols) or (name.endswith("AFM") and mag[:2] != [5, -5]):
            raise SystemExit("MAGMOM mismatch " + name)
        if a.check_only:
            continue
        # ---- write runs
        base = out / name
        ph = P.phonopy.Phonopy(cell, np.eye(3, dtype=int), primitive_matrix="P", is_symmetry=False)
        ph.generate_displacements(distance=P.DIST, is_plusminus=True)
        disps = [{"number": int(d["number"]), "displacement": [float(x) for x in d["displacement"]]}
                 for d in ph.dataset["first_atoms"]]
        n_exp = 54 if name.startswith("215") else 42
        if len(disps) != n_exp:
            raise SystemExit(f"{name}: {len(disps)} displacements, expected {n_exp}")
        P.write_run(base / "ref", cell, mag, f"{name} ref", (8, 8, 2), 0, ".TRUE.", a.potcar)
        dirs = []
        for k, sc in enumerate(ph.supercells_with_displacements, 1):
            d = base / f"disp-{k:03d}"
            P.write_run(d, sc, mag, f"{name} disp-{k:03d}", (8, 8, 2), 1, ".FALSE.", a.potcar)
            dirs.append(d.name)
        (base / "displacements.json").write_text(json.dumps(
            {"config": name, "magmom": mag, "mn1_frac": [float(x) for x in pos[0]],
             "dirs": dirs, "displacements": disps}, indent=1))
        manifest["configs"][name] = {"magmom": P.magmom_str(mag), "n_disp": len(dirs),
                                     "mn1_frac": [float(x) for x in pos[0]],
                                     "bonds_short_A": [round(float(x), 4) for x in vals[0][0]],
                                     "bonds_long_A": [round(float(x), 4) for x in vals[0][1]]}
    if not ok:
        raise SystemExit("BOND-LENGTH CHECK FAILED (tolerance %.4f A)" % TOL)
    print("bond-length check: PASS (all Mn, tolerance %.4f A)" % TOL)
    if a.check_only:
        return
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1))
    n = sum(v["n_disp"] + 1 for v in manifest["configs"].values())
    print(f"wrote {out}: {n} VASP runs (" + ", ".join(
        f"{k}: {v['n_disp']}+1" for k, v in manifest["configs"].items()) + ")")
    if not a.potcar:
        print("no --potcar given: copy the production POTCAR (Mn, In, Se) into every run directory")


if __name__ == "__main__":
    main()
