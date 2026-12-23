#!/usr/bin/env python3
'''Set up the bond-length-splitting supercell FC2 test (second step):
Mn2In2Se5 4x4x1 supercell (144 atoms), lambda = 0.0 and 0.5, FM_ctl frames.

Reuses dft/spin_disorder_fc2/prepare.py: load_supercell() (144-atom supercell and the
layer index of the 32 Mn) and write_run() (same INCAR, KPOINTS Gamma 2x2x2, POTCAR).
Only the Mn are moved: layer=0 by +dz, layer=1 by -dz along Cartesian z, starting from
the relaxed (lambda=1) supercell; then the 9 FM_ctl frames (frames.npz, frame 9 = -frame 1)
are added unchanged. No relaxation, no other atom or lattice change.

  python prepare_split_fc2.py --repo <clone> --out <workdir> [--potcar <Mn In Se POTCAR>]
  python prepare_split_fc2.py --repo <clone> --out <dummy> --check-only   # bond check only
'''
import argparse, json, re, shutil, sys
from pathlib import Path

import numpy as np

SETS = {"l0.0": 0.11767, "l0.5": 0.05883}       # dz along z for layer=0 (layer=1 gets -dz)
BONDS = {"l0.0": (2.7369, 2.7369), "l0.5": (2.7063, 2.7683)}
TOL = 0.0005


def _imp(repo):
    sys.path.insert(0, str(repo / "dft" / "spin_disorder_fc2"))
    import prepare as P
    return P


def mn_se_bonds(sc, mn_index):
    lat = np.array(sc.cell); f = np.array(sc.scaled_positions)
    syms = list(sc.symbols)
    images = np.array([[a, b, c] for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)])
    d = []
    for j, s in enumerate(syms):
        if s != "Se":
            continue
        v = (f[j] - f[mn_index] + images) @ lat
        d.extend(np.linalg.norm(v, axis=1).tolist())
    d = np.sort(np.array(d))[:6]
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--potcar")
    ap.add_argument("--check-only", action="store_true")
    a = ap.parse_args()
    repo, out = Path(a.repo).resolve(), Path(a.out)
    P = _imp(repo)

    # same production checks as prepare.py
    prod = P.incar_tags((repo / P.PROD_INCAR).read_text())
    mine = P.incar_tags(P.INCAR.format(tag="x", istart=0, icharg=2, lwave=".FALSE.", magmom="1"))
    bad = [k for k in P.SHARED if prod.get(k) != mine.get(k)]
    if bad:
        raise SystemExit("INCAR differs from production S4 in " + ", ".join(
            f"{k}: {prod.get(k)} vs {mine.get(k)}" for k in bad))
    kp = (repo / P.PROD_KPOINTS).read_text().split("\n")
    if kp[2].strip().lower()[0] != "g" or kp[3].split() != ["2", "2", "2"]:
        raise SystemExit(f"production KPOINTS is not Gamma 2 2 2: {kp[2:4]}")
    if a.potcar:
        titles = re.findall(r"TITEL\s*=\s*\S+\s+(\S+)", Path(a.potcar).read_text())
        if [t.split("_")[0] for t in titles] != ["Mn", "In", "Se"]:
            raise SystemExit(f"POTCAR species {titles}, expected Mn, In, Se in that order")

    ph, sc, layer = P.load_supercell(repo)
    fr = np.load(P.FRAMES_FILE)["FM_ctl"]
    if fr.shape != (9, 144, 3):
        raise SystemExit(f"FM_ctl frames shape {fr.shape}, expected (9, 144, 3)")
    if not np.allclose(fr[8], -fr[0]):
        raise SystemExit("FM_ctl frame 9 is not -frame 1")
    spins = np.ones(32, int)
    pos0 = sc.scaled_positions @ np.array(sc.cell)
    # which atoms are Mn and their layer
    syms = list(sc.symbols)
    assert syms[:32] == ["Mn"] * 32 and sum(s == "Mn" for s in syms) == 32
    print(f"supercell: {len(syms)} atoms, {int((layer==0).sum())} Mn layer=0, {int((layer==1).sum())} Mn layer=1; "
          f"FM_ctl frames {fr.shape[0]}, |u|={np.linalg.norm(fr[0], axis=1).mean():.4f} A")

    ok = True
    ref_pos = {}
    for name, dz in SETS.items():
        pos = pos0.copy()
        pos[:32, 2] += np.where(layer == 0, +dz, -dz)
        ref_pos[name] = pos
        # non-Mn atoms must be unchanged
        assert np.allclose(pos[32:], pos0[32:]), "non-Mn atoms moved"
        exp_s, exp_l = BONDS[name]
        worst = 0.0
        for i in range(32):
            b = mn_se_bonds(sc, i) if False else None
            # distances need the shifted positions; compute directly with pos
            lat = np.array(sc.cell); f = pos @ np.linalg.inv(lat)
            images = np.array([[x, y, z] for x in (-1, 0, 1) for y in (-1, 0, 1) for z in (-1, 0, 1)])
            d = []
            for j, s in enumerate(syms):
                if s != "Se": continue
                v = (f[j] - f[i] + images) @ lat
                d.extend(np.linalg.norm(v, axis=1).tolist())
            d = np.sort(np.array(d))[:6]
            exp = np.array([exp_s] * 3 + [exp_l] * 3)
            worst = max(worst, float(np.abs(d - exp).max()))
            if np.abs(d - exp).max() > TOL:
                ok = False
                print(f"  {name} Mn {i+1}: {np.round(d,4)} expected {exp_s}/{exp_l}  FAIL")
        print(f"{name}: layer0 +{dz:.5f} A, layer1 -{dz:.5f} A -> 32 Mn x 6 Mn-Se bonds, max |dev| = {worst:.4f} A "
              f"(expected {exp_s:.4f}/{exp_l:.4f})  {'OK' if worst <= TOL else 'FAIL'}")
    if not ok:
        raise SystemExit("BOND-LENGTH CHECK FAILED (tolerance %.4f A)" % TOL)
    print("bond-length check: PASS (all 32 Mn, tolerance %.4f A)" % TOL)
    if a.check_only:
        return
    if out.exists():
        raise SystemExit(f"{out} exists; choose a new directory")

    manifest = {"sets": {}, "frames": "dft/spin_disorder_fc2/frames.npz FM_ctl (9 frames, frame 9 = -frame 1)",
                "supercell_matrix": [[4, 0, 0], [0, 4, 0], [0, 0, 1]], "distance_A": P.DIST, "kmesh": [2, 2, 2]}
    for name, dz in SETS.items():
        base = out / name
        pos = ref_pos[name]
        P.write_run(base / "ref", sc, pos, spins, f"{name} ref", 0, ".TRUE.", a.potcar)
        dirs = []
        for k, u in enumerate(fr, 1):
            d = base / f"disp-{k:02d}"
            P.write_run(d, sc, pos + u, spins, f"{name} disp-{k:02d}", 1, ".FALSE.", a.potcar)
            dirs.append(d.name)
        (base / "displacements.json").write_text(json.dumps(
            {"set": name, "spins": [int(x) for x in spins], "dz_A": dz,
             "layer": [int(x) for x in layer], "dirs": dirs,
             "displacements_A": [np.round(u, 10).tolist() for u in fr],
             "bonds_short_A": BONDS[name][0], "bonds_long_A": BONDS[name][1]}, indent=1))
        manifest["sets"][name] = {"dz_A": dz, "bonds_short_A": BONDS[name][0], "bonds_long_A": BONDS[name][1],
                                  "n_disp": len(dirs), "magmom": P.magmom_str([5] * 32 + [0] * 112)}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1))
    n = sum(v["n_disp"] + 1 for v in manifest["sets"].values())
    print(f"wrote {out}: {n} VASP runs of 144 atoms (l0.0: 1+9, l0.5: 1+9)")
    if not a.potcar:
        print("no --potcar given: copy the production 4x4x1 S4 POTCAR (Mn, In, Se) into every run directory")


if __name__ == "__main__":
    main()
