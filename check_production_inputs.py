#!/usr/bin/env python3
"""Verify the MD5 of the production inputs before any thermal-conductivity, phonon or Gruneisen calculation.

    python check_production_inputs.py [--repo <clone>]

Exit code 0 = all six files match PRODUCTION_INPUTS.md; 1 = mismatch / missing file (listed).
"""
import argparse, hashlib, sys
from pathlib import Path

EXPECTED = [
    ("MnIn2Se4 FC2 (4x4x2)", "test/MnIn2Se4/fc2_442_phonon/fc2.hdf5", "9a2b3d55deb306b1313900204cdb613f"),
    ("MnIn2Se4 FC3 (6.45 A)", "test/MnIn2Se4/fit_cut3_6p45/fc3.hdf5", "d7365ad9b9c99aa537f86adf5264ad83"),
    ("MnIn2Se4 structure", "test/MnIn2Se4/fit/POSCAR", "52c7cc7d359db1855212c23701f6fee9"),
    ("Mn2In2Se5 FC2 (4x4x1)", "Mn2In2Se5/fc/fc2.hdf5", "b611f13939c205627a1ba7ed45559150"),
    ("Mn2In2Se5 FC3 (6.51 A)", "Mn2In2Se5/fc/fc3.hdf5", "ac7bf6b2477626a0c95ac3c79aa38d74"),
    ("Mn2In2Se5 structure", "Mn2In2Se5/POSCAR_relaxed", "6cb9be6fa196e36bf7c3f5ace8ce5c2a"),
]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", default=str(Path(__file__).resolve().parent))
    a = ap.parse_args()
    repo = Path(a.repo).resolve()
    bad = []
    print(f"checking production inputs under {repo}")
    for label, rel, exp in EXPECTED:
        p = repo / rel
        if not p.is_file():
            print(f"  MISSING  {rel}  ({label})")
            bad.append(rel)
            continue
        got = md5(p)
        ok = got == exp
        print(f"  {'OK  ' if ok else 'FAIL'}  {rel}  {got}" + ("" if ok else f"  expected {exp}") + f"  ({p.stat().st_size} B)")
        if not ok:
            bad.append(rel)
    if bad:
        print(f"ERROR: {len(bad)} production input(s) do not match PRODUCTION_INPUTS.md: {bad}")
        print("Do not run kappa / phonon / Gruneisen calculations until this is resolved.")
        sys.exit(1)
    print(f"ALL {len(EXPECTED)} PRODUCTION INPUTS MATCH (PRODUCTION_INPUTS.md)")
    sys.exit(0)


if __name__ == "__main__":
    main()
