#!/usr/bin/env python3
"""Verify the MD5 of the production inputs before any thermal-conductivity, phonon or Gruneisen calculation.

    python check_production_inputs.py [--repo <clone>]

Production inputs (2026-12-24): FC3 = the rotational-constraint (rotfix) refit for both materials,
FC2s and structures unchanged. The two superseded old FC3 files (no rotational constraint) are kept
in the repository and are also verified (they must stay present, but are not production inputs).

Exit code 0 = all production inputs match PRODUCTION_INPUTS.md and the superseded old FC3 files are
present with their recorded MD5; 1 = mismatch / missing file (listed).
"""
import argparse, hashlib, sys
from pathlib import Path

EXPECTED = [
    ("MnIn2Se4 FC2 (4x4x2)", "test/MnIn2Se4/fc2_442_phonon/fc2.hdf5", "9a2b3d55deb306b1313900204cdb613f"),
    ("MnIn2Se4 FC3 rotfix (6.45 A)", "test/fc3_rotfix/mninse_fc3_rotfix/fc3_MnIn2Se4_rotfix.hdf5", "6c2fefeb427d1ab8a8b6fbdf26aafd8f"),
    ("MnIn2Se4 structure", "test/MnIn2Se4/fit/POSCAR", "52c7cc7d359db1855212c23701f6fee9"),
    ("Mn2In2Se5 FC2 (4x4x1)", "Mn2In2Se5/fc/fc2.hdf5", "b611f13939c205627a1ba7ed45559150"),
    ("Mn2In2Se5 FC3 rotfix (6.51 A)", "test/fc3_rotfix/mninse_fc3_rotfix/fc3_Mn2In2Se5_rotfix.hdf5", "449055fd3ea8f99ddc5b0bc7f4be444a"),
    ("Mn2In2Se5 structure", "Mn2In2Se5/POSCAR_relaxed", "6cb9be6fa196e36bf7c3f5ace8ce5c2a"),
]

SUPERSEDED = [
    ("MnIn2Se4 FC3 old (no rotational constraint, replaced)",
     "test/MnIn2Se4/fit_cut3_6p45/fc3.hdf5", "d7365ad9b9c99aa537f86adf5264ad83"),
    ("Mn2In2Se5 FC3 old (no rotational constraint, replaced)",
     "Mn2In2Se5/fc/fc3.hdf5", "ac7bf6b2477626a0c95ac3c79aa38d74"),
]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check(repo, items, kind):
    bad = []
    for label, rel, exp in items:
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
    return bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", default=str(Path(__file__).resolve().parent))
    a = ap.parse_args()
    repo = Path(a.repo).resolve()
    print(f"checking production inputs under {repo}")
    bad = check(repo, EXPECTED, "production")
    print("superseded old FC3 files (kept for history; NOT production: 未加转动约束，已被替换):")
    bad += check(repo, SUPERSEDED, "superseded")
    if bad:
        print(f"ERROR: {len(bad)} input(s) do not match PRODUCTION_INPUTS.md: {bad}")
        print("Do not run kappa / phonon / Gruneisen calculations until this is resolved.")
        sys.exit(1)
    print(f"ALL {len(EXPECTED)} PRODUCTION INPUTS MATCH (PRODUCTION_INPUTS.md); "
          f"{len(SUPERSEDED)} superseded old FC3 files present and matching")
    sys.exit(0)


if __name__ == "__main__":
    main()
