# DO NOT USE — superseded by the 4×4×2 results (2026-12-23)

Everything in `MnIn2Se4/03_fc_fits/` is the old force-constant fit **scan** of the 3×3×3
(189-atom) cell: 39 fit directories (OLS / LASSO / ALASSO × 12 cutoffs 2.85–7.00 Å + symfc × 3),
each with `POSCAR`, `fc2.hdf5`, `fc3.hdf5`, `run.log`.

**These fits are superseded by the 4×4×2 rework.** The old MnIn₂Se₄ FC2 underestimates the interlayer
forces (~4.2× too soft between the layers; κ_zz too low by ~3.5×). The production MnIn₂Se₄ inputs are:

- FC2: `test/MnIn2Se4/fc2_442_phonon/fc2.hdf5` (4×4×2, 224 atoms, 7 frames)
- FC3: `test/fc3_rotfix/mninse_fc3_rotfix/fc3_MnIn2Se4_rotfix.hdf5` (4×4×1, cutoff 6.45 Å, 加转动约束 rotfix; adopted 2026-12-24)
- structure: `test/MnIn2Se4/fit/POSCAR`

The old FC3 `test/MnIn2Se4/fit_cut3_6p45/fc3.hdf5` (no rotational constraint) is superseded
("未加转动约束，已被替换") and is kept only for reproducing the old values.

See `PRODUCTION_INPUTS.md` (MD5 checksums, checked by `python check_production_inputs.py`),
`test/MnIn2Se4/KAPPA_442_README.md` and `REPORT_MnIn2Se4_20261115.md`.

The directory was **not renamed** — it is kept only for history/provenance. Do not feed any file from it into
a new κ, phonon or Gruneisen calculation.
