# DO NOT USE — superseded by the 4×4×2 results (2026-12-23)

Everything in `MnIn2Se4/05_kappa_hdf5/` is raw phono3py κ output (one `kappa-m111111.hdf5` per
directory, 11³ q-mesh, 300 K, RTA, isotopes on) computed from the old force-constant fit **scan** in
`MnIn2Se4/03_fc_fits/` (3×3×3 cell, 39 fits). Those κ values are **superseded**: the old MnIn₂Se₄ FC2
underestimates the interlayer forces (~4.2× too soft between the layers; κ_zz too low by ~3.5×).

The production MnIn₂Se₄ inputs and results are:

- FC2: `test/MnIn2Se4/fc2_442_phonon/fc2.hdf5` (4×4×2, 224 atoms, 7 frames)
- FC3: `test/fc3_rotfix/mninse_fc3_rotfix/fc3_MnIn2Se4_rotfix.hdf5` (4×4×1, cutoff 6.45 Å, 加转动约束 rotfix; adopted 2026-12-24)
- structure: `test/MnIn2Se4/fit/POSCAR`
- κ: production 300 K values are in `PRODUCTION_INPUTS.md` and `test/fc3_rotfix/results/summary_tables.md`
  (rotfix FC3: in-plane 5.34, κ_zz 1.03 W/mK). The 4×4×2 rework with the superseded old FC3 gave
  in-plane ~4.41 / κ_zz ~1.25 (`test/MnIn2Se4/KAPPA_442_README.md`, `REPORT_MnIn2Se4_20261115.md`).

The old FC3 `test/MnIn2Se4/fit_cut3_6p45/fc3.hdf5` (no rotational constraint) is superseded
("未加转动约束，已被替换").

See `PRODUCTION_INPUTS.md` (MD5 checksums, checked by `python check_production_inputs.py`).

The directory was **not renamed** — it is kept only for history/provenance. Do not quote these κ values and do
not feed any file from it into a new κ, phonon or Gruneisen calculation.
