# Production inputs and MD5 checksums

**This file is the single source of truth for which force constants and structures are the production
inputs of the two materials.** Before any thermal-conductivity, phonon or Gruneisen calculation, run:

```
python check_production_inputs.py
```

It verifies the MD5 of every file below (exit code 0 = all match; non-zero = mismatch reported).
(Checked 2026-12-23: all six match.)

## Production files

| material | role | path | MD5 |
|---|---|---|---|
| MnIn2Se4 | FC2 (4×4×2, 224 atoms, 7 frames) | `test/MnIn2Se4/fc2_442_phonon/fc2.hdf5` | `9a2b3d55deb306b1313900204cdb613f` |
| MnIn2Se4 | FC3 (4×4×1, cutoff 6.45 Å) | `test/MnIn2Se4/fit_cut3_6p45/fc3.hdf5` | `d7365ad9b9c99aa537f86adf5264ad83` |
| MnIn2Se4 | structure (7-atom primitive cell) | `test/MnIn2Se4/fit/POSCAR` | `52c7cc7d359db1855212c23701f6fee9` |
| Mn2In2Se5 | FC2 (4×4×1, 144 atoms) | `Mn2In2Se5/fc/fc2.hdf5` | `b611f13939c205627a1ba7ed45559150` |
| Mn2In2Se5 | FC3 (4×4×1, cutoff 6.51 Å) | `Mn2In2Se5/fc/fc3.hdf5` | `ac7bf6b2477626a0c95ac3c79aa38d74` |
| Mn2In2Se5 | structure (9-atom primitive cell) | `Mn2In2Se5/POSCAR_relaxed` | `6cb9be6fa196e36bf7c3f5ace8ce5c2a` |

## Naming rules for old / superseded data (2026-12-23)

Old force constants and ShengBTE directories that must not be used were renamed (content unchanged, MD5
unchanged; only names and documentation). Nothing was deleted.

| suffix / marker | meaning | items |
|---|---|---|
| `_DO_NOT_USE` | superseded 4×4×1 fit, do not use for production | `test/MnIn2Se4/fit_cut3_6p45/fc2_441_DO_NOT_USE.hdf5` (old 4×4×1 FC2; the FC3 in the same directory is still the production FC3); `test/MnIn2Se4/fit/fc2_DO_NOT_USE.hdf5`, `test/MnIn2Se4/fit/fc3_DO_NOT_USE.hdf5` (4×4×1 pheasy fit, superseded by the 4×4×2 FC2) |
| `_NOT_PRODUCTION` | not the production set | `test/Mn2In2Se5/fit/fc2_NOT_PRODUCTION.hdf5`, `test/Mn2In2Se5/fit/fc3_NOT_PRODUCTION.hdf5` (production is `Mn2In2Se5/fc/`) |
| `_INVALID` | invalid results (bad FC3 export or misplaced Mn in CONTROL) | `test/MnIn2Se4/shengbte_export_INVALID/`, `test/Mn2In2Se5/shengbte_export_INVALID/`, `test/MnIn2Se4/kappa_shengbte_11x11x11_INVALID/`, `test/MnIn2Se4/kappa_shengbte_20x20x5_INVALID/`, `Mn2In2Se5/data/kappa_INVALID/` |
| `DO_NOT_USE.md` | directory kept for history, superseded by the 4×4×2 results | `MnIn2Se4/03_fc_fits/`, `MnIn2Se4/05_kappa_hdf5/` (directories not renamed) |
| not renamed, still in use | referenced by the production paths above / step-1 structure | `test/MnIn2Se4/fit/POSCAR`, `test/Mn2In2Se5/fit/POSCAR`, `test/MnIn2Se4/fit_cut3_6p45/fc3.hdf5` |

Why: the 4×4×1 (or 3×3×3, `MnIn2Se4/03_fc_fits`) FC2 of MnIn2Se4 is ~4.2× too soft between the layers and
underestimates κ_zz by ~3.5×; the 4×4×2 FC2 (7 frames, 0.02 Å) fixed it. See `test/MnIn2Se4/KAPPA_442_README.md`
and `REPORT_MnIn2Se4_20261115.md`.

## Note on `test/Mn2In2Se5/kappa_shengbte_16x16x4/` (not renamed)

- Provenance: AutoZT `kl-dft-cpu` S6 run `cut3_6p51_m16x16x4` (source_fc `cutoff_scan/cut3_6p51`,
  ALASSO, cutoff 6.51 Å, 4×4×1, mesh 16×16×4, isotope on, NAC off, ShengBTE 2.1.0, converged BTE solution);
  committed in `ec4b48b` ("test: kappa cross-check dataset").
- Its `FORCE_CONSTANTS_3RD` has all **9164 triplets** (first line = 9164; complete, unlike the defective
  MnIn2Se4 export) and its `CONTROL` places the atoms correctly (Mn at 0.2053, 0.7947, 0.9040).
- It is **not byte-identical** to the `Mn2In2Se5/fc/` exports: FC3 has the same 9164 triplets but small numeric
  differences (e.g. first non-zero entry -4.1683 vs -4.1968, ~0.7 %); FC2 differs slightly as well
  (max |Δ| 0.0042). κ(300 K) = 3.0637 / 0.82887 W/mK (xx / zz), to be compared with the phono3py production
  3.0105 / 0.8409 (no isotope).
- Status: kept as the committed ShengBTE production result / cross-check dataset; not renamed; do not treat it
  as the phono3py production FC set — the production inputs are the table above.
