# Production inputs and MD5 checksums

**This file is the single source of truth for which force constants and structures are the production
inputs of the two materials.** Before any thermal-conductivity, phonon or Gruneisen calculation, run:

```
python check_production_inputs.py
```

It verifies the MD5 of every file below (exit code 0 = all match; non-zero = mismatch reported).
(Checked 2026-12-24: all six production inputs match — FC3 = the rotational-constraint (rotfix) set;
the two superseded old FC3 files are also present and match their recorded MD5.)

## Production files (FC3 = rotational-constraint refit, adopted 2026-12-24)

| material | role | path | MD5 |
|---|---|---|---|
| MnIn2Se4 | FC2 (4×4×2, 224 atoms, 7 frames) | `test/MnIn2Se4/fc2_442_phonon/fc2.hdf5` | `9a2b3d55deb306b1313900204cdb613f` |
| MnIn2Se4 | **FC3 (4×4×1, cutoff 6.45 Å, 加转动约束 rotfix)** | `test/fc3_rotfix/mninse_fc3_rotfix/fc3_MnIn2Se4_rotfix.hdf5` | `6c2fefeb427d1ab8a8b6fbdf26aafd8f` |
| MnIn2Se4 | structure (7-atom primitive cell) | `test/MnIn2Se4/fit/POSCAR` | `52c7cc7d359db1855212c23701f6fee9` |
| Mn2In2Se5 | FC2 (4×4×1, 144 atoms) | `Mn2In2Se5/fc/fc2.hdf5` | `b611f13939c205627a1ba7ed45559150` |
| Mn2In2Se5 | **FC3 (4×4×1, cutoff 6.51 Å, 加转动约束 rotfix)** | `test/fc3_rotfix/mninse_fc3_rotfix/fc3_Mn2In2Se5_rotfix.hdf5` | `449055fd3ea8f99ddc5b0bc7f4be444a` |
| Mn2In2Se5 | structure (9-atom primitive cell) | `Mn2In2Se5/POSCAR_relaxed` | `6cb9be6fa196e36bf7c3f5ace8ce5c2a` |

The two rotfix FC3 files are the user's package `mninse_fc3_rotfix.zip` (sha256
`a75dfb79bc9e455cf29e9bb09ab86c7729a7c96d09211003e5543e4bae602a60`), unzipped under `test/fc3_rotfix/`
and verified against the package MD5s. They have the same array shapes/dtypes as the old FC3s and were
used with the unchanged FC2s/structures: gate PASS (RTA 300 K: 2.9490 / 3.6524 and 2.8679 / 3.0972) and
the full old/new recomputation in `test/fc3_rotfix/` (commit 35fc9b9; README + summary_tables.md there).

## Superseded FC3 — 未加转动约束，已被替换（文件保留，勿用于新计算）

| material | role | path | MD5 |
|---|---|---|---|
| MnIn2Se4 | FC3 旧（未加转动约束，已被替换） | `test/MnIn2Se4/fit_cut3_6p45/fc3.hdf5` | `d7365ad9b9c99aa537f86adf5264ad83` |
| Mn2In2Se5 | FC3 旧（未加转动约束，已被替换） | `Mn2In2Se5/fc/fc3.hdf5` | `ac7bf6b2477626a0c95ac3c79aa38d74` |

The old FC3 files are NOT deleted (kept to reproduce the old values and the old/new comparison); they are
marked here as "未加转动约束，已被替换". Any script or document that still points at these two paths uses
the old (no rotational constraint) FC3. The report text/figures and the SI still quote the old values and
have NOT been updated yet.

## Production values at 300 K (updated 2026-12-24, rotfix FC3)

| material | quantity | value (W/mK) | composition |
|---|---|---:|---|
| MnIn2Se4 | in-plane κ | **5.34** | 14^3 LBTE 5.1460 × RTA mesh correction 30^3/14^3 1.0197 + Wigner coherence 14^3 0.0884 (SMM19, phono3py 3.24.0) = 5.3357 |
| MnIn2Se4 | κ_zz | **1.03** | rest term 0.968 (0.9683, `kappa_zz_decompose.py` estimate, 14–30^3) + coherence κ_zz 0.064 (0.0643, IBDB19, phono3py 4.4.0) = 1.0326 |
| Mn2In2Se5 | in-plane κ (ordered) | **3.67** | 32^3 RTA 3.3691 × LBTE/RTA(10^3) 1.0417 + 16^3 coherence 0.1576 (SMM19, phono3py 4.4.0) = 3.6672 |
| Mn2In2Se5 | in-plane κ, spin-disordered — **仅作敏感性检验 / sensitivity check only** | 3.11 | 3.67 × R_xx(300 K) 0.8493 = 3.1145; NOT a quoted value |
| Mn2In2Se5 | κ_zz | **1.43** | rest plateau 24–32^3 1.315 (1.3150) + coherence κ_zz 0.113 (0.1131, SMM19, phono3py 4.4.0) = 1.4281 |

Main-text convention (2026-12-25): the main text keeps only **ferromagnetic ordered (FM)** and
**FM + VCA** (Mn/In antisite VCA). The 215 in-plane quoted value is **3.67** (FM ordered; do NOT
multiply by 0.849). The spin-disordered value 3.11 (3.67 × R_xx(300 K) 0.8493) is kept only as a
sensitivity check ("仅作敏感性检验"); it is not a main-text value and is not deleted.

Old values (FC3 without rotational constraint, superseded): MnIn2Se4 in-plane 4.67, κ_zz rest 0.648;
Mn2In2Se5 in-plane 3.37 (spin-disordered 2.89), κ_zz rest 0.977. Full old/new tables, checks and the κ
files: `test/fc3_rotfix/results/summary_tables.md` (commit 35fc9b9). The report text and the SI still
quote these old values and are not yet updated.

## Naming rules for old / superseded data (2026-12-23)

Old force constants and ShengBTE directories that must not be used were renamed (content unchanged, MD5
unchanged; only names and documentation). Nothing was deleted.

| suffix / marker | meaning | items |
|---|---|---|
| `_DO_NOT_USE` | superseded 4×4×1 fit, do not use for production | `test/MnIn2Se4/fit_cut3_6p45/fc2_441_DO_NOT_USE.hdf5` (old 4×4×1 FC2; the FC3 in the same directory is the superseded old FC3, see the table above); `test/MnIn2Se4/fit/fc2_DO_NOT_USE.hdf5`, `test/MnIn2Se4/fit/fc3_DO_NOT_USE.hdf5` (4×4×1 pheasy fit, superseded by the 4×4×2 FC2) |
| `_NOT_PRODUCTION` | not the production set | `test/Mn2In2Se5/fit/fc2_NOT_PRODUCTION.hdf5`, `test/Mn2In2Se5/fit/fc3_NOT_PRODUCTION.hdf5` (production FC2 is `Mn2In2Se5/fc/fc2.hdf5`; production FC3 is `test/fc3_rotfix/mninse_fc3_rotfix/fc3_Mn2In2Se5_rotfix.hdf5`) |
| `_INVALID` | invalid results (bad FC3 export or misplaced Mn in CONTROL) | `test/MnIn2Se4/shengbte_export_INVALID/`, `test/Mn2In2Se5/shengbte_export_INVALID/`, `test/MnIn2Se4/kappa_shengbte_11x11x11_INVALID/`, `test/MnIn2Se4/kappa_shengbte_20x20x5_INVALID/`, `Mn2In2Se5/data/kappa_INVALID/` |
| `DO_NOT_USE.md` | directory kept for history, superseded by the 4×4×2 results | `MnIn2Se4/03_fc_fits/`, `MnIn2Se4/05_kappa_hdf5/` (directories not renamed) |
| not renamed, still in use | step-1 fit structure that is NOT the production structure; superseded old FC3 | `test/Mn2In2Se5/fit/POSCAR` (step-1 fit cell, NOT the production structure of Mn2In2Se5 — the production structure is `Mn2In2Se5/POSCAR_relaxed` above); the old FC3 `test/MnIn2Se4/fit_cut3_6p45/fc3.hdf5` and `Mn2In2Se5/fc/fc3.hdf5` are superseded (see the table above). Note `test/MnIn2Se4/fit/POSCAR` IS the MnIn2Se4 production structure (listed above, line "structure (7-atom primitive cell)"). |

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