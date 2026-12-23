# Bond-length splitting vs supercell FC2 and in-plane kappa (second step)

Recomputes the 4×4×1 supercell (144-atom) FC2 of Mn₂In₂Se₅ for two Mn off-centering values and
computes the in-plane κ_in, to test whether the short/long Mn–Se bond splitting softens the low Γ
phonons enough to lower κ_in. Step 1 (`../split_gamma/`) showed that removing the splitting raises the
215 Eg mode 1.535 → 1.743 THz and increasing it lowers it to 1.407 THz; this step asks what that does to κ.

## 1. What is computed

- Exactly the `FM_ctl` setup of `../spin_disorder_fc2/`: 4×4×1 supercell (144 atoms), same INCAR, KPOINTS (Γ 2×2×2),
  POTCAR (Mn In Se, md5 78e733da…) and VASP 6.4.3. `prepare_split_fc2.py` imports `prepare.py`'s `load_supercell()`
  and `write_run()`; the job script is the original `run_set.sh` (48 cores, jzzn).
- Frames: the committed `frames.npz` `FM_ctl` set, **all 9 frames** (frame 9 = −frame 1), used unchanged.
  λ=1 is the existing `../spin_disorder_fc2/results/fc2_FM_ctl.hdf5` (not recomputed).
- Structure: only the 32 Mn are moved along Cartesian z from the relaxed (λ=1) supercell: layer=0 by +dz, layer=1 by −dz
  (`load_supercell()` returns `layer`); lattice and all other atoms unchanged; no relaxation.

| set | layer=0 Mn | layer=1 Mn | short / long Mn–Se (Å) | runs |
|---|---|---|---|---|
| `l0.0` | +0.11767 Å | −0.11767 Å | 2.7369 / 2.7369 | 1 ref + 9 frames |
| `l0.5` | +0.05883 Å | −0.05883 Å | 2.7063 / 2.7683 | 1 ref + 9 frames |

Bond-length check before writing: all 32 Mn × 6 Mn–Se bonds, tolerance 0.0005 Å → max deviation 0.0000 Å (PASS).
20 VASP runs total. Work directory `~/work/split_fc2_run/` (outside the repository).

## 2. Gates (ref first, then disp)

| check | l0.0 | l0.5 |
|---|---:|---:|
| E (eV), ±0.03 | −726.972 | −728.148 |
| layer=0 Mn Fz (eV/Å), ±5 % | −0.836 | −0.414 |
| total magnetization (μB) | ≈ 159.8 | ≈ 159.8 |

layer=1 Fz = −layer=0; every Mn |m| > 4 μB; SCF not at NELM; large static forces are expected, no relaxation.
`check_refs.py` implements these; `run_split_fc2_pipeline.py` stops (no disp submitted) if any fails.

## 3. Fit and checks

`analyse_split_fc2.py`: forces minus the same set's ref; all 9 frames; `../spin_disorder_fc2/analyse.py`'s `fit_fc2()`;
reports the fit residual and the even/odd force ratio (frame 1 vs frame 9; FM_ctl: 1.84 % and 2.20 %);
Γ frequencies from the fitted FC2, Eg/Eu tracked by eigenvector against step 1 (`../split_gamma/`), gate ≤ 2 %
(step 1: Eg 1.743 / 1.653, Eu 2.899 / 2.741 THz); modes below 1 THz reported only.
Writes the fitted FC2 (`fc2_l0.0.hdf5`, `fc2_l0.5.hdf5`) and the difference FC2
`fc2_diff_λ.hdf5` = FC2(production) + [FC2(fit λ) − FC2(FM_ctl)].

## 4. Kappa

`run_kappa_split_fc2.py` runs `analysis/extrinsic/kappa_extrinsic.py bases --poscar … --dim 4 4 1 --mesh 16 16 4
--fc3 Mn2In2Se5/fc/fc3.hdf5` on A800 (phono3py 4.4.0, `~/miniconda3/envs/mace`, env of the previous κ runs):
`prod`, `FM_ctl`, `fit_l0.0`, `fit_l0.5`, `diff_l0.0`, `diff_l0.5`; `--poscar` = step-1 `215_l0.0_FM/ref/POSCAR`, `215_l0.5_FM/ref/POSCAR`,
`Mn2In2Se5/POSCAR_relaxed` for λ=1. `kappa_split_fc2.py` makes the tables:
- R_direct(λ) = κ_xx(fit λ) / κ_xx(FM_ctl);
- R_diff(λ) = κ_xx(diff λ) / κ_xx(production);
- 300 K κ_xx-weighted mean 4πΓ over 1–2 THz modes (λ=0, 0.5, 1).

Checks: FM_ctl κ_xx(300 K) = 2.979 ±1 %; the two R of each λ within 5 %. Decision (pre-set, 300 K, R_direct(0.5)):
≥ 1.15 成立 (splitting significantly lowers κ_in); 1.05–1.15 intermediate; < 1.05 not supported.
FC3 extrapolation predicted R(0.5) ≈ 1.40, R(0) ≈ 1.46 (reference only).
κ_zz is listed as numbers only (FM_ctl κ_zz is 22 % above production; this method cannot resolve it).

## 5. Files

`prepare_split_fc2.py`, `check_refs.py`, `analyse_split_fc2.py`, `kappa_split_fc2.py`, `run_kappa_split_fc2.py`,
`run_split_fc2_pipeline.py`, `run_set.sh` (original), `results/` (ref_checks.json, results_split_fc2.json,
analyse_split_fc2.log, kappa_split_fc2.json, fc2_*.hdf5), `README.md`.
Not committed: OUTCAR, WAVECAR, POTCAR, bases.npz (regenerate with the command above).

## 6. Results

(filled when the runs finish)
