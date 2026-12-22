# Bond-length splitting vs Γ phonons: MnSe₆ octahedra (first step)

Tests whether the short/long Mn–Se bond splitting of the MnSe₆ octahedra softens the low-frequency Γ modes
(the aim: does removing/adding the splitting move the 1.536 THz Eg mode of Mn₂In₂Se₅?).

Two series, lattice and all non-Mn atoms fixed (from the relaxed cells), only Mn coordinates changed, no relaxation:

| series | cell | Mn1 fractional | Mn2 | MAGMOM | runs |
|---|---|---|---|---|---|
| 215 λ=0.0 / 0.5 / 1.5 FM | Mn₂In₂Se₅ `Mn2In2Se5/POSCAR_relaxed` (9 atoms) | λ × the original off-centering | −Mn1 (mod 1) | 5 5 7*0 | 54 disp + ref |
| 215 λ=0.5 AFM | same | same as λ=0.5 FM | −Mn1 | 5 −5 7*0 | 54 + 1 |
| 124 δ=0 / 0.0589 / 0.1177 FM | MnIn₂Se₄ `test/MnIn2Se4/fit/POSCAR` (7 atoms) | Mn at (0,0,0) + δ along c | – | 5 6*0 | 42 + 1 |

λ = fraction of the original Mn off-centering (1 = `POSCAR_relaxed`), δ = Mn displacement along c in Å.
215 λ=1 FM/AFM are the existing `dft/spin_phonon_gamma` runs (not recomputed). 7 new groups, 349 VASP runs total.

## Files

- `prepare_split.py` — imports `dft/spin_phonon_gamma/prepare.py`, uses its `write_run()` (same INCAR/KPOINTS 8×8×2, ±0.01 Å phonopy displacements), only the Mn coordinates and MAGMOM change; checks the shared INCAR tags against production S2 and verifies every Mn–Se bond length against the task table (tolerance 0.0005 Å) before writing. Usage:
  `python dft/split_gamma/prepare_split.py --repo . --out $HOME/work/split_gamma_run --potcar <Mn In Se POTCAR>`
- `check_refs.py` — checks the 7 reference runs: finished, SCF converged (not NELM), |Mn moment| > 4 μB with the intended sign, total magnetization (215 FM ≈ 10, 124 ≈ 5, AFM ≈ 0), Mn1 z force sign and magnitude (15 %), 215 Mn2 = −Mn1, 124 δ=0 |Fz| < 0.005; AFM group force reported only.
  `python dft/split_gamma/check_refs.py --repo . --work $HOME/work/split_gamma_run`
- `run_config.sh` — unchanged copy from `dft/spin_phonon_gamma`: `sbatch run_config.sh <dir> ref` then `disp`.
  **Partition note (user approved A, 2026-12-23)**: `cpu192` was full (~56 free cores, scheduler ETA ~24 h), so the jobs were submitted to `cpu192-mem-64G` with the script unchanged: `sbatch --partition=cpu192-mem-64G [--nodelist=cu66] run_config.sh <dir> ref|disp`.
  On nodes cu96/cu97 the first 124 ref/disp jobs failed instantly (exit 127, `vasp_std: libquadmath.so.0: cannot open shared object file`); on cu66 the same script runs fine, so the 124 disp jobs were pinned to cu66 (`--nodelist=cu66`). Not a DFT-settings issue.
  `run_split_pipeline.py` (gated: refs -> check_refs -> disp), `wait_disp_final.py` (waits disp, pulls OUTCARs, runs `analyse_split.py`).
- `analyse_split.py` — reuses `analyse.py` (`read_outcar`, `check_run`, `gamma_modes`); forces minus the same group's ref forces; modes tracked by eigenvectors via the doublet subspace overlap S = ½ Σ|<e_i|e_j>|² (S < 0.9 lists all candidates, no forced match); 215 tracked from λ=1 FM (Eg 1.536, Eu 2.466, A1g 1.738) and from λ=1 AFM (Eg 1.490); 124 tracked from δ=0 (Eg ≈ 2.85) after checking δ=0 against the existing 4×4×2 FC2 Γ frequencies (2.244, 2.848, 4.190, 5.007 THz; 3 % gate).
  `python dft/split_gamma/analyse_split.py --repo . --work $HOME/work/split_gamma_run --prev-work $HOME/work/split_gamma_prev`

## Criteria (fixed before the runs; predictions from the existing FC3 extrapolation, reference only)

noise = max splitting of doublets below 3 THz over all structures.

| test | condition | prediction (THz) |
|---|---|---|
| 215 Eg | λ=0→0.5→1→1.5 monotone decreasing, adjacent diff > 5×noise | 1.746 / 1.659 / 1.536 / 1.380 |
| 215 Eu | report only | 2.80 / 2.70 / 2.47 / 2.12 |
| 124 Eg | δ=0→0.0589→0.1177 monotone decreasing, adjacent diff > 5×noise | ~2.85 / 2.80 / 2.65 |
| 215 AFM | Eg at λ=0.5 higher than λ=1 (1.490) | – |

Not matching the predictions is not a failed calculation; imaginary frequencies are reported as they are; no parameter changes.

## Results

See `results/` (`results_split.json`, `analyse_split.log`, `ref_checks.json`, `manifest.json`).
Work directories: `~/work/split_gamma_run` (runs, on jzzn and copied back for analysis) and `~/work/split_gamma_prev` (λ=1 FM/AFM OUTCARs from `spin_phonon_gamma_run`).
Only scripts, results JSON, logs and this README are committed; no OUTCAR/WAVECAR/POTCAR.
