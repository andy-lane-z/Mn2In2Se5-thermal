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

## Results (2026-12-23, first step complete)

See `results/` (`results_split.json`, `analyse_split.log`, `ref_checks.json`, `manifest.json`).
Work directories: `~/work/split_gamma_run` (runs, on jzzn and copied back for analysis) and `~/work/split_gamma_prev` (λ=1 FM/AFM OUTCARs from `spin_phonon_gamma_run`).
Only scripts, results JSON, logs and this README are committed; no OUTCAR/WAVECAR/POTCAR.

**Gates.** refs: all 7 PASS (SCF n_el 20–23 < 300, |m(Mn)| > 4 μB with correct signs, M_tot 9.985/4.984/0.0000, Mn1 Fz sign and magnitude within 1.4 % of the reference table, Mn2 = −Mn1, 124 δ=0 |Fz| < 0.001).
124 δ=0 vs the existing 4×4×2 FC2: modes 2.2438 / 2.8484 / 4.1901 / 5.0065 → 2.2393 / 2.8488, 2.8491 / 4.1906 / 5.0082, **max |diff| 0.20 %** (3 % gate PASS); all 18 optical modes within 1 %.
No imaginary frequencies (lowest optical 0.669 THz).

**Tracked modes (mean of the doublet branch, THz; S = doublet-subspace overlap):**

| series | λ=0 / δ=0 | λ=0.5 | λ=1 | λ=1.5 |
|---|---|---|---|---|
| 215 Eg | **1.7434** (S 0.979) | **1.6529** (0.998) | **1.5354** | **1.4070** (0.999) |
| 215 Eu | **2.8993** (0.906) | **2.7408** (0.984) | **2.4658** | **2.1173** (0.993) |
| 215 A1g (singlet) | 1.7467 (0.978) | 1.7453 (1.000) | 1.7360 | 1.7212 (1.000) |
| 124 Eg | **2.8490** | **2.8132** (S 0.987) | – | **2.7160** (S 0.956 at δ=0.1177) |
| 215 AFM Eg | – | **1.6077** (S 0.998) | **1.4895** (prev AFM) | – |

Doublet splitting of the tracked modes ≤ 0.0024 THz. noise = max splitting of doublets < 3 THz over all 9 structures = **0.0047 THz** (5×noise = 0.0235 THz).
At λ=0 the Eg doublet (1.7426/1.7441) and A1g (1.7467) are only 0.003 THz apart: eigenvector tracking still separates them (S 0.979 / 0.978), an index-based match would be ambiguous.

**Criteria (all three 成立):**
- 215 Eg monotone decreasing λ=0→0.5→1→1.5, adjacent diffs 0.0905 / 0.1175 / 0.1284 THz > 5×noise: **成立** (prediction 1.746/1.659/1.536/1.380: actual 1.7434/1.6529/1.5354/1.4070).
- 124 Eg monotone decreasing δ=0→0.0589→0.1177, adjacent diffs 0.0358 / 0.0972 THz > 5×noise: **成立** (prediction ~2.85/2.80/2.65: actual 2.8490/2.8132/2.7160).
- 215 AFM Eg at λ=0.5 (1.6077) > λ=1 (1.4895): **成立**.
- 215 Eu (report only): 2.8993 / 2.7408 / 2.4658 / 2.1173 (prediction 2.80/2.70/2.47/2.12).
- ν² vs bond difference (long−short): 215 Eg 3.0394 / 2.7321 / 2.3575 / 1.9796 at d_bond 0 / 0.0620 / 0.1238 / 0.1856 Å; 124 Eg 8.1168 / 7.9141 / 7.3767 at 0 / 0.0584 / 0.1166 Å.
- **Correction (2026-12-23, user)**: the 215 λ=1 Mn–Se bond lengths are **2.6768 / 2.8006 Å** (exact 2.67676 / 2.80062; d_bond = 0.1239 Å exact, 0.1238 from the rounded bond lengths). The first-step report's "2.6760 / 2.7999 Å" was wrong; the frequencies, criteria and all other values are unaffected (the tracking used the actual structure).

**Cost / anomalies.** 213 core-hours (48 cores/job): refs 7.1, disp 206 (215: 4×44.8–45.0 min; 124: 3×24.4–27.0 min). 6 jobs (3 refs + 3 disp of the 124 series) failed after 4 s on nodes cu96/cu97 (`libquadmath.so.0` missing, exit 127) — resubmitted pinned to cu66 with `--nodelist=cu66`; all completed. No parameter or setting changed.
