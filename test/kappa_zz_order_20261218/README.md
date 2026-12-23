# κ_zz ordering at 300 K: rotational-invariance and boundary-scattering sensitivity

Task (2026-12-18): check the ordering of κ_zz at 300 K between **MnIn₂Se₄** and **Mn₂In₂Se₅**.
No new DFT. Existing results are not overwritten; every output of this check lives in this
new directory (`test/kappa_zz_order_20261218/`). The only changes outside this directory are
the unit fix of task 3 (report/ + test/figures/scattering/, listed in §5).

## 0. Settings ("第 1 节的设置" = the 300 K baseline settings of report §1 "ordered (RTA 20³)")

| item | value |
|---|---|
| κ code | phono3py 4.4.0 (HanHai), RTA, `is_isotope=True` (natural isotopes) |
| mesh | 20×20×20 Γ-centred |
| T | 300 K |
| FC3 (unchanged) | MnIn₂Se₄: `test/MnIn2Se4/fit_cut3_6p45/fc3.hdf5` (6.45 Å, 4×4×1); Mn₂In₂Se₅: `Mn2In2Se5/fc/fc3.hdf5` (6.51 Å, 4×4×1) |
| supercell / primitive | MnIn₂Se₄: FC3 4×4×1, FC2 4×4×2, `primitive_matrix=[[1,1,2],[-1,-2,-1],[1,1,1]]`; Mn₂In₂Se₅: 4×4×1, 9-atom cell, `primitive_matrix="P"` |
| κ_zz | **rest of the zone** = total minus the contribution of the first Γ–Z q-point (the mesh-converged term); `scripts/analyze_kappa.py` uses the same Γ–Z definition as `test/MnIn2Se4/kappa_zz_decompose.py` |
| in-plane κ | ½(κ_xx + κ_yy) |
| band edges | 0–0.5, 0.5–1, 1–2, >2 THz |

Baseline (old) values at these settings (already in the repository; recomputed from the committed
`test/figures/scattering/kappa_baseline.hdf5` and `test/figures/scattering/mn2in2se5/kappa_baseline.hdf5`):
MnIn₂Se₄ in-plane **3.6884**, κ_zz total 0.8780, **κ_zz rest 0.6380**; Mn₂In₂Se₅ in-plane **2.9984**,
κ_zz total 1.3730, **κ_zz rest 0.9837**. → **κ_zz order (calculation): Mn₂In₂Se₅ higher, ×1.54**;
the experiment (Para 0.485 vs 0.320) has the opposite order.

## 1. Rotational-invariance sensitivity

### 1a. Mn₂In₂Se₅ — FC2 swapped to `test/Mn2In2Se5/fit/fc2_NOT_PRODUCTION.hdf5` (4×4×1), FC3 unchanged

The two C44 routes of the 4×4×1 FC2s (q∥c interlayer TA, and in-plane q with the c-polarised TA branch
identified from the dynamical-matrix eigenvectors, `scripts/c44_generic.py`):

| FC2 | C44(q∥c) | C44(in-plane c-pol) | consistent? |
|---|---:|---:|---|
| `Mn2In2Se5/fc/fc2.hdf5` (old production, used for the baseline κ) | 10.269 | 8.479 | no |
| `test/Mn2In2Se5/fit/fc2_NOT_PRODUCTION.hdf5` (swap) | **9.509** | **9.524** | **yes** |

κ with the swapped FC2 (HanHai job 652734, 64 threads, ~318 s) — new vs old:

| quantity | old (`fc/`) | new (`fit/`) | change |
|---|---:|---:|---:|
| in-plane κ | 2.9984 | **2.9910** | −0.25 % |
| κ_zz total | 1.3730 | 1.3585 | −1.06 % |
| **κ_zz rest** | 0.9837 | **0.9679** | **−1.60 %** |

Frequency-band contributions (W m⁻¹ K⁻¹, sum = total):

| band (THz) | in-plane old | in-plane new | κ_zz rest old | κ_zz rest new |
|---|---:|---:|---:|---:|
| 0–0.5 | 0.1695 | 0.1659 | 0.4748 | 0.4544 |
| 0.5–1 | 0.6247 | 0.6176 | 0.2798 | 0.2845 |
| 1–2 | 1.6214 | 1.6272 | 0.1496 | 0.1488 |
| >2 | 0.5829 | 0.5804 | 0.0795 | 0.0803 |

**Result:** the self-consistent FC2 changes κ by ≤1.6 %; the ordering is unchanged
(Mn₂In₂Se₅ κ_zz rest 0.968 vs MnIn₂Se₄ 0.638).

### 1b. MnIn₂Se₄ — FC2 refitted from the same 4×4×2 7-frame displacement data with rotational sum rules

Data: the 7 symmetry-reduced frames of `test/MnIn2Se4/fc2_442_phonon/frames/disp-0000{1..7}`
(224 atoms, 0.02 Å); forces from the OUTCARs on HanHai
(`~/work/MnIn2Se4_441/phonon-dft-cpu/step2_disp/disp-*/OUTCAR`, 7 OUTCARs) extracted by
`scripts/extract_442_forces.py` to `fc2_refit/dataset_disps.npy` / `dataset_forces.npy`.
(The old production FC2 at `test/MnIn2Se4/fc2_442_phonon/fc2.hdf5` is phonopy's finite-displacement
fit of these frames, without rotational constraints.)

**Refit (tool):** pheasy (order 2, full pair space, symmetry + translational ASR, **RASR = BHH**, i.e.
Born-Huang + Huang rotational sum rules) — the same fitter/setting that produced the self-consistent
Mn₂In₂Se₅ `fit/` FC2. Command and metadata: `fc2_refit/pheasy_OLS_BHH_settings.json`,
`fc2_refit/pheasy_fit_manifest.json`; fit residual 3.37 % (RMSE 2.6·10⁻⁴ eV/Å), 1368 IFCs → 705 free
parameters after symmetry + ASR + BHH (78 invariance rows, rank 5). The same fit without RASR
reproduces the phonopy FC2 (see table), which validates the setup.

**C44 check (the gate asked for in the task):**

| FC2 | C44(q∥c) GPa | C44(in-plane c-pol) GPa | note |
|---|---:|---:|---|
| MnIn₂Se₄ phonopy 4×4×2 (old production) | **9.540** | **6.058** | inconsistent: rotational invariance violated |
| MnIn₂Se₄ pheasy OLS **+ BHH** (refit, full pairs) | **6.459** | **6.410** | **self-consistent** |
| MnIn₂Se₄ pheasy OLS, no RASR (validation) | 9.579 | 6.056 | reproduces the phonopy FC2 |
| MnIn₂Se₄ pheasy OLS, Huang only | 10.523 | 6.032 | not consistent |
| MnIn₂Se₄ pheasy OLS, Born-Huang only | 4.248 | 6.463 | not consistent |
| MnIn₂Se₄ pheasy OLS BHH, pair cutoff 6.5 Å | 13.874 | 12.568 | consistent within 10 %, value shifts |
| MnIn₂Se₄ pheasy OLS BHH, pair cutoff 8.0 Å | 4.980 | 4.974 | consistent, value shifts |
| Mn₂In₂Se₅ `fit/` 4×4×1 (reference) | 9.509 | 9.524 | self-consistent |
| DFT elastic tensor (`MnIn2Se4_441/elastic-dft-cpu`, jzzn) | 9.402 | 8.81–9.40 | C14 = −2.244 GPa mixes the in-plane c-pol branch; with C14=0 the route is 9.402 (1338 m/s), at maximal C14 coupling 8.81 GPa (1296 m/s) |

Additional hiPhive 2-body cluster-space fits of the same 7 frames (`scripts/scan_hipphive.py`,
`fc2_refit/hipphive_scan*.json`): with BHH the two routes are self-consistent, but the common value
depends strongly on the pair cutoff (6.5 Å: 14.8/13.3; 7.0 Å: 14.4/13.1; 7.5 Å: 5.17/5.16; 8.0 Å:
0.35/0.09 GPa). No cutoff gives 9.4–9.5 in both routes.

**Gate conclusion (honest):** enforcing the rotational sum rules on the same 7-frame 4×4×2 data makes
the two C44 routes self-consistent, but the common value is **≈6.4 GPa**, not 9.4–9.5 GPa; the
original q∥c value 9.54 GPa (close to the DFT elastic 9.402) is not preserved. The 7-frame dataset
does not pin the elastic channels (the refit with/without RASR fits the forces equally well,
residual 3.37 %; the in-plane C44 is 9.58 → 6.46 GPa from 5 constraints in a 705-parameter fit).
So the task's gate "C44 都在 9.4–9.5 GPa 左右" is **not met** by this refit; the κ below is still
computed with the self-consistent (BHH) refit FC2 to measure the sensitivity.

**κ with the refit FC2** (HanHai job 652836, 32 threads, phono3py 4.4.0, RTA, same FC3 6.45 Å; net
result is thread-count independent) — new vs old:

| quantity | old (phonopy 4×4×2) | new (pheasy 4×4×2 BHH) | change |
|---|---:|---:|---:|
| in-plane κ | 3.6884 | **3.7265** | +1.03 % |
| κ_zz total | 0.8780 | 0.8291 | −5.57 % |
| **κ_zz rest** | 0.6380 | **0.6262** | **−1.85 %** |

Frequency-band contributions (W m⁻¹ K⁻¹, sum = total):

| band (THz) | in-plane old | in-plane new | κ_zz rest old | κ_zz rest new |
|---|---:|---:|---:|---:|
| 0–0.5 | 0.1533 | 0.1743 | 0.2760 | 0.2597 |
| 0.5–1 | 0.8202 | 0.8372 | 0.1699 | 0.1756 |
| 1–2 | 2.0149 | 2.0135 | 0.0856 | 0.0840 |
| >2 | 0.6999 | 0.7014 | 0.1065 | 0.1070 |

**Result:** the rotational-invariance refit changes MnIn₂Se₄ κ_zz rest by −1.85 % and in-plane κ by
+1.0 %; the κ_zz ordering is unchanged: with both FC2 swaps, Mn₂In₂Se₅ κ_zz rest 0.968 vs
MnIn₂Se₄ 0.626 → **Mn₂In₂Se₅ higher by ×1.55** (old ×1.54).

## 2. Boundary scattering (`--boundary-mfp`, μm)

Baseline FC2/FC3 (unchanged) and the same settings as §0; six L values in one job per material
(HanHai jobs 652735 and 652736, 64 threads; 300 K RTA, `is_isotope=True`, `boundary_mfp=L`).

| L (μm) | MnIn₂Se₄ in-plane | MnIn₂Se₄ κ_zz total | MnIn₂Se₄ κ_zz rest | Mn₂In₂Se₅ in-plane | Mn₂In₂Se₅ κ_zz total | Mn₂In₂Se₅ κ_zz rest | κ_zz rest ratio 215/124 | in-plane ratio 215/124 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.01 | 1.4348 | 0.1816 | 0.1805 | 1.1941 | 0.1993 | 0.1982 | 1.098 | 0.832 |
| 0.02 | 1.9425 | 0.2455 | 0.2433 | 1.5796 | 0.2749 | 0.2729 | 1.122 | 0.813 |
| 0.05 | 2.5803 | 0.3425 | 0.3373 | 2.0710 | 0.3967 | 0.3919 | 1.162 | 0.803 |
| 0.1 | 2.9636 | 0.4200 | 0.4099 | 2.3778 | 0.5028 | 0.4934 | 1.204 | 0.802 |
| 0.2 | 3.2416 | 0.4957 | 0.4764 | 2.6092 | 0.6167 | 0.5985 | 1.256 | 0.805 |
| 0.5 | 3.4712 | 0.5895 | 0.5465 | 2.8072 | 0.7714 | 0.7291 | 1.334 | 0.809 |
| ∞ (baseline) | 3.6884 | 0.8780 | 0.6380 | 2.9984 | 1.3730 | 0.9837 | 1.542 | 0.813 |

**Order flips:** **none** in L = 0.01–0.5 μm, for either the rest-term or the total κ_zz:
Mn₂In₂Se₅ κ_zz is higher at every L (ratio 1.10 at L = 0.01 μm, growing to 1.33 at 0.5 μm and 1.54
at L = ∞); in-plane κ is higher in MnIn₂Se₄ at every L (ratio 0.80–0.83). The calculated κ_zz order is
therefore robust against boundary scattering in this range; it does not become the experimental order
(MnIn₂Se₄ Para > Mn₂In₂Se₅ Para) even at L = 0.01 μm. (The total and rest-term κ_zz differ only at
L ≥ 0.1 μm: the first Γ–Z q-point contribution, which is the quadrature artifact, is strongly
suppressed by boundary scattering.)

## 3. Fix of the scattering-rate units (τ⁻¹ = 4πΓ, not 2Γ)

`report/export_plot_data.py` wrote `tau_inv_*_ps = gamma * 2.0` (2Γ, missing 2π; the correct
scattering rate is τ⁻¹ = 2·(2πΓ) = 4πΓ ps⁻¹ with Γ in THz, as in `octahedra_analysis.py`). Fixed:

* `report/export_plot_data.py`: `tau_inv_3ph_*` and `tau_inv_disorder_*` now `gamma * 4π`
  (= old value × 2π); CSV header comment says `tau^-1 = 4 pi Gamma (ps^-1), Gamma in THz`.
  → `report/plot_data/scattering_MnIn2Se4_300K.csv`, `scattering_Mn2In2Se5_300K.csv` regenerated.
* `report/plot_figures.py` (fig4): y-limits widened to follow the ×2π values
  (3-phonon 1e-4–10, disorder 1e-21–200); y-label τ⁻¹ (ps⁻¹) unchanged (now correct).
  → `report/figures/fig4_scattering_300K{,_zh}.{png,pdf}` regenerated.
* `report/make_report_html.py` / `_zh.py`: §6 lead text "τ⁻¹ = 2Γ" → "τ⁻¹ = 4πΓ";
  → `report/calc_vs_experiment_report{,_zh}.html` regenerated.
* `test/figures/scattering/plot_scattering_figure.py`, its `mn2in2se5/` copy and
  `analysis/plotting/plot_scattering_compare.py`: `FACTOR = 4π`, y-limits updated;
  → `test/figures/scattering/{,mn2in2se5/}scattering_compare.{png,pdf}` regenerated.
* Ratios and crossover frequencies are unaffected (×2π is a common factor); absolute values in the
  CSVs and fig4 are ×2π the old ones. fig1–fig3 were regenerated identically (only metadata changed)
  and restored from HEAD; only fig4 and the scattering CSVs differ.

Regenerated on 3090 (`~/work/kappa_zz_order_20261218/report_env/repo`, SimHei installed there so the
Chinese labels match the committed figures).

## 4. Files and reproduction

| path | content |
|---|---|
| `README.md` | this file |
| `results/analysis_MnIn2Se4_boundary.json`, `analysis_Mn2In2Se5.json`, `analysis_MnIn2Se4_swap.json` | per-file κ, rest term, band contributions (`scripts/analyze_kappa.py`) |
| `results/summary_tables.md`, `summary.json` | the tables of §1–§2 (`scripts/summarize.py`) |
| `kappa_hdf5/` | per-mode phono3py outputs of the new runs (FC2 swaps ×2, boundary ×12) |
| `fc2_refit/` | 4×4×2 displacement/force dataset, refit FC2 (`fc2_pheasy442_OLS_BHH.hdf5`) and validation FC2 (`fc2_pheasy442_noRASR.hdf5`), C44 JSONs, pheasy manifest/settings, hiPhive scans |
| `scripts/` | extraction (`extract_442_forces.py`), C44 routes (`fc2_common.py`, `c44_one.py`, `c44_generic.py`, `azimuth_c44.py`), refit checks (`project_sr*.py`, `check_variant_constraints.py`, `scan_hipphive.py`), κ analysis (`analyze_kappa.py`, `summarize.py`), HanHai job (`run_kappa_job.py`) |
| `hanhai_jobs/` | sbatch scripts actually used (swap215 652734, b124 652735, b215 652736, swap124_b 652836; jobs ran HanHai in `~/work/kappa_zz_order_20261218`) |

Cluster locations: HanHai `~/work/kappa_zz_order_20261218/` (κ inputs/outputs; `out/swap215`,
`out/swap124_b`, `out/b124_L*`, `out/b215_L*`); 3090 `~/work/kappa_zz_order_20261218/` (post-processing:
pheasy refit, C44 checks, analysis, report regeneration; `pheasy_442/`, `fc2_refit/`, `results/`,
`kappa_hdf5/`, `report_env/`).

Notes/caveats:

* "按第 1 节的设置" was taken as the 300 K baseline settings of the report §1 "ordered (RTA 20³)" row
  (20³, RTA, natural isotopes, FC3 unchanged, κ_zz rest term, in-plane ½(xx+yy)). The §1 "value to
  quote" additionally contains LBTE + Wigner coherence (+ R_xx for Mn₂In₂Se₅ in-plane); those
  corrections were not recomputed for the new FC2. The relative κ changes above are the RTA ones.
* The κ runs of the two swaps used 32/64 threads but the same phono3py 4.4.0 and settings; the RTA
  result does not depend on the thread count.
* The FC3 used for every run is unchanged; no new DFT was run.
