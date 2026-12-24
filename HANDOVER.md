# Handover and decision log

One entry per decision that changes a quoted number or a published conclusion, newest
last. Each entry: what was decided, by whom, and what it changes.

## Decisions

### 2026-11-27 — In2Mn2Se5 in-plane moves to the paramagnetic FC2 (spin disorder)

> **Superseded for the main text by the 2026-12-25 entry below** (main text keeps FM ordered and
> FM + VCA; 3.11 is a sensitivity check only). Kept for the record.

**Decision (user, 2026-11-27).** The in-plane lattice thermal conductivity of
In2Mn2Se5 is quoted from the spin-disordered (paramagnetic) FC2, not from the
ferromagnetic one. kappa_zz and In2MnSe4 are unchanged.

- Ratio: `R_xx(T) = kappa_xx(PM) / kappa_xx(FM_ctl)`, 16x16x4 mesh, production fc3,
  `R_xx = 0.822 (30 K), 0.837 (60 K), 0.848 (100 K), 0.853 (150 K), 0.855 (200 K),
  0.857 (300 K), 0.858 (>= 400 K)`, jackknife standard error `+/- 0.023` at 30 K and
  `+/- 0.018` from 300 K up. Stored in
  `dft/spin_disorder_fc2/results/R_xx_vs_T.json`, derived with
  `dft/spin_disorder_fc2/build_R_xx_vs_T.py` from
  `analysis/extrinsic/kappa_extrinsic.py bases` runs on the committed FC2 files.
- Effect: spin disorder lowers the in-plane single-crystal kappa by 14 %, above the
  5 % rule fixed before the run, so the in-plane L1 uses the PM FC2.
- 300 K quoted value: `3.37 -> 2.89` (3.37 x 0.857). The RTA ratio is applied to the
  LBTE + coherence value; that the same ratio holds for that composition is assumed,
  not demonstrated.
- Why kappa_zz is not rescaled: the same dataset cannot resolve the spin effect there
  (PM/FM_ctl jackknife 0.47-0.88, and the FM control is itself +22 % off production
  because the 0.01 A displacements do not resolve the interlayer force constants).
  kappa_zz therefore keeps the FM value and stays an upper bound from the FC3 cutoff.
  The paired-difference rerun that could resolve it was declined (option 1 of
  `dft/spin_disorder_fc2/results/KAPPA_VERDICT.md`, ~3-4 k core-h).
- Why In2MnSe4 is not rescaled: its spin-disorder effect was not computed.
- L3 is not refitted: switching only its in-plane basis would mix PM and FM inputs
  (a mixed basis would need a script change). The note added to L3 states that a PM
  in-plane basis would lower the intrinsic in-plane kappa by 14 % and mainly change
  the fitted L_eff.
- Figures: fig1 and fig2 scale the In2Mn2Se5 in-plane curves by R_xx(T) (fig2 also for
  the VCA curve, assuming spin and antisite effects multiply); kappa_zz is not scaled.
- **Update (same day): what happens to the L3 fit.** An earlier note said the texture s
  would be barely affected; a sensitivity test shows otherwise. Scaling the intrinsic
  in-plane mode contributions by R_xx(T) (κ_zz unchanged, 24³ bases, same fit and
  experiment data) moves L_eff at x = 0.19 from 22 to 36 nm, best s from 0.25 to 0.22,
  widens the acceptable s range from 0.15–0.28 to 0.04–0.26 and raises the fit rms from
  3.2 % to 4.2 %. So s is less well determined than the FM-based fit suggests. The test
  is approximate (it scales every mode by the same ratio instead of using PM mode-resolved
  rates); a quantitative s / L_eff needs a mixed-basis refit (PM in-plane, FM κ_zz).
- **Update (same day, option A): the proper mixed-basis L3 fit was done.** Bases for the
  spin-disordered FC2 were computed at 24^3 with the production FC3
  (`analysis/extrinsic/results/Mn2In2Se5_PM_m24/`, HanHai job 615462, 525 s intrinsic +
  3 x 45 s disorder). `analysis/extrinsic/mixed_basis_l3.py` fits L3 with kappa_xx from the
  PM bases and kappa_zz from the FM bases, everything else unchanged; it reproduces the
  published FM-basis fit exactly when both bases are FM (L = 22.1 nm, s = 0.233, rms 3.4 %).
  Mixed result at x = 0.19: L_eff = 30.7 nm (26.1-36.2), s = 0.203 (0.163-0.257),
  rms 4.5 %; with x free: x = 0.11, L = 18.7 nm, s = 0.233, rms 4.3 %. The L3 curve in the
  figures and the quoted L/s now use this mixed fit (FM-basis values kept for reference).
  The approximate sensitivity test reported earlier had overestimated the loss of s
  constraint (it predicted 0.04-0.26; the real fit gives 0.16-0.26).
- Files touched: `PROGRESS_REPORT_20261118.md`, `REPORT_MnIn2Se4_20261115.md` (§9.1),
  `README.md`, `test/figures/paper/README.md`, `analysis/disorder/README.md`,
  `test/figures/paper/make_paper_figures.py` and the regenerated fig1/fig2.

### 2026-12-25 — rotfix FC3 is production; main text keeps FM ordered and FM + VCA; 215 in-plane 3.67 (no 0.849); 3.11 sensitivity only

**Decision (user, 2026-12-25).** The rotational-constraint (rotfix) FC3 is the production FC3 for
both materials (`test/fc3_rotfix/mninse_fc3_rotfix/`, adopted 2026-12-24; `PRODUCTION_INPUTS.md`).
The old FC3 files are kept and marked "未加转动约束，已被替换". Of the 2026-11-27 spin-disorder
decision, the main text keeps only **ferromagnetic ordered (FM)** and **FM + VCA** (Mn/In antisite
VCA, recomputed with the rotfix FC3 in `test/fc3_rotfix/results/vca/`). The Mn2In2Se5 in-plane
quoted value is **3.67** (FM ordered: 32^3 RTA 3.3691 x LBTE/RTA(10^3) 1.0417 + 16^3 coherence
0.1576 = 3.6672); it is NOT multiplied by R_xx = 0.849. The spin-disordered value 3.11
(3.67 x 0.8493 = 3.1145) is kept only as a sensitivity check ("仅作敏感性检验"); it is not a
main-text value and is not deleted. Old-FC3 values (4.67 / 3.37, κ_zz 0.648 / 0.977) are
superseded.
