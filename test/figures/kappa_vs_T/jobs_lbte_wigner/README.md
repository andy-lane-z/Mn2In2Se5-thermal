# Plan: LBTE and Wigner coherence for the ordered and the VCA crystal, κ(T)

**Status (2026-11-19): ready to run, not run yet.** Driver tested on 6³ / 4³ meshes
in a phono3py 3.24.0 environment (results in `test_m6/`).

## Why

Every κ(T) curve in the report — ordered and VCA — is the **RTA population term**.
The 300 K values to quote (report §1, §2.4) add two corrections, but only for the
**ordered** crystal and only at **300 K**:

- LBTE instead of RTA (in-plane +24 % for MnIn₂Se₄, +5.9 % for Mn₂In₂Se₅);
- the Wigner coherence term (+2–5 % in-plane, +10–12 % κ_zz).

These factors cannot be reused for the VCA crystal. Strong elastic disorder
scattering is resistive, so the LBTE correction should shrink, and the larger
linewidths make the coherence term grow. The 6³ test already shows both
(MnIn₂Se₄, 300 K, coarse mesh, qualitative only):

| 6³, 300 K | LBTE / RTA, in-plane | coherence / RTA, in-plane | coherence / RTA, κ_zz |
|---|---:|---:|---:|
| ordered | 1.31 | 0.04 | 0.05 |
| VCA (i = 0.44) | **1.10** | **0.16** | **0.13** |

The jobs below give LBTE/RTA and coherence/RTA as a function of T for both
cases. They are then applied to the converged RTA curves, so the figures show
the best treatment at every temperature and the stars of report §4 are no longer
needed.

## What the driver does

`run_lbte_wigner.py --material M --cases C` runs, for each case, on one mesh:

| step | phono3py call | output |
|---|---|---|
| `rta` | `run_thermal_conductivity()` | RTA population (reference on the same mesh) |
| `lbte` | `run_thermal_conductivity(is_LBTE=True)` | direct LBTE solution |
| `coherence` | 3.x: `conductivity_type="wigner"`; 4.x: `transport_type="IBDB19"` | Wigner-RTA population + coherence |

- Isotopes: ordered = natural isotopes; VCA = averaged site masses + mass variances.
- VCA site model (same as the existing 20³ runs and the L3 model; x = fraction of all Mn on In sites):
  MnIn₂Se₄ x = 0.44 (Range et al. 1991) → 81.29 / 101.65 amu, g = 0.1337 / 0.0595;
  Mn₂In₂Se₅ x = **0.19** (Williams et al. 2024, ESI Table S7) → 66.32 / 103.44 amu, g = 0.1255 / 0.0516.
- **Version rule for the coherence term** (REPORT §7): 4.4.0 `SMM19` is wrong for
  MnIn₂Se₄, so on 4.x the driver uses `IBDB19`; on 3.x it uses `wigner` (SMM19 of 3.24.0).
  Both are accepted. Do not change this to SMM19 on 4.x.
- Writes `result_<MAT>_<case>_m<N>.json`: κ per T for each step and the ratios
  `lbte_over_rta` and `coherence_over_rta`. κ_zz in this file is the plain mesh
  total (it still contains the Γ–Z artifact); only the ratios and the absolute
  coherence term are used later.

## Jobs (HanHai, `submit.sh`)

**Revised 2026-11-19 after job 459221.** LBTE cost grows almost linearly with the
number of temperatures (measured at 8³, 4 cores: RTA 28 s for 1 or 9 T; LBTE
98 s for 1 T and 611 s for 9 T, i.e. ≈ 33 s fixed + 64 s per T). The first
estimate assumed a temperature-independent cost and was 4–5× too low. Job 1
(MnIn₂Se₄ 14³, 9 T) runs at ≈ 45 min per temperature on 64 threads.

The LBTE/RTA ratio hardly depends on the mesh (MnIn₂Se₄ in-plane 1.246 at 11³,
1.240 at 14³), so **Mn₂In₂Se₅ LBTE runs on 12³** (cost per T 0.88× that of
MnIn₂Se₄ 14³; 16³ would be 4.6×, ≈ 3.5 h per T). Its coherence term (Wigner-RTA,
cost like RTA, independent of the number of T) stays on 16³.

Memory: LBTE holds the collision matrix of all requested temperatures at once:
2.6 GB per T for MnIn₂Se₄ 14³, 1.9 GB per T for Mn₂In₂Se₅ 12³, plus a similar
amount for the solver.

| # | job | command | memory | time (64 threads) |
|---|---|---|---:|---:|
| 0 | smoke test (done: 459142) | `python3 run_lbte_wigner.py --material MnIn2Se4 --mesh 6 --temps 100 300` | < 1 GB | 2 min (4 cores) |
| 1 | MnIn₂Se₄ ordered, 14³, 9 T (running: 459221) | `sbatch --export=ALL,MAT=MnIn2Se4,CASE=ordered submit.sh` | ≈ 50 GB | ≈ 7–8 h |
| 2 | MnIn₂Se₄ VCA, 14³, 9 T (queued: 459595) | `sbatch --export=ALL,MAT=MnIn2Se4,CASE=vca submit.sh` | ≈ 50 GB | ≈ 7–8 h |
| 3L | Mn₂In₂Se₅ ordered, **LBTE on 12³**, 9 T | `sbatch --export=ALL,MAT=Mn2In2Se5,CASE=ordered,MESH=12,STEPS="rta lbte" submit.sh` | ≈ 35 GB | ≈ 6–7 h |
| 4L | Mn₂In₂Se₅ VCA (x = 0.19), LBTE on 12³, 9 T | same as 3L with `CASE=vca` | ≈ 35 GB | ≈ 6–7 h |
| 3C | Mn₂In₂Se₅ ordered, **coherence on 16³**, 9 T | `sbatch --export=ALL,MAT=Mn2In2Se5,CASE=ordered,STEPS="rta coherence" submit.sh` | ≈ 20 GB | ≈ 1 h |
| 4C | Mn₂In₂Se₅ VCA (x = 0.19), coherence on 16³, 9 T | same as 3C with `CASE=vca` | ≈ 20 GB | ≈ 1 h |
| 5 | Mn₂In₂Se₅ VCA (x = 0.19), RTA only, 20³, 12 T, per-mode hdf5 | `sbatch --export=ALL,MAT=Mn2In2Se5,CASE=vca,MESH=20,STEPS=rta,WRITE_KAPPA=1,TEMPS="30 60 90 100 120 150 200 300 400 500 600 700" submit.sh` | ≈ 20 GB | ≈ 1 h |

The former jobs 3a–c / 4a–c (16³, LBTE, 3 × 3 T) are withdrawn: ≈ 11 h each and
no better ratio.

Order: 0 → 1, 2 → (after job 1 passes the 4.5219 check) 3L, 4L, 3C, 4C, 5, all
independent of each other. Do not cancel a running job to resubmit it: the
driver writes its JSON only at the end of each case, so a cancelled job loses
everything. Each job above fits in the 24 h limit with a large margin.

Job 5 replaces the existing Mn₂In₂Se₅ VCA curve, which used x = 0.13 from the
fit, by the literature x = 0.19. It writes the per-mode hdf5 (`WRITE_KAPPA=1`)
for the Γ–Z decomposition with `test/MnIn2Se4/kappa_zz_decompose.py`.

**Done (2026-11-21).** At first only job 5's JSON was in the repository. The κ_zz
rest term was obtained without the hdf5: the first Γ–Z grid point was recomputed
alone with this driver (`test/Mn2In2Se5/vca_m20_x019/first_gz_point.py`, 10 s) and
subtracted from the total. The hdf5 (`kappa_vca_rta_m20.hdf5` in the job-5 run
directory on HanHai) is needed for the Mn₂In₂Se₅ scattering-rate figure; the steps are
in `protocol/local_AI_next_steps_2026-11-22.md`.

If a job is killed for memory, split its temperatures (`TEMPS="30 60 100"` etc.);
results of different temperature sets are combined afterwards.

## Checks before trusting the results

| check | expected | source |
|---|---|---|
| job 0 RTA, MnIn₂Se₄ 6³ 300 K, ordered | in-plane 2.6628, κ_zz 1.2775 | `test_m6/result_MnIn2Se4_ordered_m6.json` |
| job 0 RTA, VCA | in-plane 0.8895, κ_zz 1.1571 | `test_m6/result_MnIn2Se4_vca_m6.json` |
| job 0 LBTE/RTA in-plane, ordered / VCA | 1.309 / 1.102 (identical population in 3.24.0 and 4.4.0) | same |
| job 0 coherence, 4.4.0 IBDB19 vs 3.24.0 | within ≈ 10 % (11³ reference: 0.114 vs 0.106) | REPORT §7 |
| job 1 RTA 300 K, MnIn₂Se₄ 14³ | 3.6474 / 1.0934 | REPORT §6.3 |
| job 1 LBTE 300 K | in-plane 4.5219 (± 0.5 %); κ_zz = RTA to < 0.1 % | REPORT §9.1, job 412627 |
| job 1 coherence 300 K | ≈ 0.09 / 0.066 | REPORT §7 |
| job 3C RTA 300 K, Mn₂In₂Se₅ 16³ | in-plane 2.9599, κ_zz total 1.5432 | `test/Mn2In2Se5/iso_rerun/` |
| job 3C coherence 300 K | ≈ 0.147 / 0.114 (that was SMM19; IBDB19 may differ by a few %) | job 419208 |
| job 3L LBTE/RTA in-plane 300 K, 12³ | ≈ 1.06 (10³ reference: 2.9879 / 2.8220 = 1.059, job 415925) | `analysis/shengbte_crosscheck/README.md` |

If job 1 does not reproduce 4.5219, stop and report; nothing else is meaningful
before that.

## What to send back

Commit the `run_*/result_*.json` files and `run.log` (and, for job 5, the
`kappa_vca_rta_m20.hdf5`, ≈ 40 MB) to the repository, or copy them to the E
drive, and say which jobs finished. Do not edit the report.

## What happens with the results (repository side)

1. For each T and case: in-plane = converged RTA × (LBTE/RTA) + coherence;
   κ_zz = converged RTA term × (LBTE/RTA)_zz + coherence_zz.
2. Replace the RTA curves in report §4–§5 (ordered and VCA) with these; drop the
   stars; update §1 (VCA rows become LBTE + coherence) and §2.4.
3. Mn₂In₂Se₅ VCA at x = 0.19 from job 5 replaces the x = 0.13 curve.
4. Optional, later: the L3 model is built on RTA bases; rebuilding it on LBTE would
   change the fitted L by roughly the LBTE correction. Not part of this plan.

---

# 2026-12-25 — VCA recomputation with the rotfix FC3

The driver now selects the FC3 set with `--fc3 old|new` (default **new** = the rotational-constraint
rotfix FC3, `test/fc3_rotfix/mninse_fc3_rotfix/`; `old` = the superseded no-constraint FC3). The MD5
of the FC3, FC2 and structure files used is written into every result JSON (`fc3`, `fc3_md5`,
`fc2`, `fc2_md5`, `structure`, `structure_md5`, `fc3_choice`). `submit.sh` passes `FC3`
(default `new`) and writes into the new directory `test/fc3_rotfix/results/vca/`
(`run_<MAT>_<CASE>_<FC3>[_m..][_x..][_steps][_T..]`); the old `run_*_vca*` directories are not
touched. The `coherence` step runs **both SMM19 and IBDB19** on phono3py 4.x (keys `coherence` =
SMM19 primary, `coherence_IBDB19`; 3.x gives SMM19 only).

## Steps and gate

1. **Old-FC3 reproduction** (300 K, 20³ RTA, in-plane VCA; gate: within 1 %):
   | material | x | computed | reference | dev |
   |---|---:|---:|---:|---:|
   | MnIn2Se4 | 0.44 | **1.48754** | 1.4879 | −0.02 % |
   | Mn2In2Se5 | 0.19 | **1.46109** | 1.4611 | −0.00 % |
   (HanHai jobs 676514 / 676516; `run_<MAT>_vca_old_m20_rta_T300`). PASS → continued.
2. **New FC3**, T = 30, 60, 100, 150, 200, 300, 400, 500, 700 K (same 9 points as before):
   - **20³ RTA**, ordered and VCA, `--write-kappa` (per-mode hdf5 → `kappa_zz_decompose.py`
     rest term): `CASE=ordered|vca,MESH=20,STEPS=rta,WRITE_KAPPA=1`;
   - **VCA LBTE/RTA**: MnIn2Se4 14³, Mn2In2Se5 12³, `STEPS="rta lbte"`, split into two batches
     **300–700 K** and **30–200 K** (9 T together: 8.2 h for 124, 4.8 h for 215 → over the 8 h wall
     limit). 300–700 K submitted first;
   - **VCA coherence**: MnIn2Se4 14³, Mn2In2Se5 16³, SMM19 and IBDB19 both, SMM19 primary
     (`STEPS="rta coherence"`);
   - **sensitivity check** (300 K, 20³ RTA, new FC3): MnIn2Se4 with `X=0.19`, Mn2In2Se5 with `X=0.44`;
   - reference check: new-FC3 300 K 20³ RTA in-plane VCA should be ≈ 1.72 (124) / ≈ 1.58 (215);
     > 10 % off → stop and report.
3. Ordered reference rows (new FC3, 20³ RTA ordered) come from the same 20³ runs.
4. Where the jobs ran (HanHai `CPU-256C256GB` was congested; the long jobs ran on the CPU-only
   `GPU-8A100` partition, and on the A800 `a800` node with `--mem=0`; both have phono3py 4.4.0):
   - `submit.sh` — HanHai 256 or `test` partition (20 min limit);
   - `test/fc3_rotfix/jobs/submit_vca_gpu.sh` — HanHai `GPU-8A100`, CPU-only, 40 threads;
   - `test/fc3_rotfix/jobs/submit_vca_a800.sh` — A800 `a800`, CPU-only, 40 threads, `--mem=0`;
   - ordered mesh correction (30³ / 32³ RTA): `test/fc3_rotfix/jobs/ordered_mesh.sh`.
5. Analysis: `test/fc3_rotfix/scripts/analyse_vca.py` → `test/fc3_rotfix/results/vca/vca_summary.json`
   and `vca_tables.md`; `analyse_meshfix.py` → `test/fc3_rotfix/results/ordered_mesh/`.
   hdf5 files > 50 MB are not committed; their MD5 and size are recorded.
   Report text and SI are not changed in this round.
