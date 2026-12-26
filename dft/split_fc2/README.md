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

## 1b. Resource note (2026-12-23; user review — memory, partition, time limit)

- **Memory**: the OUTCAR "Maximum memory used (kb): 3905940" is the **per-MPI-rank** peak, not the job total.
  Measured on cu71 for job 6278641 (144 atoms, 48 ranks): 48 vasp_std ranks × ~3.72 GB ≈ **178.7 GB** total
  (sum of RSS over the node = 178.68 GB). Node cu71: 251 GB RAM, 0 swap; while our job ran there another job
  shared the node (used 227 GB, free 20 GB) and at 16:12 the job was **killed by the OOM killer** (rank 44,
  signal 9; sacct FAILED 1:0, elapsed 21:28). So the 256 GB mem-64G nodes cannot hold the 144-atom job
  together with other work: **per user rule, back to `cpu192` queue** (no change to cores/KPAR/NCORE).
  Ref jobs resubmitted on cpu192 (6278765 l0.0, 6278766 l0.5); the failed l0.0/ref outputs were removed
  (INCAR/KPOINTS/POSCAR/POTCAR kept) so it reruns cleanly.
- **Time limit**: `run_set.sh` requests 2 days but the job reports TimeLimit=1-00:00:00 (24 h, clamped by the
  partition/QOS); ref ~5 h fits, disp 9 × ~3.8 h ≈ 34 h needs one time-limit resubmission.
- **Pipeline hardening**: ssh/squeue return code checked (failed/timed-out query skipped); a job counts as
  gone only after two consecutive successful queries show it absent; a stopped disp job is resubmitted only
  when a time-limit stop is confirmed (DUE TO TIME LIMIT / state TIMEOUT), otherwise STOP and report; before
  resubmitting, a fresh successful query confirms the set has no queued/running job; l0.0 and l0.5 jobs are
  kept on different nodes; restart-safe (jobs already queued/running are adopted, never resubmitted).
- **Pipeline v3 (2026-12-23, user review)**:
  - `--partition` default is now **cpu192** (the value actually used is logged at start; the previous run had
    been started with `--partition cpu192` explicitly, now it cannot fall back to mem-64G);
  - `squeue` failure is no longer swallowed: `J=$(squeue …) || exit 8`, names/ids parsed from `$J`; a failed
    or timed-out query (ssh rc ≠ 0) skips the round without any judgement;
  - before judging a job gone: `sacct` state — RUNNING/PENDING/… → skip round; state unknown → skip round;
  - a job counts as gone only after two consecutive successful queries see it absent;
  - resubmit only on a confirmed time-limit stop (DUE TO TIME LIMIT / state TIMEOUT); other stops → STOP;
  - same node for l0.0/l0.5: **warning only** on cpu192, no exit and no waiting for node numbers before
    submitting the second job (other-node exclusion removed);
  - after a job starts and its SCF has ≥ 2 iterations: one node-memory check inside the job
    (`srun --jobid --overlap -n 1 bash -c 'free -m'`), logging total/used/available; available < 20 GB is
    logged as WARNING and recorded in `pipeline_state.json:mem_warn` for the report;
  - restart-safe adoption of queued/running jobs.
- **Time limit**: cpu192 jobs also report **TimeLimit=1-00:00:00 (24 h)** (checked on 6278765/6278766), so the
  24 h cap is cluster-wide (QOS), not mem-64G-specific; ref ~5 h fits, disp 9 × ~3.8 h ≈ 34 h needs one
  time-limit resubmission.
- **Kappa scattering-rate weight**: `mk0` already contains the q-point weights (κ = Σ mk0 / N); the earlier
  `wgt = wq * kx * sel` double-counted them. Fixed to `wgt = kx * sel`: 300 K, 1–2 THz, κ_xx-weighted
  mean 4πΓ: FM_ctl **0.1090 THz (ps⁻¹)**, prod **0.1113 THz** (was 0.1145 / —). The rate table lists prod and
  keeps direct (vs FM_ctl) and difference (vs prod) methods separate.

## 1c. Scope change (2026-12-23, user): **only l0.5**; l0.0 cancelled

- **l0.0 is cancelled** (ref job 6278765 cancelled; its generated inputs are kept on disk under
  `~/work/split_fc2_run/l0.0/`, not deleted). Reason: the decision criterion only needs R(0.5); cancelling l0.0
  saves ~1900 core-h. The l0.0 entry in `SETS` is unused; all scripts now default to `--sets l0.5`.
- **Node selection for the ref** (user instruction: dual-node trial on cpu192-mem-64G, nodes with idle ≥ 24 cores
  and free memory ≥ 130 GB, excluding cu96/cu97): `sinfo -N -p cpu192-mem-64G -o "%N %C %e"` at 2026-12-23 16:31
  showed **no qualifying node** (40 nodes; closest: cu65 48 idle / 108 GB, cu71 8 idle / 146 GB, cu69 0 idle /
  144 GB, cu70 0 idle / 131 GB; cu65 has the cores but < 130 GB, the big-memory nodes have no free cores).
  Therefore the fallback was used: keep job 6278766, `scontrol update JobId=6278766 TimeLimit=08:00:00`
  (now TimeLimit 08:00:00, **StartTime 2026-12-24 16:08:44**, SchedNodeList cu46, Reason Priority), i.e. cpu192
  single-node 48 cores, 8 h request. (Before the change it was 24 h, StartTime 2027-01-05 04:53.)
- **Scripts**: `--sets l0.5` added to `run_split_fc2_pipeline.py`, `check_refs.py`, `analyse_split_fc2.py`;
  pipeline v4: ref time 08:00:00, disp time 24:00:00; disp and resubmissions use the partition/node settings
  that the ref actually ran on (cpu192, single-node 48 cores unless `--nodes 2 --ntasks-per-node 24` is passed);
  the node-memory check covers every node of a job and reports the minimum; κ runs 4 sets:
  prod, FM_ctl, fit_l0.5, diff_l0.5; report R(0.5) (direct and difference methods, within 5 %).

## 1d. v5 changes (2026-12-23, user review): kappa fix, ref no-resubmit, disp split option

- **`kappa_split_fc2.py` crash fixed**: the ratio table header still named R_direct(0.0)/R_diff(0.0) and the row
  printer read `r['l0.0']` → KeyError with l0.5 only. Header line removed; the row is now built from the
  `LS` entries present (only l0.5), `r.items() if isinstance(v, dict)`, plus FM_ctl/prod. Fake end-to-end test
  (temp dir, fit_l0.5 := FM_ctl bases, diff_l0.5 := prod bases; deleted afterwards): R_direct = R_diff = 1.000
  and gap 0.000 at all six T, criterion and scattering-rate table print normally.
- **ref is never auto-resubmitted**: if the ref job leaves the queue without finishing, the pipeline logs the
  iteration count and the last energies and STOPS (report); a time-limit stop is reported the same way.
- **disp split option**: after the ref passes, the pipeline runs two `sbatch --test-only` projections
  (`--time=06:00:00` and `--time=24:00:00`, `run_set.sh l0.5 disp`). If the 6 h job starts **≥ 12 h earlier**
  than the 24 h job, disp is split into **9 frame jobs** (`run_set.sh l0.5 disp disp-01` … `disp-09`, 6 h each,
  names `spfc2d_l0.5_f01..f09`); otherwise one 24 h job (`spfc2d_l0.5`) as before. Split frames are tracked
  per frame (no two jobs for one frame), are **not resubmitted**, and a frame that hits its 6 h limit without
  finishing stops the pipeline and is reported (with iterations/energies). The single 24 h job is resubmitted
  only on a confirmed time limit. Every disp job gets the node-memory check (all its nodes, minimum; < 20 GB
  → WARNING recorded). `run_set.sh` (this directory only; `spin_disorder_fc2` untouched) changed one line:
  `for d in "$D"/disp-*; do` → `for d in "$D"/${3:-disp-*}; do`.
- **test-only at 2026-12-23 16:39 (jzzn)**: both 6 h and 24 h → `2028-05-29T08:57:26` (identical → currently no
  advantage; the decision is re-made after the ref finishes, as instructed).
- **disk**: `l0.5/ref/WAVECAR` = 7,695,114,048 B ≈ 7.70 GB → 9 copies ≈ 69 GB; `/public` has 481 TB available
  (41 % used), `~/work` uses 144 GB → fits.
- ref job 6278766 unchanged: TimeLimit 08:00:00; StartTime projection moves with the queue
  (2026-12-24 16:08 → 2026-12-25 03:52 → 2026-12-25 09:56 at 16:41); SchedNodeList cu46; Reason Priority.
- `watch_ref_trial.py` (first-report watcher) also records both `--test-only` projections.

## 1e. Direct split (2026-12-23, user): disp is ALWAYS split into 9 frame jobs

- The "6 h starts ≥ 12 h earlier" test-only rule never fires: for both 6 h and 24 h jobs the scheduler returns
  the same placeholder date (2028-05-29). Per user decision the disp part is **always split** into 9 frame jobs;
  no code change — the pipeline is started with `--split-gap-hours=-999999` (with the `=`, so the negative float
  parses): split = (t6 and t24 and (t24 - t6) >= -999999 h) → true whenever the two `--test-only` calls return
  dates. If it ever logs `disp mode for l0.5: single`, stop and report.
- Restart: `bash-7322` stopped; `pipeline_state.json` had `disp_mode: {}` before start; new pipeline
  `bash-7340` (pid 718285) runs `python3 dft/split_fc2/run_split_fc2_pipeline.py --partition cpu192 --split-gap-hours=-999999`
  (only one pipeline process); `watch_disp_decision.py` (`bash-7341`) captures the decision line, the
  submitted `f01..f09` job list and the `squeue` state after the ref passes.
- **QOS `regular` limits** (`sacctmgr show qos regular format=...`): MaxTRESPerUser **empty (no per-user core
  limit)**; MaxJobsPerUser **50**; MaxSubmitJobsPerUser **500**; GrpTRES/GrpJobs/GrpSubmit empty; MaxWall
  **1 day** (confirms the 24 h cap; cpu192 partition MaxTime is UNLIMITED but QOS caps it). Account at 16:49:
  running 2 jobs / 64 cores, pending 12 jobs / 1252 cores (other worklines). Adding 9 × 48 = 432 cores:
  running 11 ≤ 50, submitted 21 ≤ 500, no per-user core cap → no quota displacement of other account tasks.
- **If a frame fails** (6 h limit or killed): the pipeline STOPS and reports the frame, the cause (time limit
  vs other, with iterations/energies/tail) and the state of the other frames; the other submitted frames are
  NOT cancelled (the pipeline never scancels) and keep running.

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

`run_kappa_split_fc2.py` runs 8 × `analysis/extrinsic/kappa_extrinsic.py bases --poscar … --dim 4 4 1 --mesh 16 16 4`
on A800 (phono3py 4.4.0, `~/miniconda3/envs/mace`, env of the previous κ runs), all in parallel
(`OMP_NUM_THREADS=4` each):
- FC2 sets: `prod`, `FM_ctl`, `fit_l0.5`, `diff_l0.5`; `--poscar` = `POSCAR_relaxed` for prod/FM_ctl and step-1
  `215_l0.5_FM/ref/POSCAR` (9-atom primitive, `--dim 4 4 1`) for fit_l0.5/diff_l0.5;
- **both FC3**: `old` = `Mn2In2Se5/fc/fc3.hdf5` (未加转动约束) and `new` = `test/fc3_rotfix/mninse_fc3_rotfix/fc3_Mn2In2Se5_rotfix.hdf5`
  (rotfix; see `PRODUCTION_INPUTS.md`); output dirs `run/<set>_<old|new>`; `--temps 100 200 300 400 500 600`.

`kappa_split_fc2.py` makes the tables:
- R_direct(0.5) = κ_xx(fit_l0.5) / κ_xx(FM_ctl);
- R_diff(0.5) = κ_xx(diff_l0.5) / κ_xx(prod);
- 300 K κ_xx-weighted mean 4πΓ over 1–2 THz modes (all sets, both FC3).

Gates (user 2026-12-24): FM_ctl κ_xx(300 K) = **2.979 (old FC3)** and **3.255 (new FC3)**, each ±1 %; for each
FC3 |R_direct − R_diff| / R_direct ≤ 5 % at 300 K. Decision (pre-set, 300 K, **new FC3**, R_direct(0.5)):
≥ 1.15 成立 (splitting significantly lowers κ_in); 1.05–1.15 停下报告; < 1.05 不支持; old and new FC3 in
different regions → 停下报告. FC3 extrapolation predicted R(0.5) ≈ 1.40, R(0) ≈ 1.46 (reference only).
κ_zz is listed as numbers only (FM_ctl κ_zz is ~22 % above production; this method cannot resolve it).

## 5. Files

`prepare_split_fc2.py`, `check_refs.py`, `analyse_split_fc2.py`, `kappa_split_fc2.py`, `run_kappa_split_fc2.py`,
`run_split_fc2_pipeline.py`, `run_set.sh` (original), `results/` (ref_checks.json, results_split_fc2.json,
analyse_split_fc2.log, kappa_split_fc2.json, **fc2_l0.5.hdf5**, **fc2_diff_l0.5.hdf5**, **POSCAR_l0.5**,
MD5SUMS.txt), `README.md`.
Committed results (2026-12-24): the two λ=0.5 FC2 files — `fc2_l0.5.hdf5` MD5 `ff099ab6f137389ad76cc03ea6d13610`,
`fc2_diff_l0.5.hdf5` MD5 `b2ea8b5bbc8bba2e5b9aad141be2d339` — and the JSON/log outputs; full list in
`results/MD5SUMS.txt`. `POSCAR_l0.5` is the 9-atom primitive cell of the λ=0.5 structure (step-1
`215_l0.5_FM/ref/POSCAR`, the structure used for the `fit_l0.5`/`diff_l0.5` bases, `--dim 4 4 1`), MD5
`e8ee27d251a3b357521245ba2507c2af`. Not committed: OUTCAR, WAVECAR, POTCAR, bases.npz (regenerate with
the command above).

## 6. Results

**DFT / fit** (λ=0.5, 2026-12-24): ref 6278766 gate PASS (E −728.168676 vs gate −728.148; M_tot 159.7503;
Fz(layer0) −0.4140 vs −0.414; min|m(Mn)| 4.573); 9 frames 6279658–6279666 COMPLETED; fit residual 1.84 %,
even/odd 2.20 %; Eg step1 1.6529 → fit 1.6524 THz (−0.03 %, S = 1.000); Eu 2.7408 → 2.7407 (−0.00 %);
lowest optical Γ 0.6700 THz; problems = []. Fitted and difference FC2 committed (MD5 above).

**κ check** (intrinsic RTA, mesh 16×16×4, A800, T = 100–600 K; four sets × both FC3). 300 K, W/mK:

| set | old FC3 κ_xx | new FC3 κ_xx | old FC3 κ_zz | new FC3 κ_zz |
|---|---:|---:|---:|---:|
| prod | 3.011 | 3.282 | 0.841 | 1.064 |
| FM_ctl | 2.979 | 3.255 | 1.024 | 1.311 |
| fit_l0.5 | 4.263 | 4.695 | 1.249 | 1.586 |
| diff_l0.5 | 4.231 | 4.648 | 1.016 | 1.290 |

κ_xx at 100/200/300/400/500/600 K (W/mK): old — prod 10.175 4.605 3.011 2.242 1.788 1.488; FM_ctl 10.068 4.556
2.979 2.219 1.769 1.472; fit_l0.5 14.758 6.549 4.263 3.171 2.527 2.101; diff_l0.5 14.618 6.497 4.231 3.147 2.508
2.086. new — prod 11.277 5.034 3.282 2.442 1.947 1.619; FM_ctl 11.187 4.993 3.255 2.422 1.931 1.606; fit_l0.5
16.590 7.236 4.695 3.487 2.777 2.309; diff_l0.5 16.387 7.162 4.648 3.453 2.750 2.287.

| check | value | gate | result |
|---|---:|---|---|
| FM_ctl κ_xx(300 K), old FC3 | 2.9789 | 2.979 ± 1 % | −0.00 % PASS |
| FM_ctl κ_xx(300 K), new FC3 | 3.2554 | 3.255 ± 1 % | +0.01 % PASS |
| |R_direct − R_diff| / R_direct, old FC3, 300 K | 1.80 % | ≤ 5 % | PASS |
| |R_direct − R_diff| / R_direct, new FC3, 300 K | 1.80 % | ≤ 5 % | PASS |

**R(0.5) at 300 K**: R_direct = **1.431 (old FC3) / 1.442 (new FC3)**; R_diff = 1.405 / 1.416. Per T:
R_direct 1.466 → 1.427 (old) and 1.483 → 1.438 (new) from 100 → 600 K; the R_direct−R_diff gap is
1.77–2.02 % at all six T.

**Decision**: on the new FC3, R_direct(0.5) = **1.442 ≥ 1.15 → 成立**（劈裂显著压低 κ_in）; the old FC3
R_direct(0.5) = 1.431 is in the same region (≥ 1.15), so no old/new region conflict. Reference: FC3
extrapolation predicted R(0.5) ≈ 1.40.

**Scattering rate** (300 K, 1–2 THz, κ_xx-weighted mean 4πΓ, THz = ps⁻¹): old FC3 — prod 0.1113, FM_ctl
0.1090, fit_l0.5 0.0754, diff_l0.5 0.0780; new FC3 — prod 0.1038, FM_ctl 0.1018, fit_l0.5 0.0696, diff_l0.5
0.0720. The l0.5 FC2 lowers the 1–2 THz scattering rate by ~30 % (fit_l0.5 vs FM_ctl). Of the κ_xx
increase, 1–2 THz contributes about 55 %, 0–1 THz about 26 % and 2–3 THz about 13 % (the remaining
~6 % is above 3 THz).

**κ_zz** (numbers only, no conclusion): 300 K, W/mK — old FC3 prod 0.841, FM_ctl 1.024, fit_l0.5 1.249,
diff_l0.5 1.016; new FC3 prod 1.064, FM_ctl 1.311, fit_l0.5 1.586, diff_l0.5 1.290 (full T table in
`results/kappa_split_fc2.json`). FM_ctl κ_zz is ~22 % above prod, so this method cannot resolve κ_zz.

## 7. l0.0 recomputation (2026-12-26; user request)

l0.0 (bond-length splitting = 0, 9-atom primitive cell, no relaxation) recomputed in a **new work dir**
`~/work/split_fc2_l00_run` (the old `split_fc2_run` and its l0.5 results are untouched); inputs copied from
`~/archive/jzzn_20261224/split_fc2_run/l0.0` after verifying all 41 MD5s against
`archive/md5/jzzn_20261224_split_fc2_run.md5` and no old OUTCAR; cell/INCAR/KPOINTS/POTCAR identical to l0.5
and FM_ctl. Bond check before running: 32 Mn × 6 Mn–Se = 192 bonds, all 2.73686 Å (2.7369 ± 0.0005; 7th Se at
4.32 Å), six-fold coordination.

**Jobs** (jzzn; job names exactly `spfc2_l0.0` / `spfc2d_l0.0_f01..f09`): ref **6336773** ran on cpu192
(cu16, 48 cores) 2026-12-25 23:06:36 → 12-26 04:49:38 CST (5.72 h; 26 electronic steps). The first attempt
was queued behind 19 pending jobs (StartTime 12-27); a trial on the `cpu192-mem-64G` partition failed in 12 s
(`vasp_std` there lacks `libquadmath.so.0`; and all those nodes had < 135 GB free memory while the 144-atom
job needs ~179 GB), so the ref was re-submitted on cpu192 (per the user decision to wait) and started
earlier than estimated. 9 frames: **6347828** f01 (cu19), **6347829** f02 (cu44), **6347831** f03 (cu56),
**6347835** f04 (cu16), **6347836** f05 (cu06), **6347839** f06 (cu44), **6347840** f07 (cu27),
**6347843** f08 (cu06), **6347845** f09 (cu48); all COMPLETED (f01–f03 started 04:52, f04–f08 05:00–05:03,
f09 05:41; 16–18 electronic steps each, ~4.0–5.0 h; all inside the 6 h frame limit; pipeline frame-time
`06:00:00`, split forced with `--split-gap-hours=-999999`).

**Ref gate** (check_refs.py, PASS): E = −726.992584 eV (gate −726.972 ± 0.03; −0.0206), n_el = 26, M_tot =
159.7691 μB (≈ 159.8), min|m(Mn)| = 4.572 μB (> 4), Fz(layer0) = −0.835845 eV/Å (gate −0.836, −0.02 %),
Fz(layer1) = +0.835845 (exactly opposite), spread 0.0.

**Fit and checks** (analyse_split_fc2.py, problems = []): fit residual **1.84 %**, even/odd force ratio
**2.21 %** (l0.5: 1.84 % / 2.20 %); Eg step 1 1.7434 → fit **1.7419 THz** (−0.09 %, S = 0.989);
Eu 2.8993 → **2.9034 THz** (+0.14 %, S = 1.000), both ≤ 2 %; lowest optical Γ 0.6454 THz (modes below 1 THz
reported only: 0.6687/0.6688 → 0.6454, 0.7312/0.7339 → 0.7759). FC2 files: `fc2_l0.0.hdf5` MD5
`d073d8178c61551aa9464a80cc5e557c`, `fc2_diff_l0.0.hdf5` (production + fit_l0.0 − FM_ctl) MD5
`5ecc2e361af73d99b0847067ff67fe5b`; `POSCAR_l0.0` = step-1 `215_l0.0_FM/ref/POSCAR` (9-atom primitive),
MD5 `fd902e5a2607a58b2c4deee14016448e`.

**16×16×16 minimum frequency** (`check_minfreq.py`, l0.0 structure, 1088 q-points, 27 bands):
fc2_l0.0 min **0.0935 THz** at q = [−0.0312, 0.0312, 0.0938] (band 0); fc2_diff_l0.0 min **0.0919 THz**
(same q, band 0); 0 modes below −0.001 THz in both → no imaginary mode, κ check proceeded. (l0.5 for
comparison: 0.1107 / 0.1104 THz.)

**κ check** (`run_kappa_split_fc2_l00.py` + `kappa_split_fc2_l00.py`; A800, new dir
`work/split_fc2_l00_kappa`; only the rotfix FC3 `fc3_Mn2In2Se5_rotfix.hdf5`, MD5
`449055fd3ea8f99ddc5b0bc7f4be444a` verified before running; `--dim 4 4 1 --mesh 16 16 4 --temps 100 200 300
400 500 600`; 3 sets × 4 threads, ~8 min). l0.0 structure = `~/archive/jzzn_20261223/split_gamma_run/
215_l0.0_FM/ref/POSCAR`; FM_ctl = POSCAR_relaxed + `fc2_FM_ctl.hdf5`.

Intrinsic RTA κ (W/mK), κ_xx / κ_zz at 100/200/300/400/500/600 K:

| set | κ_xx | κ_zz |
|---|---|---|
| FM_ctl | 11.187 4.993 **3.255** 2.422 1.931 1.606 | 4.560 2.016 **1.311** 0.975 0.777 0.646 |
| fit_l0.0 | 17.269 7.512 **4.871** 3.618 2.881 2.395 | 5.761 2.501 **1.621** 1.203 0.958 0.796 |
| diff_l0.0 | 17.155 7.482 **4.854** 3.605 2.871 2.387 | 4.557 1.996 **1.295** 0.962 0.766 0.637 |

| check | value | gate | result |
|---|---:|---|---|
| FM_ctl κ_xx (300 K), new FC3 | 3.2554 | 3.255 ± 1 % | +0.01 % PASS |
| R_direct(0) = fit_l0.0 / FM_ctl | **1.4963** | | |
| R_diff(0) = diff_l0.0 / 3.2821 | **1.4788** | | |
| |R_direct − R_diff| / R_direct | 1.17 % | ≤ 5 % | PASS |

R_direct(T) = fit_l0.0/FM_ctl = 1.544 / 1.505 / **1.496** / 1.493 / 1.492 / 1.491 at 100–600 K. The 3.2821
denominator is the new-FC3 production κ_xx at 300 K from the l0.5 run (prod_new basis). For comparison with
l0.5 on the same new FC3: R_direct(0.5) = 1.442 → restoring the splitting from λ=0 to λ=0.5 lowers κ_xx by
~3.6 % (1.496 → 1.442), consistent with the direction of the l0.5 result; the l0.5 FC3 extrapolation
R(0) ≈ 1.46 / R(0.5) ≈ 1.40 is a reference only.

**Scattering rate** (300 K, 1–2 THz, κ_xx-weighted mean 4πΓ, THz = ps⁻¹; same algorithm as
`kappa_split_fc2.py`): FM_ctl **0.1018**, fit_l0.0 **0.0695**, diff_l0.0 **0.0700** (l0.5 references:
FM_ctl 0.1018, fit_l0.5 0.0696); weighted ⟨ν⟩ = 1.463 / 1.493 / 1.496 THz (modes 596 / 520 / 516). The l0.0
FC2 lowers the 1–2 THz scattering rate by ~32 % (fit_l0.0 vs FM_ctl), essentially the same as l0.5.

**κ_zz** (numbers only, no conclusion): see table; FM_ctl κ_zz is ~23 % above production, so this method
cannot resolve κ_zz.

**Files** (committed 2026-12-26, new names, l0.5 files untouched): `POSCAR_l0.0`,
`fc2_l0.0.hdf5`, `fc2_diff_l0.0.hdf5`, `results_split_fc2_l0.0.json`, `ref_checks_l0.0.json`,
`analyse_split_fc2_l0.0.log`, `kappa_split_fc2_l0.0.json`; MD5 in `results/MD5SUMS.txt`. Scripts added:
`run_kappa_split_fc2_l00.py`, `kappa_split_fc2_l00.py`, `check_minfreq.py`. Not committed: OUTCAR,
WAVECAR, POTCAR, bases.npz.
