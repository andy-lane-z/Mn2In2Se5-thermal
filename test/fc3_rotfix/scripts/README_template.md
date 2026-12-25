# FC3 rotational-constraint fix (rotfix): gate and old/new production comparison

Task (2026-12-23): the third-order force constants were refitted with the
rotational-invariance constraint (package `mninse_fc3_rotfix.zip`, sha256
`a75dfb79bc9e455cf29e9bb09ab86c7729a7c96d09211003e5543e4bae602a60`, unzipped in
this directory). Second-order force constants, structures and every other setting
stay on the production values; **only FC3 changes**. This directory holds the
verification gate, the recomputed production quantities for the old and the new
FC3, the comparison table and the kappa files. `PRODUCTION_INPUTS.md`, the report
and the SI are NOT modified here: production is replaced only after the user has
checked these numbers.

## 1. Inputs and MD5 verification

| item | file | MD5 |
|---|---|---|
| FC3 MnIn2Se4 **new** (**production**, rotfix, adopted 2026-12-24) | `mninse_fc3_rotfix/fc3_MnIn2Se4_rotfix.hdf5` | `6c2fefeb427d1ab8a8b6fbdf26aafd8f` **matches the package** |
| FC3 Mn2In2Se5 **new** (**production**, rotfix, adopted 2026-12-24) | `mninse_fc3_rotfix/fc3_Mn2In2Se5_rotfix.hdf5` | `449055fd3ea8f99ddc5b0bc7f4be444a` **matches the package** |
| FC3 MnIn2Se4 old (superseded, no rotational constraint) | `test/MnIn2Se4/fit_cut3_6p45/fc3.hdf5` | `d7365ad9b9c99aa537f86adf5264ad83` |
| FC3 Mn2In2Se5 old (superseded, no rotational constraint) | `Mn2In2Se5/fc/fc3.hdf5` | `ac7bf6b2477626a0c95ac3c79aa38d74` |
| FC2 MnIn2Se4 (unchanged) | `test/MnIn2Se4/fc2_442_phonon/fc2.hdf5` | `9a2b3d55deb306b1313900204cdb613f` |
| FC2 Mn2In2Se5 (unchanged) | `Mn2In2Se5/fc/fc2.hdf5` | `b611f13939c205627a1ba7ed45559150` |
| structure MnIn2Se4 (unchanged) | `test/MnIn2Se4/fit/POSCAR` | `52c7cc7d359db1855212c23701f6fee9` |
| cell Mn2In2Se5 (unchanged) | `Mn2In2Se5/fc/phono3py_disp.yaml` | `d6bb2e18ba7abcdb22b2449680f50d8f` |

`python check_production_inputs.py` passes (all 6 production inputs match).
The new FC3 arrays have the same shape and dtype as the old ones
(`(112,112,112,3,3,3)` / `(144,144,144,3,3,3)`, float64) and are read by phono3py
4.4.0 (HanHai) and 3.24.0 (jzzn) with the production FC2 and supercells.
The FC2 MD5s are the production ones listed in `PRODUCTION_INPUTS.md`; the new FC3 is the
production FC3 and the old FC3 (kept for the old/new comparison) is superseded
(未加转动约束，已被替换).

## 2. Gate (RTA, 300 K, natural isotopes, in-plane kappa) -- PASS

| material | mesh | expected old | old FC3 | dev | expected new | new FC3 | dev | pass (<= 1 %) |
|---|---|---:|---:|---:|---:|---:|---:|---|
| MnIn2Se4 | 7x7x7 | 2.956 | 2.9490 | -0.24 % | 3.65 | 3.6524 | +0.07 % | PASS |
| Mn2In2Se5 | 8x8x2 | 2.868 | 2.8679 | -0.01 % | 3.093 | 3.0972 | +0.14 % | PASS |

Expected values are the "coarse grid A" values of `mninse_fc3_rotfix/说明.html`.
Both old and new reproduce them within 0.25 %, so the new FC3 is paired with the
same FC2, structure and settings as the package. Gate inputs: `results/gate/`.

## 3. Production settings (only FC3 differs between old and new)

| item | MnIn2Se4 | Mn2In2Se5 |
|---|---|---|
| in-plane production | 14^3 **LBTE + Wigner coherence**, as `test/MnIn2Se4/kappa_run_14_wigner_lbte.py`: FC3 4x4x1 (6.45 A), FC2 4x4x2, primitive_matrix [[1,1,2],[-1,-2,-1],[1,1,1]], isotopes on | 16^3 **LBTE + Wigner coherence**, as `test/Mn2In2Se5/lbte_wigner_m16`: FC3 4x4x1 (6.51 A), FC2 4x4x1, primitive_matrix "P", isotopes on; plus **32^3 RTA** (isotopes on, 300 K) |
| coherence solver | phono3py **3.24.0** SMM19 (the production choice for MnIn2Se4, 0.0908 at 14^3); 4.4.0 IBDB19 recorded too | phono3py **4.4.0** SMM19 (the production choice, 0.1466 at 16^3; our old run 0.1472 = +0.4 %); 4.4.0 IBDB19 recorded too |
| temperatures | 9 production points 30, 60, 100, 150, 200, 300, 400, 500, 700 K (the T list of `run_lbte_wigner.py`); 300 K is the quoted point | same 9 points; 32^3 RTA at 300 K (as the original 32^3 run) |
| kappa_zz | RTA, 300 K, isotopes on, meshes **14^3, 18^3, 24^3, 30^3** | RTA, 300 K, isotopes on, meshes **24^3, 28^3, 32^3** |
| kappa_zz decomposition | `test/MnIn2Se4/kappa_zz_decompose.py`; only the **rest term** (total minus the first Gamma-Z q-point) is compared | same, with `--poscar Mn2In2Se5/POSCAR_relaxed --pmat 1 0 0 0 1 0 0 0 1` |
| spin disorder | -- | `analysis/extrinsic/kappa_extrinsic.py bases`, FC2 = PM / FM_ctl / prod (`dft/spin_disorder_fc2/results/fc2_PM.hdf5`, `fc2_FM_ctl.hdf5`), 16x16x4, 12 production temperatures 30..700 K, intrinsic RTA, as the original `R_xx_vs_T.json` |

Hosts: gate, kappa_zz RTA, Mn2In2Se5 32^3 RTA, spin bases and the Mn2In2Se5
4.4.0 Wigner coherence runs on HanHai (`hanhai25`, phono3py 4.4.0, the version
of the Mn2In2Se5 production coherence); MnIn2Se4 in-plane LBTE + coherence and
the Mn2In2Se5 16^3 LBTE runs on jzzn (`cpu192-mem-64G`, phono3py 3.24.0);
Mn2In2Se5 300 K LBTE (both FC3) on HanHai (4.4.0, 64 threads) and on A800
(`mgt`, 4.4.0, 32 threads) as a parallel second copy for the new FC3. LBTE
population and RTA agree between phono3py 3.24.0 and 4.4.0 (REPORT §7;
cross-checks at the end of the tables): the old-FC3 runs below reproduce the
published numbers, e.g. MnIn2Se4 LBTE 69.0198 / 28.4984 / 14.8771 / 9.3565 /
6.8732 at 30/60/100/150/200 K (identical to the production `run_lbte_wigner.py`
run), LBTE(14^3, 300 K) 4.5219 (identical in 3.24.0 and 4.4.0), Mn2In2Se5 32^3
RTA 3.0486 (published 3.048), 16^3 RTA 2.9594, R_xx(300 K) = 0.8571 (published
0.857).

Note on the l0.5 DFT (jzzn): its reference job 6278766 finished at 00:46 jzzn
(gate PASS: E = -728.16868 vs -728.148, M_tot 159.7503, Fz(layer0) -0.4140 vs
-0.414, min|m(Mn)| 4.573) and the pipeline submitted the 9 displaced frames
(6279658-6279666, 6 h each, split mode). Those frames were briefly queued on
`QOSMaxJobsPerUserLimit` because the rotfix jobs then running on jzzn filled the
regular QOS (50 jobs/user, shared with other sessions). All rotfix jobs on jzzn
were cancelled at 00:54:35; frames f01-f04 started at 00:55:04, f05-f06 at
~04:10 and f07-f09 at ~05:10, and all 9 ran; none of our jobs occupies the
`cpu192` partition except the four short premium-QOS 300 K LBTE runs on
`cpu192-mem-64G` (a separate QOS and partition).

Runtime note: the 16^3 LBTE of Mn2In2Se5 (27 bands) is dominated by a long
single-threaded phase (the LAPACKE eigh/pinv of the full collision matrix, >3 h
for 16^3), exactly the "single-threaded loop" noted in `Mn2In2Se5/lowmesh_m10`
(the production 16^3 LBTE job 414720 never finished: its log stops at "start
LBTE"). The 3.24.0 LBTE runs for Mn2In2Se5 on jzzn premium QOS hit the 6 h limit
at 06:55 (the parallel ph-ph part finished by ~05:30/05:50); the 4.4.0 16^3
LBTE at 32 threads and one 64-thread job (672299, 10:34) hit HanHai's 4.5 h
limit. The long-limit copies are HanHai 672748 (old) / 672749 (new), 64 threads,
8 h limit, started 09:42; they completed in 7:41 / 7:57. The A800 mgt copy of the
new FC3 300 K 16^3 LBTE + coherence also completed and agrees with HanHai to
<2e-6 relative (RTA 3.231652 vs 3.231647, LBTE 3.371694 vs 3.371693, SMM19
coherence 0.157628 vs 0.157628; `results/inplane_a800/215_new_300/`). The 215
kappa(T) bonus: 14 jobs (T = 30, 60, 100, 150, 200, 400, 500 K, old/new,
64 threads, 8 h limit, HanHai 673689-673702) were launched at 14:45 after the
first 4.5 h-limit batch was killed by the limit at 11:23. Completed within the
8 h limit: old FC3 at 30, 60, 100, 150, 200, 300 K (673689/673691/673693/
673695/673697 and 672748); new FC3 at 30, 60, 150, 200, 300 K (673690/673692/
673696/673698 and 672749). TIMEOUT at 8 h: new-100 (673694), old/new 400 K
(673699/673700), old/new 500 K (673701/673702); the 700 K jobs (673703/673704)
were cancelled by the scheduler before they ran. Per the agreed rule none of
these was resubmitted; the missing T use the fallback formula below. The 215 300 K
production correction therefore uses the 10^3 LBTE/RTA ratio, which is what the
published 3.37 used (below). The 3.24.0 and 4.4.0 LBTE agree to <1e-5 (MnIn2Se4
300 K), so the 4.4.0 population numbers are on the same footing.

## 4. Old vs new (300 K unless stated)

<!--SUMMARY-->

<!--MESHFIX-->

<!--VCA-->

## 5. Files, paths and MD5

Repository: `test/fc3_rotfix/`

| path | contents |
|---|---|
| `results/gate/gate_<material>_<old\|new>/result.json` | gate runs (RTA, 300 K, isotopes on) |
| `results/inplane_hanhai/inplane_<material>_<old\|new>_<chunk>/result_{rta,lbte,coherence_IBDB19,SMM19}.json` | phono3py 4.4.0 in-plane runs (chunk a/b/t<T>/s30/p300/t300i/t300j/t300m/t300n...) |
| `results/inplane_hanhai/inplane_Mn2In2Se5_<old\|new>_t<T>/result_{rta,lbte,coherence_*}.json` | Mn2In2Se5 16^3 per-temperature LBTE + coherence runs, T = 30-500 K, 4.4.0, isotopes on (300 K: `_t300m` old / `_t300n` new) |
| `results/inplane_hanhai/coh215_<old\|new>_<T>/result_coherence_{SMM19,IBDB19}.json` | Mn2In2Se5 16^3 4.4.0 Wigner coherence, T = 300 and 700 K (700 K: fallback ingredient) |
| `results/inplane_hanhai/inplane_Mn2In2Se5_<old\|new>_m10_t700/result_{rta,lbte}.json` | Mn2In2Se5 10^3 LBTE/RTA ratio at 700 K, 4.4.0, isotopes off (700 K fallback ingredient) |
| `results/inplane_hanhai/inplane_Mn2In2Se5_<old\|new>_m10/result_{rta,lbte}.json` | Mn2In2Se5 10^3 LBTE/RTA ratio (the published correction mesh), 4.4.0, isotopes off, 300 K |
| `results/inplane_a800/215_new_300/result_{rta,lbte,coherence_*}.json` | Mn2In2Se5 new-FC3 16^3 300 K LBTE on A800 (4.4.0, 32 threads) |
| `results/inplane_jzzn/inplane_<material>_<old\|new>_<chunk>/result_{rta,lbte,coherence_SMM19}.json`, `coh_<material>_<old\|new>/result_coherence_SMM19.json` | phono3py 3.24.0 in-plane runs (SMM19 coherence) |
| `results/kappa_inplane_<material>_<old\|new>.json` | merged in-plane kappa (RTA / LBTE / coherence / LBTE+coherence) at the temperatures computed |
| `results/zz/zz_124_<old\|new>/m{14,18,24,30}/result.json, kappa-m*.hdf5` | MnIn2Se4 kappa_zz mesh runs (RTA 300 K, isotopes on) |
| `results/zz/zz_215_<old\|new>/m{24,28,32}/result.json, kappa-m*.hdf5` | Mn2In2Se5 kappa_zz mesh runs (RTA 300 K, isotopes on) |
| `results/zz/kappa_zz_MnIn2Se4_<old\|new>.json`, `kappa_zz_Mn2In2Se5_<old\|new>.json` | `kappa_zz_decompose.py` output (rest term per mesh + mesh-converged estimate) |
| `results/spin/<old\|new>/{prod,FM_ctl,PM}/bases.npz, bases_meta.json` | spin-disorder kappa bases (16x16x4, 12 T) |
| `results/spin/R_xx_vs_T_<old\|new>.json` | R_xx(T) = kappa_xx(PM)/kappa_xx(FM_ctl) for both FC3 |
| `results/summary.json`, `results/summary_tables.md` | all old/new numbers, built by `scripts/build_summary.py` |
| `results/ordered_mesh/` | ordered mesh correction (new FC3, RTA at 30^3 for MnIn2Se4 / 32^3 for Mn2In2Se5, 7 T): `meshfix_summary.json`, `meshfix_modes_*.csv` (per-branch), `ordered_mesh_table.md`, `MD5SUMS.txt`, `run_<MAT>_new_m<N>/{result.json,kappa-m*.hdf5}` |
| `results/vca/` | VCA (Mn/In antisite) with the rotfix FC3: old-FC3 300 K gate, 20^3 RTA ordered/VCA (per-mode hdf5), VCA LBTE/RTA (14^3/12^3), VCA coherence (14^3/16^3, SMM19 + IBDB19), sensitivity checks; `vca_summary.json`, `vca_tables.md`, `MD5SUMS.txt` |
| `results/MD5SUMS.txt` | MD5 of every file under `results/` except the summary files and MD5SUMS.txt itself |

### Kappa files and their MD5 (key files; full list in `results/MD5SUMS.txt`)

<!--MD5-->

Cluster raw output: HanHai `~/work/fc3_rotfix_20261223/out/`; jzzn
`~/work/fc3_rotfix_jzzn/out/`. Fetch with `scripts/pull_results.sh`.

## 6. Reproduction

- `scripts/run_rta.py` -- RTA kappa for the gate and the kappa_zz meshes.
- `scripts/run_inplane.py` -- RTA / LBTE / Wigner coherence, per-step JSON,
  version-adaptive (phono3py 4.x `transport_type`, 3.x `conductivity_type="wigner"`).
- `scripts/kappa_extrinsic.py` -- copy of `analysis/extrinsic/kappa_extrinsic.py`
  used for the spin bases.
- `scripts/spin_R.py` -- builds R_xx(T) from the bases.
- `scripts/build_summary.py` -- builds the comparison tables and the merged
  `kappa_inplane_*.json`; `scripts/make_readme.py`, `scripts/make_md5.sh`.
- `scripts/analyse_meshfix.py` -- ordered mesh correction: per-T in-plane RTA, kappa_zz
  rest term (total minus the first Gamma-Z q-point), per-branch (phonon band) data from
  the per-mode `kappa-m<N>.hdf5`; writes `results/ordered_mesh/`.
- `scripts/analyse_vca.py` -- VCA table: 20^3 RTA, LBTE/RTA, SMM19/IBDB19 coherence,
  total and kappa_zz rest; writes `results/vca/vca_summary.json` and `vca_tables.md`.
- `jobs/*.sh` -- the Slurm submission scripts actually used (HanHai: `gate.sh`,
  `zz124.sh`, `zz215_one.sh`, `spin.sh`, `inplane.sh`, `inplane_256.sh`,
  `coh215.sh`, `coh215_t.sh`, `lbte10.sh`, `lbte10_t.sh`; jzzn:
  `inplane_jzzn.sh`, `coherence_jzzn.sh`). The A800 run (the other 300 K new-FC3
  copy) was launched directly on `mgt` with `run_inplane.py` (4.4.0, 32 threads).
  The 700 K fallback ingredients used `lbte10_t.sh` (10^3 LBTE/RTA, 64 threads)
  and `coh215_t.sh` (16^3 SMM19/IBDB19 coherence, 32 threads).
- `jobs/ordered_mesh.sh` -- ordered mesh correction: 30^3 (MnIn2Se4) / 32^3 (Mn2In2Se5)
  RTA, new FC3, isotopes on, T = 100-700 K, per-mode kappa written.
- `jobs/submit_vca_gpu.sh` (HanHai `GPU-8A100`, CPU-only) and `jobs/submit_vca_a800.sh`
  (A800 `a800`, CPU-only, `--mem=0`) -- wrappers used for the long VCA jobs when the
  HanHai 256-node partitions were congested; both have phono3py 4.4.0. The main driver
  `test/figures/kappa_vs_T/jobs_lbte_wigner/run_lbte_wigner.py` has `--fc3 old|new`
  (default new, MD5 of FC3/FC2/structure in the JSON) and its `submit.sh` writes under
  `test/fc3_rotfix/results/vca/`.
- `kappa_zz_decompose.py` is used unmodified from `test/MnIn2Se4/`; the
  decomposition JSONs are produced by running it on the hdf5 files, e.g.
  `cd results && python3 ../../MnIn2Se4/kappa_zz_decompose.py zz/zz_124_old/m*/kappa-*.hdf5
  --json zz/kappa_zz_MnIn2Se4_old.json --mfp 1 10` (and
  `--poscar ../../../Mn2In2Se5/POSCAR_relaxed --pmat 1 0 0 0 1 0 0 0 1` for Mn2In2Se5).

## 7. Notes and caveats

- **Old-FC3 reproduction of the published values** is visible in every table
  (old column where a published value exists): gate old 2.9490 / 2.8679; 124
  LBTE 4.5219 (3.24.0 and 4.4.0 identical) and LBTE x 1.0130 + 0.0908 = 4.6713
  vs published 4.67; 215 32^3 RTA 3.0486 vs 3.048; 124 kappa_zz estimate 0.6483
  vs 0.648 +/- 0.003; 215 kappa_zz plateau 0.9765 +/- 0.0075 vs 0.977 +/- 0.008;
  R_xx(300 K) 0.8571 vs 0.857; 32^3 RTA old 3.0486 vs 3.048. This is the check
  that the settings and code path are the production ones.
- MnIn2Se4 coherence uses phono3py 3.24.0 SMM19, the production choice (4.4.0
  SMM19 is invalid for this material, REPORT §7); 4.4.0 IBDB19 is recorded too
  (0.0963 old / 0.0961 new; 0.0908 old / 0.0884 new for 3.24.0 SMM19).
- The 215 in-plane quoted value at 300 K is composed exactly as in the
  published report: **32^3 RTA x LBTE/RTA(10^3) + coherence(16^3)**, the 10^3
  LBTE/RTA ratio being the published correction mesh (`Mn2In2Se5/lowmesh_m10`,
  ratio 1.0588, isotopes off; the 16^3 LBTE never completed in production). Our
  old 10^3 run reproduces the published 2.9879 / 2.8220 / 1.0588 exactly; new is
  3.1647 / 3.0381 / 1.0417. **The 16^3 and 32^3 RTA rows use
  the isotope-on production setting; the 10^3 ratio run is isotope-off as in
  `lowmesh_m10`.**
- Mn2In2Se5 16^3 LBTE + coherence (9-T table): direct 16^3 LBTE + SMM19/IBDB19
  coherence (4.4.0, isotopes on) at old 30, 60, 100, 150, 200, 300 K
  (672748, 673689/673691/673693/673695/673697) and new 30, 60, 150, 200, 300 K
  (672749, 673690/673692/673696/673698). At old 400, 500, 700 K and new 100, 400,
  500, 700 K the direct 16^3 LBTE + coherence run hit the 8 h limit (or was
  cancelled before it ran) and, per the agreed rule, was not resubmitted; those
  T use the fallback **16^3 RTA(T) x [10^3 LBTE/RTA(T, isotopes off)] + 16^3
  SMM19 coherence(T, isotopes on)**, marked `*` in the table. Ingredients
  (4.4.0): 16^3 RTA from the per-T `_t<T>` runs (700 K: 672407/672408, the
  earlier 16^3 LBTE attempt cancelled after its RTA step); 10^3 LBTE/RTA from
  `jobs/lbte10_t.sh` (700 K: 674283/674284; 400 K: 676130/676136; 500 K:
  676260/676261; new-100: 676288); 16^3 SMM19 coherence from `jobs/coh215_t.sh`
  (700 K: 674285/674286; 400 K: 676131/676137; 500 K: 676133/676139; new-100:
  676289). The 16^3 LBTE/RTA ratio at 300 K cross-checks the 10^3 ratio used in
  production: old 1.0596 vs 1.0588 (+0.08 %), new 1.0433 vs 1.0417 (+0.16 %),
  both within the 3 % criterion; the 16^3 LBTE is a cross-check only and the
  quoted 300 K value stays on the 10^3 formula. 16^3 RTA at 300 K: 2.9599 old /
  3.2316 new.
- R_xx is an RTA ratio; applying it to the LBTE + coherence value is the same
  approximation as the published value. R_xx(300 K) changes from 0.8571 to
  0.8493 (-0.91 %).
- kappa_zz is compared on the **rest term** only, as requested. For MnIn2Se5 the
  published convention is the plateau mean over 24^3-32^3 (+/- full range); for
  MnIn2Se4 it is the `estimate_intrinsic` of `kappa_zz_decompose.py`
  (rest at 30^3 + cell-bias correction). Both are listed. The totals in the
  JSONs carry the Gamma-Z quadrature artifact and are not quoted.
- The new FC3 raises kappa strongly: MnIn2Se4 in-plane 4.67 -> 5.34 (+14.2 %),
  Mn2In2Se5 in-plane 3.37 -> 3.67 (+8.7 %; spin-disordered 2.89 -> 3.11,
  +7.7 %); kappa_zz rest 0.648 -> 0.968 (+49.4 %) and 0.977 -> 1.315 (+34.7 %).
  The LBTE/RTA ratio drops (124: 1.240 -> 1.162, -6.3 %; 215 at 10^3:
  1.059 -> 1.042, -1.6 %) and the coherence term changes little (124 SMM19
  -2.7 %, 215 SMM19 +7.1 %). The FC3-cutoff caveats of the published values
  still apply: the rotfix is a constraint fix on the same 4x4x1 data, not a
  larger cutoff.
- MnIn2Se4 9-T coherence: the 300 K quoted value uses the 3.24.0 SMM19
  coherence (0.0908 old); the report's 9-T kappa(T) of MnIn2Se4 used the 4.4.0
  IBDB19 coherence (0.0963 old), so both are listed per temperature. The
  LBTE+coherence column of the MnIn2Se4 9-T table uses SMM19.
- LBTE runs were done at 64 threads (HanHai 64-thread jobs, jzzn p300) and 32
  threads (single-T jobs) on nodes with free capacity; the phono3py LBTE/RTA
  results are thread-count independent (old 4.4.0 vs 3.24.0 agree to <1e-5 in
  the cross-checks).
- The 9-temperature table is a bonus beyond the 300 K production numbers: every
  T that exists on both clusters is compared in the cross-cluster table. Status
  when this file was written: both materials complete at all 9 T for old and
  new. MnIn2Se4: 14^3 LBTE + RTA at 9 T (new 400 K LBTE 3.8412, 500 K LBTE
  3.0680 from HanHai 672977/672978); SMM19 coherence at 9 T for both from the
  jzzn coherence-only runs; 4.4.0 IBDB19 coherence at 400/500 K is present for
  the new FC3 only. Mn2In2Se5: 16^3 RTA (4.4.0) at 9 T for old and new; 16^3
  LBTE + coherence direct at old 30-300 K and new 30, 60, 150, 200, 300 K, and
  fallback rows at old 400, 500, 700 K and new 100, 400, 500, 700 K (see the
  bullet above); the 300 K numbers with all kappa_zz / spin / gate numbers are
  complete.
- **VCA with the rotfix FC3 (2026-12-25; §4 VCA tables, `results/vca/`)**: Mn/In antisite
  virtual-crystal kappa recomputed with the new FC3. Gate (old FC3, 300 K, 20^3 RTA,
  in-plane): 1.48754 (MnIn2Se4, x=0.44; ref 1.4879, -0.02 %) and 1.46109 (Mn2In2Se5,
  x=0.19; ref 1.4611, -0.00 %), both within 1 %. New FC3, 300 K, 20^3 RTA: 1.7479
  (MnIn2Se4; ref ~1.72, +1.6 %) and 1.6116 (Mn2In2Se5; ref ~1.58, +2.0 %), both within
  10 %. LBTE/RTA comes from the VCA LBTE runs (MnIn2Se4 14^3, Mn2In2Se5 12^3; two T
  batches 300-700 K and 30-200 K); coherence SMM19 is primary (MnIn2Se4: 3.24.0 jzzn,
  because 4.4.0 SMM19 coherence is invalid for this material -- REPORT §7; the 4.4.0
  SMM19 values are kept as `coherence_smm19_4p4_invalid`; Mn2In2Se5: 4.4.0 HanHai) and
  4.4.0 IBDB19 is recorded too; total = 20^3 RTA x LBTE/RTA + coherence(SMM19);
  kappa_zz rest on 20^3 by the kappa_zz_decompose.py definition (total minus the first
  Gamma-Z q-point). The MnIn2Se4 20^3 RTA VCA 3.24.0 cross-check (jzzn) gives 1.74786,
  identical to 4.4.0. Sensitivity (300 K, 20^3 RTA): MnIn2Se4 with x=0.19 -> 2.2583;
  Mn2In2Se5 with x=0.44 -> 1.3465. VCA is a virtual-crystal approximation, not a real
  solid solution; the caveats of the original VCA runs still apply.
- VCA runs used phono3py 4.4.0 (HanHai CPU-256 / GPU-8A100 and A800 a800, 40-64 threads)
  except the MnIn2Se4 14^3 SMM19 coherence and the 20^3 RTA cross-check (3.24.0, jzzn
  cpu192). The FC3/FC2/structure MD5s are written into every result JSON. The four 20^3
  RTA per-mode hdf5 files are ~10-12 MB each and committed; the per-mode hdf5 of the
  ordered 30^3 / 32^3 runs are handled in the ordered-mesh section (MD5 in
  `results/ordered_mesh/MD5SUMS.txt`).
- **Ordered mesh correction (2026-12-25; §4 ordered-mesh tables, `results/ordered_mesh/`)**: new
  rotfix FC3, RTA, isotopes on, T = 100 150 200 300 400 500 700 K, MnIn2Se4 at 30^3 (HanHai
  GPU-8A100 job 1097420, 40 threads, 2.7 h) and Mn2In2Se5 at 32^3 (A800 a800 job 1097421,
  40 threads, `--mem=0`, 10.4 h). A GPU split of the 32^3 run was started as insurance:
  678128 (100-300 K) finished and matched the A800 numbers (300 K 3.3691 in both), 678129
  (400-700 K) was cancelled once the A800 run had finished and passed; the A800 job was
  not cancelled. 300 K in-plane: 4.5170 (MnIn2Se4, -0.000 % vs 4.517) and 3.3691
  (Mn2In2Se5, +0.003 % vs 3.369), both PASS within 0.5 %. kappa_zz rest = total minus the
  first Gamma-Z q-point: 0.9610 at 300 K for MnIn2Se4 (30^3; rest/total 83.9 %) and 1.3205
  for Mn2In2Se5 (32^3; the 24-32^3 plateau mean is 1.315); rest/total is almost constant in
  T (83.9 % for MnIn2Se4, 75.9-76.3 % for Mn2In2Se5). Totals carry the Gamma-Z quadrature
  artifact and are not quoted. Per-branch data (mode_kappa summed over q per band) is in
  `meshfix_modes_*.csv`; the per-mode hdf5 files are committed (26.1 MB and 38.4 MB, each
  below 50 MB). The agreed fallback (T >= 200 K = 16^3 RTA x 1.0426, 100/150 K blank) is
  implemented in `analyse_meshfix.py` (rows would be marked `(f)`) but was not needed: all
  seven T are computed.
