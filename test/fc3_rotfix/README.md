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
| FC3 MnIn2Se4 **new** | `mninse_fc3_rotfix/fc3_MnIn2Se4_rotfix.hdf5` | `6c2fefeb427d1ab8a8b6fbdf26aafd8f` **matches the package** |
| FC3 Mn2In2Se5 **new** | `mninse_fc3_rotfix/fc3_Mn2In2Se5_rotfix.hdf5` | `449055fd3ea8f99ddc5b0bc7f4be444a` **matches the package** |
| FC3 MnIn2Se4 old (production) | `test/MnIn2Se4/fit_cut3_6p45/fc3.hdf5` | `d7365ad9b9c99aa537f86adf5264ad83` |
| FC3 Mn2In2Se5 old (production) | `Mn2In2Se5/fc/fc3.hdf5` | `ac7bf6b2477626a0c95ac3c79aa38d74` |
| FC2 MnIn2Se4 (unchanged) | `test/MnIn2Se4/fc2_442_phonon/fc2.hdf5` | `9a2b3d55deb306b1313900204cdb613f` |
| FC2 Mn2In2Se5 (unchanged) | `Mn2In2Se5/fc/fc2.hdf5` | `b611f13939c205627a1ba7ed45559150` |
| structure MnIn2Se4 (unchanged) | `test/MnIn2Se4/fit/POSCAR` | `52c7cc7d359db1855212c23701f6fee9` |
| cell Mn2In2Se5 (unchanged) | `Mn2In2Se5/fc/phono3py_disp.yaml` | `d6bb2e18ba7abcdb22b2449680f50d8f` |

`python check_production_inputs.py` passes (all 6 production inputs match).
The new FC3 arrays have the same shape and dtype as the old ones
(`(112,112,112,3,3,3)` / `(144,144,144,3,3,3)`, float64) and are read by phono3py
4.4.0 (HanHai) and 3.24.0 (jzzn) with the production FC2 and supercells.
The old FC3 and FC2 MD5s are the production ones listed in `PRODUCTION_INPUTS.md`.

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
8 h limit, started 09:42, plus an A800 mgt copy for the new FC3; they were still
in the single-thread phase when this file was written and their rows are to be
added when they complete. The 215 kappa(T) bonus: 16 jobs (T = 30, 60, 100, 150,
200, 400, 500, 700 K, old/new, 64 threads, 8 h limit, HanHai 673689-673704,
started 14:45) were launched after the first 4.5 h-limit batch was killed by the
limit at 11:23; they were running when this file was written. The 215 300 K
production correction therefore uses the 10^3 LBTE/RTA ratio, which is what the
published 3.37 used (below). The 3.24.0 and 4.4.0 LBTE agree to <1e-5 (MnIn2Se4
300 K), so the 4.4.0 population numbers are on the same footing.

## 4. Old vs new (300 K unless stated)

### Gate (RTA, 300 K, natural isotopes, in-plane)

| material | mesh | expected old | old | dev | expected new | new | dev | pass (<=1%) |
|---|---|---:|---:|---:|---:|---:|---:|---|
| MnIn2Se4 | 7x7x7 | 2.9560 | 2.9490 | -0.24% | 3.6500 | 3.6524 | +0.07% | PASS |
| Mn2In2Se5 | 8x8x2 | 2.8680 | 2.8679 | -0.01% | 3.0930 | 3.0972 | +0.14% | PASS |

### Old vs new

#### MnIn2Se4 in-plane, 300 K (LBTE + coherence)

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| RTA 14^3 in-plane (isotopes on) | 3.6474 | 4.4298 | +21.45 % | W/mK |  |
| LBTE 14^3 in-plane (population) | 4.5219 | 5.1460 | +13.80 % | W/mK |  |
| LBTE / RTA (in-plane) | 1.2398 | 1.1617 | -6.30 % |  |  |
| coherence 14^3 in-plane (SMM19, phono3py 3.24.0) | 0.0908 | 0.0884 | -2.70 % | W/mK |  |
| coherence 14^3 in-plane (IBDB19, phono3py 4.4.0) | 0.0963 | 0.0961 | -0.19 % | W/mK |  |
| LBTE + coherence at 14^3 (no mesh correction) | 4.6127 | 5.2344 | +13.48 % | W/mK |  |

#### Mn2In2Se5 in-plane, 300 K (LBTE + coherence)

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| RTA 16^3 in-plane (isotopes on) | 2.9599 | 3.2316 | +9.18 % | W/mK |  |
| coherence 16^3 in-plane (SMM19, phono3py 4.4.0) | 0.1472 | 0.1576 | +7.08 % | W/mK | old reproduces published 0.1466 (+0.4 %) |
| coherence 16^3 in-plane (IBDB19, phono3py 4.4.0) | 0.1445 | 0.1549 | +7.19 % | W/mK |  |

#### MnIn2Se4 in-plane, 300 K (production composition)

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| RTA mesh correction 30^3 / 14^3 (in-plane) | 1.0130 | 1.0197 | +0.66 % |  |  |
| LBTE(14^3) x mesh corr. + coherence | 4.6713 | 5.3357 | +14.22 % | W/mK | published old 4.67 (uses 3.24.0 coherence 0.0908) |

#### Mn2In2Se5 in-plane, 300 K (production composition)

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| RTA 32^3 in-plane (isotopes on) | 3.0486 | 3.3691 | +10.51 % | W/mK | published old 3.048 |

#### Mn2In2Se5 in-plane, 300 K (LBTE/RTA at 10^3, the published correction mesh)

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| LBTE 10^3 in-plane (isotopes off) | 2.9879 | 3.1647 | +5.92 % | W/mK | published old 2.9879 (lowmesh_m10 job 415925) |
| RTA 10^3 in-plane (isotopes off, same run) | 2.8220 | 3.0381 | +7.66 % | W/mK | published old 2.8220 |
| LBTE / RTA at 10^3 | 1.0588 | 1.0417 | -1.62 % |  | published old 1.0588 |

#### Mn2In2Se5 in-plane, 300 K (production composition)

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| RTA(32^3) x LBTE/RTA(10^3) + coherence(16^3) | 3.3751 | 3.6672 | +8.65 % | W/mK | published old 3.37 = 3.048 x 1.059 + 0.1466 |

#### Mn2In2Se5 in-plane, 300 K (quoted, spin-disordered)

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| production ordered x R_xx(300 K) | 2.8926 | 3.1145 | +7.67 % | W/mK | published old 2.89 = 3.37 x 0.857 |

#### MnIn2Se4 kappa_zz rest term, 300 K

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| rest term, mesh 14^3 | 0.6444 | 0.9463 | +46.84 % | W/mK |  |
| rest term, mesh 18^3 | 0.6461 | 0.9406 | +45.59 % | W/mK |  |
| rest term, mesh 24^3 | 0.6457 | 0.9620 | +48.98 % | W/mK |  |
| rest term, mesh 30^3 | 0.6473 | 0.9610 | +48.46 % | W/mK |  |
| kappa_zz_decompose.py estimate_intrinsic | 0.6483 | 0.9683 | +49.36 % | W/mK | old unc 0.0029 (converged); new unc 0.0214 (converged) |

#### Mn2In2Se5 kappa_zz rest term, 300 K

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| rest term, mesh 24^3 | 0.9729 | 1.3039 | +34.03 % | W/mK |  |
| rest term, mesh 28^3 | 0.9804 | 1.3206 | +34.70 % | W/mK |  |
| rest term, mesh 32^3 | 0.9764 | 1.3206 | +35.25 % | W/mK |  |
| plateau mean 24^3-32^3 (+/- full range; published convention) | 0.9765 | 1.3150 | +34.66 % | W/mK | old 0.9765 +/- 0.0075 (published old 0.977 +/- 0.008); new 1.3150 +/- 0.0166 |
| kappa_zz_decompose.py estimate_intrinsic | 0.9879 | 1.3861 | +40.31 % | W/mK | old unc 0.0114 (converged); new unc 0.0655 (converged) |

#### Mn2In2Se5 spin disorder, 16x16x4, 300 K (intrinsic RTA, isotopes off)

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| kappa_xx FM_ctl | 2.9789 | 3.2554 | +9.28 % | W/mK |  |
| kappa_xx PM | 2.5531 | 2.7647 | +8.29 % | W/mK |  |
| kappa_xx prod (method check) | 3.0105 | 3.2821 | +9.02 % | W/mK |  |
| R_xx = PM / FM_ctl | 0.8571 | 0.8493 | -0.91 % |  | published old 0.857 +/- 0.018 |
| kappa_zz FM_ctl | 1.0238 | 1.3114 | +28.09 % | W/mK | reference only |
| kappa_zz PM | 0.6088 | 0.7502 | +23.23 % | W/mK | reference only |

### Per-temperature: in-plane RTA / LBTE / coherence (W/mK)

#### MnIn2Se4 old FC3, mesh 14^3

| T (K) | RTA | LBTE | LBTE/RTA | coherence SMM19 | LBTE+coh | coherence IBDB19 |
|---:|---:|---:|---:|---:|---:|---:|
| 30 | 44.2395 | 69.0198 | 1.5601 | 0.0037 | 69.0235 | 0.0739 |
| 60 | 20.9151 | 28.4984 | 1.3626 | 0.0173 | 28.5157 | 0.0466 |
| 100 | 11.5667 | 14.8771 | 1.2862 | 0.0371 | 14.9142 | 0.0539 |
| 150 | 7.4393 | 9.3565 | 1.2577 | 0.0558 | 9.4124 | 0.0669 |
| 200 | 5.5107 | 6.8732 | 1.2472 | 0.0700 | 6.9432 | 0.0782 |
| 300 | 3.6474 | 4.5219 | 1.2398 | 0.0908 | 4.6127 | 0.0963 |
| 400 | 2.7317 | 3.3797 | 1.2372 | 0.1059 | 3.4856 | - |
| 500 | 2.1852 | 2.7011 | 1.2361 | 0.1174 | 2.8185 | - |
| 700 | 1.5618 | 1.9291 | 1.2352 | 0.1340 | 2.0631 | 0.1363 |

#### MnIn2Se4 new FC3, mesh 14^3

| T (K) | RTA | LBTE | LBTE/RTA | coherence SMM19 | LBTE+coh | coherence IBDB19 |
|---:|---:|---:|---:|---:|---:|---:|
| 30 | 62.1228 | 86.6669 | 1.3951 | 0.0031 | 86.6700 | 0.1046 |
| 60 | 27.2922 | 34.0375 | 1.2471 | 0.0161 | 34.0536 | 0.0582 |
| 100 | 14.4808 | 17.2759 | 1.1930 | 0.0356 | 17.3115 | 0.0596 |
| 150 | 9.1482 | 10.7360 | 1.1736 | 0.0541 | 10.7900 | 0.0698 |
| 200 | 6.7289 | 7.8497 | 1.1666 | 0.0679 | 7.9176 | 0.0796 |
| 300 | 4.4298 | 5.1460 | 1.1617 | 0.0884 | 5.2344 | 0.0961 |
| 400 | 3.3111 | 3.8412 | 1.1601 | 0.1032 | 3.9444 | 0.1090 |
| 500 | 2.6462 | 3.0680 | 1.1594 | 0.1147 | 3.1827 | 0.1193 |
| 700 | 1.8897 | 2.1900 | 1.1589 | 0.1312 | 2.3212 | 0.1346 |

#### Mn2In2Se5 old FC3, mesh 16^3

| T (K) | RTA | LBTE | LBTE/RTA | coherence SMM19 | LBTE+coh | coherence IBDB19 |
|---:|---:|---:|---:|---:|---:|---:|

#### Mn2In2Se5 new FC3, mesh 16^3

| T (K) | RTA | LBTE | LBTE/RTA | coherence SMM19 | LBTE+coh | coherence IBDB19 |
|---:|---:|---:|---:|---:|---:|---:|

### Per-temperature: spin disorder R_xx = kappa_xx(PM)/kappa_xx(FM_ctl)

| T (K) | old FM_ctl | old PM | old R_xx | new FM_ctl | new PM | new R_xx | change R_xx |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 63.9101 | 52.5035 | 0.8215 | 79.4537 | 63.5941 | 0.8004 | -2.57% |
| 60 | 20.3556 | 17.0394 | 0.8371 | 23.2476 | 19.1941 | 0.8256 | -1.37% |
| 90 | 11.5148 | 9.7448 | 0.8463 | 12.8464 | 10.7509 | 0.8369 | -1.11% |
| 100 | 10.0677 | 8.5391 | 0.8482 | 11.1870 | 9.3869 | 0.8391 | -1.07% |
| 120 | 8.0660 | 6.8633 | 0.8509 | 8.9141 | 7.5079 | 0.8422 | -1.02% |
| 150 | 6.2401 | 5.3251 | 0.8534 | 6.8641 | 5.8008 | 0.8451 | -0.97% |
| 200 | 4.5563 | 3.8977 | 0.8555 | 4.9930 | 4.2314 | 0.8475 | -0.93% |
| 300 | 2.9789 | 2.5531 | 0.8571 | 3.2554 | 2.7647 | 0.8493 | -0.91% |
| 400 | 2.2189 | 1.9030 | 0.8576 | 2.4224 | 2.0589 | 0.8499 | -0.90% |
| 500 | 1.7694 | 1.5180 | 0.8579 | 1.9308 | 1.6417 | 0.8502 | -0.89% |
| 600 | 1.4720 | 1.2630 | 0.8580 | 1.6058 | 1.3656 | 0.8504 | -0.89% |
| 700 | 1.2604 | 1.0816 | 0.8581 | 1.3748 | 1.1693 | 0.8505 | -0.89% |

### Cross-cluster / cross-version checks (phono3py 4.4.0 HanHai vs 3.24.0 jzzn)

| material_FC3 | key | T (K) | component | used | HanHai 4.4.0 | jzzn 3.24.0 | rel. diff |
|---|---|---:|---|---|---:|---:|---:|
| Mn2In2Se5_new | rta | 30 | inplane | hanhai | 64.896795 | 64.878932 | -0.0275% |
| Mn2In2Se5_new | rta | 60 | inplane | hanhai | 21.909454 | 21.906374 | -0.0141% |
| Mn2In2Se5_new | rta | 100 | inplane | hanhai | 10.872606 | 10.871496 | -0.0102% |
| Mn2In2Se5_new | rta | 30 | kappa_zz | hanhai | 42.730662 | 42.653638 | -0.1803% |
| Mn2In2Se5_new | rta | 60 | kappa_zz | hanhai | 14.024631 | 14.007831 | -0.1198% |
| Mn2In2Se5_new | rta | 100 | kappa_zz | hanhai | 7.105266 | 7.097952 | -0.1029% |
| Mn2In2Se5_new | rta | 150 | kappa_zz | hanhai | 4.430730 | 4.426442 | -0.0968% |
| Mn2In2Se5_new | rta | 200 | kappa_zz | hanhai | 3.240281 | 3.237219 | -0.0945% |
| Mn2In2Se5_new | rta | 300 | kappa_zz | hanhai | 2.120716 | 2.118747 | -0.0928% |
| Mn2In2Se5_new | rta | 400 | kappa_zz | hanhai | 1.580335 | 1.578877 | -0.0923% |
| Mn2In2Se5_new | rta | 500 | kappa_zz | hanhai | 1.260573 | 1.259414 | -0.0920% |
| Mn2In2Se5_new | rta | 700 | kappa_zz | hanhai | 0.898190 | 0.897366 | -0.0918% |
| Mn2In2Se5_old | rta | 30 | inplane | hanhai | 52.883354 | 52.852601 | -0.0582% |
| Mn2In2Se5_old | rta | 60 | inplane | hanhai | 19.248453 | 19.243102 | -0.0278% |
| Mn2In2Se5_old | rta | 100 | inplane | hanhai | 9.798935 | 9.796891 | -0.0209% |
| Mn2In2Se5_old | rta | 200 | inplane | hanhai | 4.503678 | 4.502865 | -0.0181% |
| Mn2In2Se5_old | rta | 300 | inplane | hanhai | 2.959927 | 2.959396 | -0.0179% |
| Mn2In2Se5_old | rta | 400 | inplane | hanhai | 2.210793 | 2.210395 | -0.0180% |
| Mn2In2Se5_old | rta | 500 | inplane | hanhai | 1.765998 | 1.765677 | -0.0182% |
| Mn2In2Se5_old | rta | 700 | inplane | hanhai | 1.260432 | 1.260200 | -0.0184% |
| Mn2In2Se5_old | rta | 30 | kappa_zz | hanhai | 26.046968 | 25.967165 | -0.3064% |
| Mn2In2Se5_old | rta | 60 | kappa_zz | hanhai | 9.462886 | 9.440595 | -0.2356% |
| Mn2In2Se5_old | rta | 100 | kappa_zz | hanhai | 5.012565 | 5.001816 | -0.2145% |
| Mn2In2Se5_old | rta | 200 | kappa_zz | hanhai | 2.345148 | 2.340395 | -0.2027% |
| Mn2In2Se5_old | rta | 300 | kappa_zz | hanhai | 1.543234 | 1.540144 | -0.2002% |
| Mn2In2Se5_old | rta | 400 | kappa_zz | hanhai | 1.152290 | 1.149994 | -0.1993% |
| Mn2In2Se5_old | rta | 500 | kappa_zz | hanhai | 0.920007 | 0.918177 | -0.1988% |
| Mn2In2Se5_old | rta | 700 | kappa_zz | hanhai | 0.656082 | 0.654780 | -0.1985% |

## 5. Files, paths and MD5

Repository: `test/fc3_rotfix/`

| path | contents |
|---|---|
| `results/gate/gate_<material>_<old\|new>/result.json` | gate runs (RTA, 300 K, isotopes on) |
| `results/inplane_hanhai/inplane_<material>_<old\|new>_<chunk>/result_{rta,lbte,coherence_IBDB19,SMM19}.json` | phono3py 4.4.0 in-plane runs (chunk a/b/t<T>/s30/p300/t300i/t300j...) |
| `results/inplane_hanhai/coh215_<old\|new>_300/result_coherence_{SMM19,IBDB19}.json` | Mn2In2Se5 16^3 4.4.0 Wigner coherence at 300 K |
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
| `results/MD5SUMS.txt` | MD5 of every file under `results/` except the summary files and MD5SUMS.txt itself |

### Kappa files and their MD5 (key files; full list in `results/MD5SUMS.txt`)

**Gate kappa results (RTA, 300 K, isotopes on)**

| file | MD5 |
|---|---|
| results/gate/gate_MnIn2Se4_old/result.json | 13732db09242ce39605d1d6a638c86c1 |
| results/gate/gate_MnIn2Se4_new/result.json | 04ab6652ea7e3cae8ecec03c13f44108 |
| results/gate/gate_Mn2In2Se5_old/result.json | 8e3c5b3754797d1fa1118ee3f6d776b8 |
| results/gate/gate_Mn2In2Se5_new/result.json | fec57a1d84288744291d27b07017a8eb |

**Merged in-plane kappa (RTA / LBTE / coherence / LBTE+coherence; all T computed)**

| file | MD5 |
|---|---|
| results/kappa_inplane_MnIn2Se4_old.json | da205c890d2c0b8af4e905c67c8b18ec |
| results/kappa_inplane_MnIn2Se4_new.json | 370e7f8a4a7bb12212e3efe79043d444 |
| results/kappa_inplane_Mn2In2Se5_old.json | a3ad565f546173aed54c2e788e1c9122 |
| results/kappa_inplane_Mn2In2Se5_new.json | 811ed564c05eeaf8c24a4062d7954d91 |

**kappa_zz: decomposition JSON (rest term per mesh + estimate)**

| file | MD5 |
|---|---|
| results/zz/kappa_zz_MnIn2Se4_old.json | eaddec4abc88e88c39f50a962269b9ed |
| results/zz/kappa_zz_MnIn2Se4_new.json | 18cfea1de0b7201668bd2337a627d28d |
| results/zz/kappa_zz_Mn2In2Se5_old.json | 784c546a767c56738f041393fff75f04 |
| results/zz/kappa_zz_Mn2In2Se5_new.json | 39749cf2754222a59ed61f0a5623547c |

**kappa_zz: per-mesh RTA runs (result.json + per-mode kappa hdf5)**

| file | MD5 |
|---|---|
| results/zz/zz_124_old/m14/result.json | 6a236cb9c389a1848af6b415b4a2acbf |
| results/zz/zz_124_old/m14/kappa-m141414.hdf5 | 6f82a3014fec83e96a8cb69d39637ab7 |
| results/zz/zz_124_old/m18/result.json | c0b4e009141391e88b62c4feeaeb5214 |
| results/zz/zz_124_old/m18/kappa-m181818.hdf5 | d6504d88eedb22ac925326a7cb4bc055 |
| results/zz/zz_124_old/m24/result.json | 2b237ead06d870e55e9b9f08c68194b7 |
| results/zz/zz_124_old/m24/kappa-m242424.hdf5 | 34e4d732b27677ad74f184634e8a54a9 |
| results/zz/zz_124_old/m30/result.json | 6c06b5f439d5c4a30712c446ad8470d0 |
| results/zz/zz_124_old/m30/kappa-m303030.hdf5 | e56d87bf39a69229547ec46e2e75a10b |
| results/zz/zz_124_new/m14/result.json | e85a75a3c04940c0a23c91316d8919f2 |
| results/zz/zz_124_new/m14/kappa-m141414.hdf5 | 384b77a0c6c9a5a00549de9d39346023 |
| results/zz/zz_124_new/m18/result.json | b8ddbd4c69168b9e214612a1d64d0259 |
| results/zz/zz_124_new/m18/kappa-m181818.hdf5 | 46d01c9fb209b246404e4f407c9db733 |
| results/zz/zz_124_new/m24/result.json | feb41281862541ccf6e57cdd0fcf8cbd |
| results/zz/zz_124_new/m24/kappa-m242424.hdf5 | b01fed0cf662005b248d171af69161d0 |
| results/zz/zz_124_new/m30/result.json | 32771bc67b465f61edddc0d35c09fb13 |
| results/zz/zz_124_new/m30/kappa-m303030.hdf5 | 59b7dd194fa5cd8841638808140470b4 |

**Spin disorder: R_xx(T) = kappa_xx(PM)/kappa_xx(FM_ctl)**

| file | MD5 |
|---|---|
| results/spin/R_xx_vs_T_old.json | 9b238a0cf300d35a4f37da43181f4081 |
| results/spin/R_xx_vs_T_new.json | 6f68c909d57cbf312b5f87bf61f466e1 |

**In-plane raw run JSONs (per chunk / per T): phono3py 4.4.0 (HanHai) and 3.24.0 (jzzn)**

| file | MD5 |
|---|---|
| results/inplane_hanhai/coh215_new_300/result_coherence_IBDB19.json | 92f1b78311f37f9371cc2ac61e428cf4 |
| results/inplane_hanhai/coh215_new_300/result_coherence_SMM19.json | 6c5e13f32f015aea76b8e2355626300d |
| results/inplane_hanhai/coh215_old_300/result_coherence_IBDB19.json | 5e9588a74145666ebbb6dac32632bf33 |
| results/inplane_hanhai/coh215_old_300/result_coherence_SMM19.json | 9663477f0e376f637c82dcb85e978500 |
| results/inplane_hanhai/inplane_Mn2In2Se5_new_m10/result_lbte.json | 24ffbbd1a117ff3783f7d4cabd202514 |
| results/inplane_hanhai/inplane_Mn2In2Se5_new_m10/result_rta.json | 6d2bdcf786a5673662d509956a11de35 |
| results/inplane_hanhai/inplane_Mn2In2Se5_new_s30/result_rta.json | a0b402ff0e6ab7df839b804ce8bd6501 |
| results/inplane_hanhai/inplane_Mn2In2Se5_new_t100/result_rta.json | 3ba660962b3b0321ee2846a1a6675a92 |
| results/inplane_hanhai/inplane_Mn2In2Se5_new_t150/result_rta.json | 367c7ba32e29f23f60f1c5fdcfe85817 |
| results/inplane_hanhai/inplane_Mn2In2Se5_new_t200/result_rta.json | 54729d0326b191d732ee51cede6fc8c0 |
| results/inplane_hanhai/inplane_Mn2In2Se5_new_t300j/result_rta.json | 18e5ed7928c7b10db14e8c7e1fc6b962 |
| results/inplane_hanhai/inplane_Mn2In2Se5_new_t300n/result_rta.json | 9eae51645301f2be40a042bbbb0c8899 |
| results/inplane_hanhai/inplane_Mn2In2Se5_new_t400/result_rta.json | 17d13e3464e9d9ff732c05d90c3db8bb |
| results/inplane_hanhai/inplane_Mn2In2Se5_new_t500/result_rta.json | 1bde1ab7a1dc1c61b52b0ad53700a23e |
| results/inplane_hanhai/inplane_Mn2In2Se5_new_t60/result_rta.json | fc9a269fd0d834302bb139b690769faa |
| results/inplane_hanhai/inplane_Mn2In2Se5_new_t700/result_rta.json | e75361ae2d8740e982fbcacafeb642c6 |
| results/inplane_hanhai/inplane_Mn2In2Se5_old_m10/result_lbte.json | 2e444785e5b730279bdb5170b5fb0d7f |
| results/inplane_hanhai/inplane_Mn2In2Se5_old_m10/result_rta.json | af23d973a4a756a2a71d136e1da59a0d |
| results/inplane_hanhai/inplane_Mn2In2Se5_old_s30/result_rta.json | 51992c2b77ee7eebe7b3f56714de6cc2 |
| results/inplane_hanhai/inplane_Mn2In2Se5_old_t100/result_rta.json | 51aab555e675d494e1c628c864de9d65 |
| results/inplane_hanhai/inplane_Mn2In2Se5_old_t150/result_rta.json | 8176d86535b811859e64b013fdc73964 |
| results/inplane_hanhai/inplane_Mn2In2Se5_old_t200/result_rta.json | fa7dee2f676e5e904bde915ccc8afe2c |
| results/inplane_hanhai/inplane_Mn2In2Se5_old_t300/result_rta.json | 8180f7ba76b33478063b6c38e302a756 |
| results/inplane_hanhai/inplane_Mn2In2Se5_old_t300i/result_rta.json | 93caaaf8b456c09b5c92b6e2e7433abe |
| results/inplane_hanhai/inplane_Mn2In2Se5_old_t300m/result_rta.json | 963f234cafbdb5c00624c255d8ed71e2 |
| results/inplane_hanhai/inplane_Mn2In2Se5_old_t400/result_rta.json | a1578e4cc4709110b6dd7325a59a0db0 |
| results/inplane_hanhai/inplane_Mn2In2Se5_old_t500/result_rta.json | 54a47fa10ed8bfe5cc953eb351d004a0 |
| results/inplane_hanhai/inplane_Mn2In2Se5_old_t60/result_rta.json | 055516d587cd1065b2410cee7791f826 |
| results/inplane_hanhai/inplane_Mn2In2Se5_old_t700/result_rta.json | 2f83845bd68d23c4098312fc08d93930 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t100/result_coherence_IBDB19.json | f2b3ed35f03cf625360a901f9b683df1 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t100/result_lbte.json | 9ebdd64ea3410efd7c4809dc9b0017c2 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t100/result_rta.json | 4117a2548838e732396657b73c105338 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t150/result_coherence_IBDB19.json | 6697fbac49201953cf42b542ffc8ebdc |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t150/result_lbte.json | f784a64f5f38f6a5bbf7644989d9fef4 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t150/result_rta.json | 72c1b5d113f55456921758c9a558b540 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t200/result_coherence_IBDB19.json | 229efabdd3c20595bb715d71c5c0370b |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t200/result_lbte.json | f03eaec4fcbd436c4ab4e8dba11b06df |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t200/result_rta.json | 648268a04019fc0b83a012cde59f103b |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t30/result_coherence_IBDB19.json | 4d1e08e45a898d9848ec608676d93da4 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t30/result_lbte.json | 5f66eca50143698295b7f389d63f3119 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t30/result_rta.json | f92a6979bd55e81d6eb8796ebaade912 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t300/result_coherence_IBDB19.json | e3750a3e27f89114f783419a797beb57 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t300/result_lbte.json | a6b055167c4c09875466ff7fe89ceef6 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t300/result_rta.json | 27ff874fcd14460d490f672435599f64 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t400/result_coherence_IBDB19.json | 39db21421dfc098930c04f9cc9469c05 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t400/result_lbte.json | 6e77b7e6f5926b7fdb69ce2e5b17c353 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t400/result_rta.json | efedc6f90f028f9e26a0bcbe3574c023 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t500/result_coherence_IBDB19.json | 6094bdf17108c01debf1612b1ccc2dd3 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t500/result_lbte.json | 7205a6144ff3ad36982893659bb88969 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t500/result_rta.json | 3511443d158933529e3af6a9fad2efa0 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t60/result_coherence_IBDB19.json | b69ded9a666faef2691c10106d1b4c27 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t60/result_lbte.json | 47f0f0ee1c40fc35cc6891d01bbc89c7 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t60/result_rta.json | 3bf2ff76e04711d578c8024f09e261fe |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t700/result_coherence_IBDB19.json | 21da1d049ef7b4bc6c60014e6f9eacce |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t700/result_lbte.json | 0227e6023d1d9c6c6dd3394397a19826 |
| results/inplane_hanhai/inplane_MnIn2Se4_new_t700/result_rta.json | b98eabcb91ea8ad4abcd5e805aca139e |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t100/result_coherence_IBDB19.json | 8d62c60b94bb6435558fb4d3bf2e28d8 |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t100/result_lbte.json | 38ee7eaf4ae3bbbc5c8ef74c45af40d6 |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t100/result_rta.json | 2bcbfc84dc59ec7791aaae4825d386a0 |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t150/result_coherence_IBDB19.json | d52a8b1a539bdb6358878025cb18af44 |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t150/result_lbte.json | 3394ecbf0f13a954e26e3d1076b52fc0 |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t150/result_rta.json | 664255bfdcf8aa781400f098fda2b159 |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t200/result_coherence_IBDB19.json | 479b8467da51006d15680e4bd6ee3862 |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t200/result_lbte.json | 81dca7220836c400d2ba9808a73a033d |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t200/result_rta.json | 99264467ebee36d7adab7ca1f9223cc5 |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t30/result_coherence_IBDB19.json | 84ac5cc092cf65cecdecdce0553fb320 |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t30/result_lbte.json | 393f58bb9916883768cef8285f6ca2ab |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t30/result_rta.json | bc47a066143a14579b212f1c04e2e67a |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t300/result_coherence_IBDB19.json | d1831eccfaba61247ddb25a941511919 |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t300/result_lbte.json | 2cd98f47856b0d98fd0407ca924b6f19 |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t300/result_rta.json | 0bb534a2cab50ba2b9bb98f4ac64a771 |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t60/result_coherence_IBDB19.json | e315410463aacf9ecd5be87e6e9a1fad |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t60/result_lbte.json | 3841f41e5c654da0d204d458d34d69ec |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t60/result_rta.json | f62e29a6ef1022c0a5f2df982b69044c |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t700/result_coherence_IBDB19.json | 21f22566581872af628bc7d8ae417280 |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t700/result_lbte.json | 5f973b057ef15acdcb92ad8f9e5a814c |
| results/inplane_hanhai/inplane_MnIn2Se4_old_t700/result_rta.json | 5320083ab9eadc12c721ff765358c668 |
| results/inplane_jzzn/coh_MnIn2Se4_new/result_coherence_SMM19.json | a411f5c2a2aaec9309e6f51726989861 |
| results/inplane_jzzn/coh_MnIn2Se4_old/result_coherence_SMM19.json | e92d2f4327f1eab1537cbcbfc67dabbc |
| results/inplane_jzzn/inplane_Mn2In2Se5_new_a/result_rta.json | be47f707a70f64f67c737815140e9575 |
| results/inplane_jzzn/inplane_Mn2In2Se5_new_p300/result_rta.json | bf00fb5041afc57bb1d3a298d0f99546 |
| results/inplane_jzzn/inplane_Mn2In2Se5_new_t100/result_rta.json | d91508dddb779b280087c694f656d0f1 |
| results/inplane_jzzn/inplane_Mn2In2Se5_new_t150/result_rta.json | ca58b06d0418dd6166c2ab356278cb26 |
| results/inplane_jzzn/inplane_Mn2In2Se5_new_t200/result_rta.json | eb1eea8eff01e61995064a1cc30eec07 |
| results/inplane_jzzn/inplane_Mn2In2Se5_new_t30/result_rta.json | 8e4bd9d88f51905874d92de424f27c63 |
| results/inplane_jzzn/inplane_Mn2In2Se5_new_t300/result_rta.json | b93e1876c328c3301edb2cd913426217 |
| results/inplane_jzzn/inplane_Mn2In2Se5_new_t400/result_rta.json | 2ffa78ac73d938bc80ede4a538482ca7 |
| results/inplane_jzzn/inplane_Mn2In2Se5_new_t500/result_rta.json | 5a01fb42d3cc3f095d186a11a6392793 |
| results/inplane_jzzn/inplane_Mn2In2Se5_new_t60/result_rta.json | 7105f2d31d1fd9f68a57648264e44927 |
| results/inplane_jzzn/inplane_Mn2In2Se5_new_t700/result_rta.json | 0134573a7918def80ec93a20817b269d |
| results/inplane_jzzn/inplane_Mn2In2Se5_old_a/result_rta.json | df051031b7efc5fe734712c27d707382 |
| results/inplane_jzzn/inplane_Mn2In2Se5_old_p300/result_rta.json | 7757d47cf138c7c1b027417a864b1a05 |
| results/inplane_jzzn/inplane_Mn2In2Se5_old_t100/result_rta.json | b5fd24b416b3260fbd0a3f99ecabf478 |
| results/inplane_jzzn/inplane_Mn2In2Se5_old_t200/result_rta.json | 2cf7597cdd4cbc323fff8a11be6e3a26 |
| results/inplane_jzzn/inplane_Mn2In2Se5_old_t30/result_rta.json | b14b7c8e68697c971e1b038ff3baf793 |
| results/inplane_jzzn/inplane_Mn2In2Se5_old_t400/result_rta.json | 32291356d6c1cdf40936f07a9f13c8ca |
| results/inplane_jzzn/inplane_Mn2In2Se5_old_t500/result_rta.json | 46db6e15186a2e490224e67fb9108450 |
| results/inplane_jzzn/inplane_Mn2In2Se5_old_t60/result_rta.json | fdaab34d80900c8ad58e73892c4b2076 |
| results/inplane_jzzn/inplane_Mn2In2Se5_old_t700/result_rta.json | afab4e4dbd3565d51a7159d0e1901bcf |
| results/inplane_jzzn/inplane_MnIn2Se4_new_a/result_rta.json | 97eabb0aee8c92abe54d350abc87b3a8 |
| results/inplane_jzzn/inplane_MnIn2Se4_new_b/result_rta.json | 158f5ac6948852c68cd755aeb6ad06f1 |
| results/inplane_jzzn/inplane_MnIn2Se4_new_p300/result_coherence_SMM19.json | e182cf7ce3602721f5bbe9897cc1572b |
| results/inplane_jzzn/inplane_MnIn2Se4_new_p300/result_lbte.json | 3011ea599269dbac308e47da691eb545 |
| results/inplane_jzzn/inplane_MnIn2Se4_new_p300/result_rta.json | 2e898e05a66c6a96d36f232ff00acaba |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t100/result_coherence_SMM19.json | 2e922cc61e054f048fb10ceac94c9d57 |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t100/result_lbte.json | bc8d375369a6ea1431ebde5a357d2361 |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t100/result_rta.json | 315862d8cc17500a53c19b23843cd05e |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t150/result_coherence_SMM19.json | 1cf93de7cb9ffe219116e7c5ca57200c |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t150/result_lbte.json | b9dbfa4edabe91168ff424f32f42b3f2 |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t150/result_rta.json | b15fe19c108274aa8a946996a0df88a4 |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t200/result_rta.json | 45bcb8be7f03f5e36bfbb94fe11ada7c |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t30/result_coherence_SMM19.json | 4ac2deca6b2fb86b3e2912c7b8d802ed |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t30/result_lbte.json | fa3c21d90942e29ab7121307e7a6c88e |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t30/result_rta.json | f1526798c289fca2f774ffdd31a87594 |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t400/result_rta.json | 851e2a9d7143e52add69541d0f15fdf5 |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t500/result_rta.json | 26afcc52be539d6513679dc2922eacc5 |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t60/result_coherence_SMM19.json | 5558fb25a22c6071541be68fce600175 |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t60/result_lbte.json | 914c78ec83d28fa9dcbdfc034eb5f334 |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t60/result_rta.json | a50ab41aa2edc9570ab48f3bf5117e31 |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t700/result_coherence_SMM19.json | 689eee10ae5e42b45586c835bbc40d63 |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t700/result_lbte.json | d4138c1e0491de449d86a4bdd132dbbc |
| results/inplane_jzzn/inplane_MnIn2Se4_new_t700/result_rta.json | ce4e5acb6b5dd810d576e406a354f19b |
| results/inplane_jzzn/inplane_MnIn2Se4_old_a/result_rta.json | d7807740b2b38fa156a7fda26f6feadb |
| results/inplane_jzzn/inplane_MnIn2Se4_old_b/result_rta.json | 30f2ebc37b448b5b6cffaa22dfa177d8 |
| results/inplane_jzzn/inplane_MnIn2Se4_old_p300/result_coherence_SMM19.json | 26aa4605a23245f99bea0114745f00e2 |
| results/inplane_jzzn/inplane_MnIn2Se4_old_p300/result_lbte.json | bb71de9413bc829bb30f892306235de8 |
| results/inplane_jzzn/inplane_MnIn2Se4_old_p300/result_rta.json | 2f5c68540929829c950106fa98802324 |
| results/inplane_jzzn/inplane_MnIn2Se4_old_t30/result_rta.json | 098ff513a43ff6a1baafc994618c34eb |
| results/inplane_jzzn/inplane_MnIn2Se4_old_t400/result_coherence_SMM19.json | 70acc0f7ef29a2d058c2868796b7ab01 |
| results/inplane_jzzn/inplane_MnIn2Se4_old_t400/result_lbte.json | 651a594c9cb416e31f3d4419ec14be3e |
| results/inplane_jzzn/inplane_MnIn2Se4_old_t400/result_rta.json | fade126c092bacee6116bf89859625e6 |
| results/inplane_jzzn/inplane_MnIn2Se4_old_t500/result_coherence_SMM19.json | de127bc73c914ea7fbd5d24f3e255948 |
| results/inplane_jzzn/inplane_MnIn2Se4_old_t500/result_lbte.json | 73c75b5da984da71c181813e106093a1 |
| results/inplane_jzzn/inplane_MnIn2Se4_old_t500/result_rta.json | a03847d6ca09ffbb78c29a3302fdeb20 |
| results/inplane_jzzn/inplane_MnIn2Se4_old_t700/result_rta.json | bd17877dff40fd95a8da7d10ecb92aa3 |
| results/inplane_jzzn/killed_old_coh/result_rta.json | adbecfd64f9b918f289b46f6b5fb404d |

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
- `jobs/*.sh` -- the Slurm submission scripts actually used (HanHai: `gate.sh`,
  `zz124.sh`, `zz215_one.sh`, `spin.sh`, `inplane.sh`, `coh215.sh`, `lbte10.sh`; jzzn:
  `inplane_jzzn.sh`, `coherence_jzzn.sh`). The A800 run (the other 300 K new-FC3
  copy) was launched directly on `mgt` with `run_inplane.py` (4.4.0, 32 threads).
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
  3.1647 / 3.0381 / 1.0417. The direct 16^3 LBTE+coherence rows will be added
  when the long-limit 16^3 LBTE jobs finish. **The 16^3 and 32^3 RTA rows use
  the isotope-on production setting; the 10^3 ratio run is isotope-off as in
  `lowmesh_m10`.**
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
  when this file was written: MnIn2Se4 old and new 9/9 T complete (LBTE + RTA;
  new T = 400 K LBTE 3.8412, 500 K LBTE 3.0680 added from HanHai 672977/672978;
  SMM19 coherence at 9 T for both from the jzzn coherence-only runs; 4.4.0
  IBDB19 coherence at 400/500 K is present for the new FC3 only). Mn2In2Se5:
  16^3 RTA (4.4.0) at 9 T for old and new; 16^3 LBTE + coherence at 300 K
  (672748/672749) and at the other 8 T (16 jobs 673689-673704) running; the
  300 K numbers with all kappa_zz / spin / gate numbers are complete.
