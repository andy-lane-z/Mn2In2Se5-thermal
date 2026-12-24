# FC3 rotfix: old vs new

## Gate (RTA, 300 K, natural isotopes, in-plane)

| material | mesh | expected old | old | dev | expected new | new | dev | pass (<=1%) |
|---|---|---:|---:|---:|---:|---:|---:|---|
| MnIn2Se4 | 7x7x7 | 2.9560 | 2.9490 | -0.24% | 3.6500 | 3.6524 | +0.07% | PASS |
| Mn2In2Se5 | 8x8x2 | 2.8680 | 2.8679 | -0.01% | 3.0930 | 3.0972 | +0.14% | PASS |

## Old vs new

### MnIn2Se4 in-plane, 300 K (LBTE + coherence)

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| RTA 14^3 in-plane (isotopes on) | 3.6474 | 4.4298 | +21.45 % | W/mK |  |
| LBTE 14^3 in-plane (population) | 4.5219 | 5.1460 | +13.80 % | W/mK |  |
| LBTE / RTA (in-plane) | 1.2398 | 1.1617 | -6.30 % |  |  |
| coherence 14^3 in-plane (SMM19, phono3py 3.24.0) | 0.0908 | 0.0884 | -2.70 % | W/mK |  |
| coherence 14^3 in-plane (IBDB19, phono3py 4.4.0) | 0.0963 | 0.0961 | -0.19 % | W/mK |  |
| LBTE + coherence at 14^3 (no mesh correction) | 4.6127 | 5.2344 | +13.48 % | W/mK |  |

### Mn2In2Se5 in-plane, 300 K (LBTE + coherence)

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| RTA 16^3 in-plane (isotopes on) | 2.9599 | 3.2316 | +9.18 % | W/mK |  |
| LBTE 16^3 in-plane (population) | 3.1365 | 3.3717 | +7.50 % | W/mK |  |
| LBTE / RTA (in-plane) | 1.0596 | 1.0433 | -1.54 % |  |  |
| coherence 16^3 in-plane (SMM19, phono3py 4.4.0) | 0.1472 | 0.1576 | +7.08 % | W/mK | old reproduces published 0.1466 (+0.4 %) |
| coherence 16^3 in-plane (IBDB19, phono3py 4.4.0) | 0.1445 | 0.1549 | +7.19 % | W/mK |  |
| LBTE + coherence at 16^3 (no mesh correction) | 3.2837 | 3.5293 | +7.48 % | W/mK |  |

### MnIn2Se4 in-plane, 300 K (production composition)

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| RTA mesh correction 30^3 / 14^3 (in-plane) | 1.0130 | 1.0197 | +0.66 % |  |  |
| LBTE(14^3) x mesh corr. + coherence | 4.6713 | 5.3357 | +14.22 % | W/mK | published old 4.67 (uses 3.24.0 coherence 0.0908) |

### Mn2In2Se5 in-plane, 300 K (production composition)

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| RTA 32^3 in-plane (isotopes on) | 3.0486 | 3.3691 | +10.51 % | W/mK | published old 3.048 |

### Mn2In2Se5 in-plane, 300 K (LBTE/RTA at 10^3, the published correction mesh)

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| LBTE 10^3 in-plane (isotopes off) | 2.9879 | 3.1647 | +5.92 % | W/mK | published old 2.9879 (lowmesh_m10 job 415925) |
| RTA 10^3 in-plane (isotopes off, same run) | 2.8220 | 3.0381 | +7.66 % | W/mK | published old 2.8220 |
| LBTE / RTA at 10^3 | 1.0588 | 1.0417 | -1.62 % |  | published old 1.0588 |

### Mn2In2Se5 in-plane, 300 K (production composition)

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| RTA(32^3) x LBTE/RTA(10^3) + coherence(16^3) | 3.3751 | 3.6672 | +8.65 % | W/mK | published old 3.37 = 3.048 x 1.059 + 0.1466 |
| RTA(32^3) x LBTE/RTA(16^3) + coherence(16^3) | 3.3776 | 3.6727 | +8.74 % | W/mK | 16^3 LBTE direct (never completed in production) |

### Mn2In2Se5 in-plane, 300 K (quoted, spin-disordered)

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| production ordered x R_xx(300 K) | 2.8926 | 3.1145 | +7.67 % | W/mK | published old 2.89 = 3.37 x 0.857 |

### MnIn2Se4 kappa_zz rest term, 300 K

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| rest term, mesh 14^3 | 0.6444 | 0.9463 | +46.84 % | W/mK |  |
| rest term, mesh 18^3 | 0.6461 | 0.9406 | +45.59 % | W/mK |  |
| rest term, mesh 24^3 | 0.6457 | 0.9620 | +48.98 % | W/mK |  |
| rest term, mesh 30^3 | 0.6473 | 0.9610 | +48.46 % | W/mK |  |
| kappa_zz_decompose.py estimate_intrinsic | 0.6483 | 0.9683 | +49.36 % | W/mK | old unc 0.0029 (converged); new unc 0.0214 (converged) |

### Mn2In2Se5 kappa_zz rest term, 300 K

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| rest term, mesh 24^3 | 0.9729 | 1.3039 | +34.03 % | W/mK |  |
| rest term, mesh 28^3 | 0.9804 | 1.3206 | +34.70 % | W/mK |  |
| rest term, mesh 32^3 | 0.9764 | 1.3206 | +35.25 % | W/mK |  |
| plateau mean 24^3-32^3 (+/- full range; published convention) | 0.9765 | 1.3150 | +34.66 % | W/mK | old 0.9765 +/- 0.0075 (published old 0.977 +/- 0.008); new 1.3150 +/- 0.0166 |
| kappa_zz_decompose.py estimate_intrinsic | 0.9879 | 1.3861 | +40.31 % | W/mK | old unc 0.0114 (converged); new unc 0.0655 (converged) |

### Mn2In2Se5 spin disorder, 16x16x4, 300 K (intrinsic RTA, isotopes off)

| item | old | new | change | unit | note |
|---|---:|---:|---:|---|---|
| kappa_xx FM_ctl | 2.9789 | 3.2554 | +9.28 % | W/mK |  |
| kappa_xx PM | 2.5531 | 2.7647 | +8.29 % | W/mK |  |
| kappa_xx prod (method check) | 3.0105 | 3.2821 | +9.02 % | W/mK |  |
| R_xx = PM / FM_ctl | 0.8571 | 0.8493 | -0.91 % |  | published old 0.857 +/- 0.018 |
| kappa_zz FM_ctl | 1.0238 | 1.3114 | +28.09 % | W/mK | reference only |
| kappa_zz PM | 0.6088 | 0.7502 | +23.23 % | W/mK | reference only |

## Per-temperature: in-plane RTA / LBTE / coherence (W/mK)

### MnIn2Se4 old FC3, mesh 14^3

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

### MnIn2Se4 new FC3, mesh 14^3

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

### Mn2In2Se5 old FC3, mesh 16^3

| T (K) | RTA | LBTE | LBTE/RTA | coherence SMM19 | LBTE+coh | coherence IBDB19 |
|---:|---:|---:|---:|---:|---:|---:|
| 30 | 52.8834 | 63.0788 | 1.1928 | 0.1692 | 63.2481 | 0.1690 |
| 60 | 19.2485 | 21.1819 | 1.1004 | 0.0993 | 21.2812 | 0.0988 |
| 100 | 9.7989 | 10.5280 | 1.0744 | 0.1026 | 10.6306 | 0.1017 |
| 150 | 6.1372 | 6.5382 | 1.0653 | 0.1174 | 6.6555 | 0.1160 |
| 200 | 4.5037 | 4.7830 | 1.0620 | 0.1298 | 4.9128 | 0.1281 |
| 300 | 2.9599 | 3.1365 | 1.0596 | 0.1472 | 3.2837 | 0.1445 |
| 400 | 2.2108 | 2.3388* | 1.0579* | 0.1588 | 2.4976* | 0.1553 |
| 500 | 1.7660 | 1.8675* | 1.0575* | 0.1671 | 2.0346* | 0.1627 |
| 700 | 1.2604 | 1.3324* | 1.0571* | 0.1786 | 1.5111* | 0.1727 |

\* Fallback temperatures: the direct 16^3 LBTE + coherence run hit the 8 h limit or was cancelled and, per the agreed rule, was not resubmitted. LBTE = 16^3 RTA(T) x [10^3 LBTE/RTA(T, isotopes off)] + 16^3 SMM19 coherence(T, isotopes on); the LBTE/RTA entry is the 10^3 ratio and the coherence is direct 16^3 SMM19. 400 K: 2.2108 x 1.0579 + 0.1588 = 2.4976 (10^3 RTA 2.1017, LBTE 2.2234, ratio 1.0579); 500 K: 1.7660 x 1.0575 + 0.1671 = 2.0346 (10^3 RTA 1.6760, LBTE 1.7723, ratio 1.0575); 700 K: 1.2604 x 1.0571 + 0.1786 = 1.5111 (10^3 RTA 1.1937, LBTE 1.2619, ratio 1.0571).

### Mn2In2Se5 new FC3, mesh 16^3

| T (K) | RTA | LBTE | LBTE/RTA | coherence SMM19 | LBTE+coh | coherence IBDB19 |
|---:|---:|---:|---:|---:|---:|---:|
| 30 | 64.8968 | 74.0872 | 1.1416 | 0.4890 | 74.5762 | 0.4889 |
| 60 | 21.9095 | 23.5308 | 1.0740 | 0.1884 | 23.7192 | 0.1880 |
| 100 | 10.8726 | 11.4546* | 1.0535* | 0.1430 | 11.5977* | 0.1422 |
| 150 | 6.7439 | 7.0648 | 1.0476 | 0.1410 | 7.2058 | 0.1396 |
| 200 | 4.9307 | 5.1531 | 1.0451 | 0.1465 | 5.2996 | 0.1449 |
| 300 | 3.2316 | 3.3717 | 1.0433 | 0.1576 | 3.5293 | 0.1549 |
| 400 | 2.4113 | 2.5102* | 1.0410* | 0.1662 | 2.6765* | 0.1629 |
| 500 | 1.9253 | 2.0036* | 1.0407* | 0.1728 | 2.1765* | 0.1685 |
| 700 | 1.3735 | 1.4291* | 1.0404* | 0.1825 | 1.6115* | 0.1765 |

\* Fallback temperatures: the direct 16^3 LBTE + coherence run hit the 8 h limit or was cancelled and, per the agreed rule, was not resubmitted. LBTE = 16^3 RTA(T) x [10^3 LBTE/RTA(T, isotopes off)] + 16^3 SMM19 coherence(T, isotopes on); the LBTE/RTA entry is the 10^3 ratio and the coherence is direct 16^3 SMM19. 100 K: 10.8726 x 1.0535 + 0.1430 = 11.5977 (10^3 RTA 10.4552, LBTE 11.0149, ratio 1.0535); 400 K: 2.4113 x 1.0410 + 0.1662 = 2.6765 (10^3 RTA 2.2606, LBTE 2.3533, ratio 1.0410); 500 K: 1.9253 x 1.0407 + 0.1728 = 2.1765 (10^3 RTA 1.8018, LBTE 1.8751, ratio 1.0407); 700 K: 1.3735 x 1.0404 + 0.1825 = 1.6115 (10^3 RTA 1.2829, LBTE 1.3347, ratio 1.0404).

## Per-temperature: spin disorder R_xx = kappa_xx(PM)/kappa_xx(FM_ctl)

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

## Cross-cluster / cross-version checks (phono3py 4.4.0 HanHai vs 3.24.0 jzzn)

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
