# Ordered mesh correction (new rotfix FC3, RTA, isotopes on)

MnIn2Se4 at 30^3, Mn2In2Se5 at 32^3. kappa_zz rest = total minus the first
Gamma-Z q-point (kappa_zz_decompose.py definition). 300 K expected in-plane:
4.517 (MnIn2Se4) and 3.369 (Mn2In2Se5), tolerance 0.5 %.
Rows marked (f) are the agreed fallback if a 32^3 run did not finish:
T >= 200 K = 16^3 RTA(T) x 1.0426 (the 32^3/16^3 ratio at 300 K); 100 and 150 K
are left blank; kappa_zz rest is left blank for fallback rows (no 32^3 per-mode data).

## MnIn2Se4, mesh 30^3

| T (K) | in-plane RTA | kappa_zz total | first Gamma-Z | kappa_zz rest | rest/total |
|---:|---:|---:|---:|---:|---:|
| 100 | 14.7734 | 3.5781 | 0.5695 | 3.0085 | 84.1% |
| 150 | 9.3315 | 2.3241 | 0.3738 | 1.9503 | 83.9% |
| 200 | 6.8626 | 1.7281 | 0.2787 | 1.4494 | 83.9% |
| 300 | 4.5170 | 1.1460 | 0.1850 | 0.9610 | 83.9% |
| 400 | 3.3760 | 0.8583 | 0.1385 | 0.7198 | 83.9% |
| 500 | 2.6978 | 0.6864 | 0.1107 | 0.5757 | 83.9% |
| 700 | 1.9264 | 0.4903 | 0.0790 | 0.4112 | 83.9% |

300 K in-plane 4.5170 vs expected 4.517 (-0.000 %, PASS); per-branch data: `meshfix_modes_MnIn2Se4_m30.csv`; hdf5 MD5 `97c40ba2d09869c22f5f4b15f5d4df78` (26.1 MB, committed).
Inputs: FC3 `test/fc3_rotfix/mninse_fc3_rotfix/fc3_MnIn2Se4_rotfix.hdf5` MD5 `6c2fefeb427d1ab8a8b6fbdf26aafd8f`; FC2 `test/MnIn2Se4/fc2_442_phonon/fc2.hdf5` MD5 `9a2b3d55deb306b1313900204cdb613f`; structure `test/MnIn2Se4/fit/POSCAR` MD5 `52c7cc7d359db1855212c23701f6fee9`.

## Mn2In2Se5, mesh 32^3

| T (K) | in-plane RTA | kappa_zz total | first Gamma-Z | kappa_zz rest | rest/total |
|---:|---:|---:|---:|---:|---:|
| 100 | 11.3529 | 5.8608 | 1.3863 | 4.4745 | 76.3% |
| 150 | 7.0365 | 3.6411 | 0.8713 | 2.7699 | 76.1% |
| 200 | 5.1426 | 2.6593 | 0.6385 | 2.0208 | 76.0% |
| 300 | 3.3691 | 1.7388 | 0.4183 | 1.3205 | 75.9% |
| 400 | 2.5134 | 1.2954 | 0.3117 | 0.9836 | 75.9% |
| 500 | 2.0065 | 1.0331 | 0.2487 | 0.7845 | 75.9% |
| 700 | 1.4313 | 0.7361 | 0.1772 | 0.5589 | 75.9% |

300 K in-plane 3.3691 vs expected 3.369 (+0.003 %, PASS); per-branch data: `meshfix_modes_Mn2In2Se5_m32.csv`; hdf5 MD5 `20486a376c1b9190c954c77264b51139` (38.4 MB, committed).
Inputs: FC3 `test/fc3_rotfix/mninse_fc3_rotfix/fc3_Mn2In2Se5_rotfix.hdf5` MD5 `449055fd3ea8f99ddc5b0bc7f4be444a`; FC2 `Mn2In2Se5/fc/fc2.hdf5` MD5 `b611f13939c205627a1ba7ed45559150`; structure `Mn2In2Se5/POSCAR_relaxed` MD5 `6cb9be6fa196e36bf7c3f5ace8ce5c2a`.

