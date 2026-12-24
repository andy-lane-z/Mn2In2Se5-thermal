# Archive of the six cluster directories (pulled, verified, backed up, then deleted on the clusters)

Date: 2026-12-24 (CST 17:30–17:50). All six directories were pulled from the clusters to the local
archive, MD5-verified locally, copied (non-WAVECAR) to a second disk and MD5-verified there, and only
then deleted on the clusters — one at a time, each with realpath / hostname / job / symlink checks.
No other directory was deleted.

## 1. What was archived and deleted

Local archive root: `~/archive/` (same filesystem as the home directory, /dev/sdd).
Second backup root: `/mnt/e/tf_data/work_AutoZT/archive/` (E: drive, 1.9 TB; non-WAVECAR files only).
Remote paths are the exact paths deleted (all on the login node / mgt; `hostname` checked before each rm).

| # | cluster | deleted remote path | local archive | files | bytes | local MD5-c | WAVECAR (n / B) | non-WAVECAR (n / B) | backup MD5-c | deleted (CST) |
|---|---|---|---|---:|---:|---|---:|---:|---|---|
| 1 | jzzn | `/public/home/wangchao/work/spin_disorder_fc2_run` | `~/archive/jzzn_20261223/spin_disorder_fc2_run` | 811 | 91,566,263,849 | 811 OK / 0 FAIL | 11 / 77,756,096,448 | 800 / 13,810,167,401 | 800 OK / 0 FAIL | 17:48:22–24 |
| 2 | jzzn | `/public/home/wangchao/work/spin_phonon_gamma_run` | `~/archive/jzzn_20261223/spin_phonon_gamma_run` | 2048 | 2,373,949,072 | 2048 OK / 0 FAIL | 5 / 520,028,928 | 2043 / 1,853,920,144 | 2043 OK / 0 FAIL | 17:48:30–32 |
| 3 | jzzn | `/public/home/wangchao/work/split_gamma_run` | `~/archive/jzzn_20261223/split_gamma_run` | 6318 | 6,473,750,013 | 6318 OK / 0 FAIL | 7 / 1,545,778,656 | 6311 / 4,927,971,357 | 6311 OK / 0 FAIL | 17:48:37–52 |
| 4 | jzzn | `/public/home/wangchao/work/stacking_fault` | `~/archive/jzzn_20261223/stacking_fault` | 1502 | 37,655,591,178 | 1502 OK / 0 FAIL | 70 / 37,163,135,072 | 1432 / 492,456,106 | 1432 OK / 0 FAIL | 17:48:56–17:49:06 |
| 5 | jzzn | `/public/home/wangchao/work/split_fc2_run` | `~/archive/jzzn_20261224/split_fc2_run` | 236 | 11,296,745,737 | 236 OK / 0 FAIL | 1 / 7,695,114,048 | 235 / 3,601,631,689 | 235 OK / 0 FAIL | 17:49:14–16 |
| 6 | A800 | `/fs0/home/wangcch/work/split_fc2_kappa` | `~/archive/A800_20261224/split_fc2_kappa` | 56 | 82,810,868 | 56 OK / 0 FAIL | 0 | 56 / 82,810,868 | 56 OK / 0 FAIL | 17:44:28 |
| | | **total** | | **10,971** | **149,449,110,717** | **10,971 OK / 0 FAIL** | 94 / 124,680,153,152 | 10,877 / 24,768,957,565 | **10,877 OK / 0 FAIL** | |

Freed space: jzzn 149,366,299,849 B (139.1 GiB; `du -sh` ≈ 86G+2.3G+6.1G+36G+11G ≈ 141 GiB);
A800 82,810,868 B (79 MiB, `du` 80M).

Notes:
- WAVECARs are **not** in the second backup (per instruction "除 WAVECAR 以外的文件"); they exist only in
  the local archive `~/archive/` (94 files, 124.68 GB).
- Directory 6: `realpath /fs0/home/wangcch/work/split_fc2_kappa` = `/fs0/home/wangcch/work/split_fc2_kappa`.
- The local working copies `~/work/split_fc2_run` and `~/work/split_fc2_kappa` were not touched.
- Symlinks: the only symlink inside the six trees is `spin_disorder_fc2_run/AFM_v643/ref -> ../AFM/ref`
  (internal; target `AFM/ref` is archived, and it is preserved in the local archive). No symlink elsewhere on
  jzzn/A800 pointed into any of the six directories; no external symlink target exists.
- Archive metadata (manifests, stats, verify logs, backup logs) is in
  `~/archive/jzzn_20261223/_meta/`, `~/archive/jzzn_20261224/_meta/`, `~/archive/A800_20261224/_meta/`.
  The MD5 lists are committed here under `md5/` (the `.md5` files contain `hash  relpath` only — no
  POTCAR/OUTCAR/WAVECAR content is committed; `md5sum -c` from the directory root reproduces the check).

## 2. How it was pulled and verified

1. Local free space checked first: / 621 GiB free (need ~96 GB), E: 337 GiB free (need ~25 GB non-WAVECAR).
2. Fresh manifest + MD5 generated **on the cluster** for each directory
   (`find . -type f -printf '%P\t%s\n'`, `find . -type f -exec md5sum {} +`, symlink list, stats);
   for the four 2026-12-23 directories the existing `_meta` manifests were regenerated the same way.
3. Pulled with `rsync -a --partial` (no `--delete`, no `--remove-source-files`) into `~/archive/<day>/<dir>/`
   (including `split_fc2_run/l0.0/` and all WAVECARs). `split_fc2_kappa` also pulled with `rsync -a --partial`.
   A stray partial rsync temp file (`spin_disorder_fc2_run/PM08/ref/.WAVECAR.*`, 5.4 GB) was moved out
   before the check (the final tree matches the cluster manifest exactly: 811 files / 91,566,263,849 B).
4. Local verification: `md5sum -c` against the cluster MD5 list (8 parallel chunks), file count and total
   bytes compared with the cluster stats — all equal (table above).
5. Second backup: all non-WAVECAR files copied with `rsync -a --exclude=WAVECAR` (8 parallel chunks) to
   `/mnt/e/tf_data/work_AutoZT/archive/<day>/<dir>/`, then `md5sum -c` against the non-WAVECAR MD5 list —
   all equal (10,877 OK / 0 FAIL). The E: copy of `spin_phonon_gamma_run` was made first and re-verified
   the same way.
6. Availability tests (read-only from the local archive; outputs written to a new temp dir
   `~/work/archive_verify_20261224/`; report in `archive/availability_report.json`):
   - **Refit**: 9 archived `split_fc2_run/l0.5` OUTCARs + `displacements.json` were copied to the temp dir
     and `dft/split_fc2/analyse_split_fc2.py --step1-work ~/archive/jzzn_20261223/split_gamma_run --sets l0.5`
     was rerun (rc=0, problems=[]; residual 1.84 %, Eg 1.6524 THz, Eu 2.7407 THz, lowest optical 0.6700 THz).
     The refitted FC2 and diff FC2 were compared element-wise with the committed
     `dft/split_fc2/results/fc2_l0.5.hdf5` and `fc2_diff_l0.5.hdf5`: **max |Δ| = 0.0 eV/Å²** (≤ 1e-6).
   - **κ**: the 8 archived `bases.npz` (`A800_20261224/split_fc2_kappa/run/<set>_<fc3>/`) were re-summarised
     with `dft/split_fc2/kappa_split_fc2.py`; the 300 K κ_xx and κ_zz of all 8 set/FC3 pairs equal the
     committed `dft/split_fc2/results/kappa_split_fc2.json` (16/16 equal, e.g. prod old 3.0105/0.8409,
     FM_ctl new 3.2554/1.3114, fit_l0.5 new 4.6948/1.5865).
7. Before each deletion: `hostname` (jzzn = login01, A800 = mgt), `realpath` = exact target and
   `stat -c %F` = directory (not a symlink), no queued/running job or process used the directory, no
   symlink elsewhere pointed into it. Deleted one at a time with the literal full path
   (`rm -rf /public/home/wangchao/work/<dir>`, no wildcard, no variable), then listed `~/work/` on that
   cluster and checked the running jobs (HanHai 215 κ(T) jobs and the A800 mgt job kept running).
   A800 directory 6 was deleted first (17:44:28), then the five jzzn directories
   (17:48:22–17:49:16); all six archives, backups and tests were complete before any deletion.
8. Job/cross-check state at archive time: HanHai 215 κ(T) bonus jobs still running (14/16 running,
   rotation ongoing); A800 mgt copy of the 215 16³ LBTE still running; jzzn only other sessions' jobs.

## 3. D: drive note (second backup)

The second backup was first written to D: (`/mnt/d/tf_data/archive_20261224/`, 9.1 TB) and verified for
five directories (`spin_disorder_fc2_run` 800 OK, `spin_phonon_gamma_run` 2043 OK, `split_gamma_run`
6311 OK, `stacking_fault` 1432 OK, `A800 split_fc2_kappa` 56 OK). During the `split_fc2_run` copy the
D: volume disappeared from WSL (`/mnt/d: No such device`; `mount` needs root and is unavailable), so the
D: copies are **not** counted. All six non-WAVECAR backups were therefore rewritten to E:
(`/mnt/e/tf_data/work_AutoZT/archive/`, the archive-backup location) with 8 parallel rsync chunks and
verified there (table above). If D: comes back, the old copies are at `/mnt/d/tf_data/archive_20261224/`
and `/mnt/d/tf_data/_archtest/` (a test copy); they are redundant.

## 4. Files in this directory

- `README.md` — this file (locations, counts, checks, deletion record).
- `md5/` — the cluster-generated MD5 lists that were verified locally and against the E: backup:
  `jzzn_20261223_spin_disorder_fc2_run.md5`, `jzzn_20261223_spin_phonon_gamma_run.md5`,
  `jzzn_20261223_split_gamma_run.md5`, `jzzn_20261223_stacking_fault.md5`,
  `jzzn_20261224_split_fc2_run.md5`, `A800_20261224_split_fc2_kappa.md5`.
- `availability_report.json` — the refit + κ availability test report.
- `archive_summary.json` — machine-readable per-directory counts/sizes/check results.
