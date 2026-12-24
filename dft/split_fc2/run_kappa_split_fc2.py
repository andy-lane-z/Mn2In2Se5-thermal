#!/usr/bin/env python3
'''Run analysis/extrinsic/kappa_extrinsic.py bases (phono3py 4.4.0, A800 env mace) for the
split_fc2 kappa check and pull the bases back.

Sets (--dim 4 4 1, --mesh 16 16 4, temps 100 200 300 400 500 600):
  prod      production FC2 (Mn2In2Se5/fc/fc2.hdf5)          poscar = POSCAR_relaxed
  FM_ctl    dft/spin_disorder_fc2/results/fc2_FM_ctl.hdf5    poscar = POSCAR_relaxed
  fit_l0.5  <work>/results/fc2_l0.5.hdf5                     poscar = step-1 l0.5 (9-atom primitive)
  diff_l0.5 <work>/results/fc2_diff_l0.5.hdf5                poscar = step-1 l0.5 (9-atom primitive)

FC3 (user 2026-12-24: old and new each once):
  old  Mn2In2Se5/fc/fc3.hdf5                                  (未加转动约束)
  new  test/fc3_rotfix/mninse_fc3_rotfix/fc3_Mn2In2Se5_rotfix.hdf5  (rotfix)
-> 8 runs, output dirs run/<set>_<fc3>.

Usage: python run_kappa_split_fc2.py [--threads 4] [--only ...]
'''
import argparse, subprocess, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent.parent
A800 = "A800"; REMOTE_K = "work/split_fc2_kappa"
PY = "~/miniconda3/envs/mace/bin/python"
FC3_SRC = {"old": "Mn2In2Se5/fc/fc3.hdf5",
           "new": "test/fc3_rotfix/mninse_fc3_rotfix/fc3_Mn2In2Se5_rotfix.hdf5"}


def sh(cmd, timeout=1800, check=True):
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    if check and r.returncode != 0:
        print(r.stdout[-1500:]); print(r.stderr[-1500:]); raise SystemExit(f"command failed: {cmd[:3]}")
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", default=str(ROOT))
    ap.add_argument("--work", default=str(Path.home() / "work" / "split_fc2_run"))
    ap.add_argument("--kwork", default=str(Path.home() / "work" / "split_fc2_kappa"))
    ap.add_argument("--only", nargs="*", default=None,
                    help="subset of names like prod_old FM_ctl_new ...")
    ap.add_argument("--threads", default="4")
    a = ap.parse_args()
    repo, work, kwork = Path(a.repo).resolve(), Path(a.work), Path(a.kwork)
    sets = ["prod", "FM_ctl", "fit_l0.5", "diff_l0.5"]
    fc3s = ["old", "new"]
    jobs = [(s, f) for f in fc3s for s in sets]
    if a.only:
        jobs = [(s, f) for (s, f) in jobs if f"{s}_{f}" in a.only]
    # stage files locally
    fdir = kwork / "files"; fdir.mkdir(parents=True, exist_ok=True)
    sh(["cp", str(repo / "analysis" / "extrinsic" / "kappa_extrinsic.py"), str(kwork / "kappa_extrinsic.py")])
    for src, dst in [("dft/spin_disorder_fc2/results/fc2_FM_ctl.hdf5", "fc2_FM_ctl.hdf5"),
                     ("Mn2In2Se5/fc/fc2.hdf5", "fc2_prod.hdf5"),
                     ("Mn2In2Se5/POSCAR_relaxed", "POSCAR_relaxed")]:
        sh(["cp", str(repo / src), str(fdir / dst)])
    for fc3, src in FC3_SRC.items():
        sh(["cp", str(repo / src), str(fdir / f"fc3_{fc3}.hdf5")])
    s1 = Path.home() / "work" / "split_gamma_run"
    sh(["cp", str(s1 / "215_l0.5_FM" / "ref" / "POSCAR"), str(fdir / "POSCAR_l0.5")])
    for nm in ("fc2_l0.5.hdf5", "fc2_diff_l0.5.hdf5"):
        sh(["cp", str(work / "results" / nm), str(fdir / nm)])
    sh(["rsync", "-az", "-e", "ssh -o BatchMode=yes", str(kwork) + "/", f"{A800}:{REMOTE_K}/"])
    sh(["ssh", "-o", "BatchMode=yes", A800, f"mkdir -p ~/{REMOTE_K}/run"])
    fc2_of = {"prod": "fc2_prod.hdf5", "FM_ctl": "fc2_FM_ctl.hdf5",
              "fit_l0.5": "fc2_l0.5.hdf5", "diff_l0.5": "fc2_diff_l0.5.hdf5"}
    pos_of = {"prod": "POSCAR_relaxed", "FM_ctl": "POSCAR_relaxed",
              "fit_l0.5": "POSCAR_l0.5", "diff_l0.5": "POSCAR_l0.5"}
    cmds = []
    for s, fc3 in jobs:
        cmds.append(
            f"( cd ~/{REMOTE_K}/run && OMP_NUM_THREADS={a.threads} OPENBLAS_NUM_THREADS={a.threads} "
            f"MKL_NUM_THREADS={a.threads} "
            f"{PY} ../kappa_extrinsic.py bases --poscar ../files/{pos_of[s]} --dim 4 4 1 "
            f"--fc2 ../files/{fc2_of[s]} --fc3 ../files/fc3_{fc3}.hdf5 --mesh 16 16 4 "
            f"--temps 100 200 300 400 500 600 --out {s}_{fc3} > ~/{REMOTE_K}/run/{s}_{fc3}.log 2>&1 ) &")
        print(f"=== bases {s}_{fc3} ...", flush=True)
    remote = " ".join(cmds) + f" wait; echo ALL_BASES_DONE; tail -n 2 ~/{REMOTE_K}/run/*.log"
    r = sh(["ssh", "-o", "BatchMode=yes", A800, remote], timeout=3000)
    print(r.stdout[-3000:], flush=True)
    # pull bases back
    sh(["rsync", "-az", "-e", "ssh -o BatchMode=yes", "--include=*/", "--include=bases.npz",
        "--include=bases_meta.json", "--include=*.log", "--exclude=*",
        f"{A800}:{REMOTE_K}/run/", str(kwork / "run") + "/"])
    print("pulled bases to", kwork / "run")


if __name__ == "__main__":
    main()
