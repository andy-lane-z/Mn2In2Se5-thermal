#!/usr/bin/env python3
'''Run analysis/extrinsic/kappa_extrinsic.py bases (phono3py 4.4.0, A800 env mace) for the
split_fc2 kappa check and pull the bases back.

Sets (--dim 4 4 1, --mesh 16 16 4, fc3 = Mn2In2Se5/fc/fc3.hdf5, temps 100..600):
  prod      production FC2 (Mn2In2Se5/fc/fc2.hdf5)          poscar = POSCAR_relaxed
  FM_ctl    dft/spin_disorder_fc2/results/fc2_FM_ctl.hdf5    poscar = POSCAR_relaxed
  fit_l0.0  <work>/results/fc2_l0.0.hdf5                     poscar = step-1 l0.0
  fit_l0.5  <work>/results/fc2_l0.5.hdf5                     poscar = step-1 l0.5
  diff_l0.0 <work>/results/fc2_diff_l0.0.hdf5                poscar = step-1 l0.0
  diff_l0.5 <work>/results/fc2_diff_l0.5.hdf5                poscar = step-1 l0.5
'''
import argparse, subprocess, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent.parent
A800 = "A800"; REMOTE_K = "work/split_fc2_kappa"
PY = "~/miniconda3/envs/mace/bin/python"


def sh(cmd, timeout=1200, check=True):
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    if check and r.returncode != 0:
        print(r.stdout[-1500:]); print(r.stderr[-1500:]); raise SystemExit(f"command failed: {cmd[:3]}")
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", default=str(ROOT))
    ap.add_argument("--work", default=str(Path.home() / "work" / "split_fc2_run"))
    ap.add_argument("--kwork", default=str(Path.home() / "work" / "split_fc2_kappa"))
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--threads", default="8")
    a = ap.parse_args()
    repo, work, kwork = Path(a.repo).resolve(), Path(a.work), Path(a.kwork)
    sets = ["prod", "FM_ctl", "fit_l0.5", "diff_l0.5"]     # lambda=0 cancelled 2026-12-23
    if a.only:
        sets = a.only
    # stage files locally
    f = kwork / "files"; f.mkdir(parents=True, exist_ok=True)
    for src in ["analysis/extrinsic/kappa_extrinsic.py"]:
        sh(["cp", str(repo / src), str(kwork / "kappa_extrinsic.py")])
    for src, dst in [("dft/spin_disorder_fc2/results/fc2_FM_ctl.hdf5", "fc2_FM_ctl.hdf5"),
                     ("Mn2In2Se5/fc/fc2.hdf5", "fc2_prod.hdf5"),
                     ("Mn2In2Se5/fc/fc3.hdf5", "fc3.hdf5"),
                     ("Mn2In2Se5/POSCAR_relaxed", "POSCAR_relaxed")]:
        sh(["cp", str(repo / src), str(f / dst)])
    s1 = Path.home() / "work" / "split_gamma_run"
    for s in ("l0.0", "l0.5"):
        sh(["cp", str(s1 / f"215_{s}_FM" / "ref" / "POSCAR"), str(f / f"POSCAR_{s}")])
    for s in ("l0.0", "l0.5"):
        for nm in (f"fc2_{s}.hdf5", f"fc2_diff_{s}.hdf5"):
            src = work / "results" / nm
            if any(x.endswith(s) for x in sets) and src.exists():
                sh(["cp", str(src), str(f / nm)])
    sh(["rsync", "-az", "-e", "ssh -o BatchMode=yes", str(kwork) + "/", f"{A800}:{REMOTE_K}/"])
    sh(["ssh", "-o", "BatchMode=yes", A800, f"mkdir -p ~/{REMOTE_K}/run"])
    fc2_of = {"prod": "fc2_prod.hdf5", "FM_ctl": "fc2_FM_ctl.hdf5",
              "fit_l0.0": "fc2_l0.0.hdf5", "fit_l0.5": "fc2_l0.5.hdf5",
              "diff_l0.0": "fc2_diff_l0.0.hdf5", "diff_l0.5": "fc2_diff_l0.5.hdf5"}
    pos_of = {"prod": "POSCAR_relaxed", "FM_ctl": "POSCAR_relaxed",
              "fit_l0.0": "POSCAR_l0.0", "fit_l0.5": "POSCAR_l0.5",
              "diff_l0.0": "POSCAR_l0.0", "diff_l0.5": "POSCAR_l0.5"}
    for s in sets:
        cmd = (f"cd ~/{REMOTE_K}/run && OMP_NUM_THREADS={a.threads} {PY} ../kappa_extrinsic.py bases "
               f"--poscar ../files/{pos_of[s]} --dim 4 4 1 --fc2 ../files/{fc2_of[s]} --fc3 ../files/fc3.hdf5 "
               f"--mesh 16 16 4 --temps 100 200 300 400 500 600 --out {s}")
        print(f"=== bases {s} ...", flush=True)
        r = sh(["ssh", "-o", "BatchMode=yes", A800, cmd], timeout=3600)
        print(r.stdout[-800:], flush=True)
    # pull bases back
    sh(["rsync", "-az", "-e", "ssh -o BatchMode=yes", "--include=*/", "--include=bases.npz",
        "--include=bases_meta.json", "--exclude=*", f"{A800}:{REMOTE_K}/run/", str(kwork / "run") + "/"])
    print("pulled bases to", kwork / "run")


if __name__ == "__main__":
    main()
