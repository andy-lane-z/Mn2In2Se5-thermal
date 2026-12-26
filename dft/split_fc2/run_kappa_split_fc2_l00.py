#!/usr/bin/env python3
'''Run analysis/extrinsic/kappa_extrinsic.py bases (phono3py 4.4.0, A800 env mace) for the
split_fc2 l0.0 kappa check and pull the bases back.

Sets (--dim 4 4 1, --mesh 16 16 4, temps 100 200 300 400 500 600):
  FM_ctl     dft/spin_disorder_fc2/results/fc2_FM_ctl.hdf5    poscar = Mn2In2Se5/POSCAR_relaxed
  fit_l0.0   <work>/results/fc2_l0.0.hdf5                     poscar = l0.0 structure (step-1)
  diff_l0.0  <work>/results/fc2_diff_l0.0.hdf5                poscar = l0.0 structure (step-1)

FC3 (user 2026-12-25: rotational-constraint FC3 only):
  new  test/fc3_rotfix/mninse_fc3_rotfix/fc3_Mn2In2Se5_rotfix.hdf5  (MD5 449055fd3ea8f99ddc5b0bc7f4be444a)
-> 3 runs, output dirs run/<set>_new.  Remote work dir: A800:work/split_fc2_l00_kappa (new;
   the l0.5 kappa dir is not touched).

Usage: python run_kappa_split_fc2_l00.py [--threads 4] [--only FM_ctl_new fit_l0.0_new ...]
'''
import argparse, hashlib, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
A800 = "A800"
REMOTE_K = "work/split_fc2_l00_kappa"
PY = "~/miniconda3/envs/mace/bin/python"
FC3_MD5 = "449055fd3ea8f99ddc5b0bc7f4be444a"
L00_POSCAR_ARCHIVE = Path.home() / "archive/jzzn_20261223/split_gamma_run/215_l0.0_FM/ref/POSCAR"


def sh(cmd, timeout=1800, check=True):
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    if check and r.returncode != 0:
        print(r.stdout[-1500:]); print(r.stderr[-1500:]); raise SystemExit(f"command failed: {cmd[:3]}")
    return r


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", default=str(ROOT))
    ap.add_argument("--work", default=str(Path.home() / "work" / "split_fc2_l00_run"))
    ap.add_argument("--kwork", default=str(Path.home() / "work" / "split_fc2_l00_kappa"))
    ap.add_argument("--only", nargs="*", default=None,
                    help="subset of names like FM_ctl_new fit_l0.0_new diff_l0.0_new")
    ap.add_argument("--threads", default="4")
    ap.add_argument("--remote", default=REMOTE_K, help="remote work dir under A800 home")
    a = ap.parse_args()
    repo, work, kwork = Path(a.repo).resolve(), Path(a.work), Path(a.kwork)
    sets = ["FM_ctl", "fit_l0.0", "diff_l0.0"]
    jobs = [(s, "new") for s in sets]
    if a.only:
        jobs = [(s, f) for (s, f) in jobs if f"{s}_{f}" in a.only]
    # stage files locally
    fdir = kwork / "files"; fdir.mkdir(parents=True, exist_ok=True)
    sh(["cp", str(repo / "analysis" / "extrinsic" / "kappa_extrinsic.py"), str(kwork / "kappa_extrinsic.py")])
    srcs = [
        (repo / "dft/spin_disorder_fc2/results/fc2_FM_ctl.hdf5", "fc2_FM_ctl.hdf5"),
        (repo / "Mn2In2Se5/POSCAR_relaxed", "POSCAR_relaxed"),
        (repo / "test/fc3_rotfix/mninse_fc3_rotfix/fc3_Mn2In2Se5_rotfix.hdf5", "fc3_new.hdf5"),
        (L00_POSCAR_ARCHIVE, "POSCAR_l0.0"),
        (work / "results" / "fc2_l0.0.hdf5", "fc2_l0.0.hdf5"),
        (work / "results" / "fc2_diff_l0.0.hdf5", "fc2_diff_l0.0.hdf5"),
    ]
    for src, dst in srcs:
        if not src.is_file():
            raise SystemExit(f"missing {src}")
        sh(["cp", str(src), str(fdir / dst)])
    got = md5(fdir / "fc3_new.hdf5")
    if got != FC3_MD5:
        raise SystemExit(f"FC3 MD5 {got} != {FC3_MD5}; refusing to run")
    print("FC3 rotfix MD5 OK:", got, flush=True)
    for nm in ("fc2_l0.0.hdf5", "fc2_diff_l0.0.hdf5", "POSCAR_l0.0", "fc2_FM_ctl.hdf5"):
        print(f"  {nm}  {md5(fdir / nm)}", flush=True)
    sh(["rsync", "-az", "-e", "ssh -o BatchMode=yes", str(kwork) + "/", f"{A800}:{a.remote}/"])
    sh(["ssh", "-o", "BatchMode=yes", A800, f"mkdir -p ~/{a.remote}/run"])
    fc2_of = {"FM_ctl": "fc2_FM_ctl.hdf5", "fit_l0.0": "fc2_l0.0.hdf5", "diff_l0.0": "fc2_diff_l0.0.hdf5"}
    pos_of = {"FM_ctl": "POSCAR_relaxed", "fit_l0.0": "POSCAR_l0.0", "diff_l0.0": "POSCAR_l0.0"}
    cmds = []
    for s, fc3 in jobs:
        cmds.append(
            f"( cd ~/{a.remote}/run && OMP_NUM_THREADS={a.threads} OPENBLAS_NUM_THREADS={a.threads} "
            f"MKL_NUM_THREADS={a.threads} "
            f"{PY} ../kappa_extrinsic.py bases --poscar ../files/{pos_of[s]} --dim 4 4 1 "
            f"--fc2 ../files/{fc2_of[s]} --fc3 ../files/fc3_{fc3}.hdf5 --mesh 16 16 4 "
            f"--temps 100 200 300 400 500 600 --out {s}_{fc3} > ~/{a.remote}/run/{s}_{fc3}.log 2>&1 ) &")
        print(f"=== bases {s}_{fc3} ...", flush=True)
    remote = " ".join(cmds) + f" wait; echo ALL_BASES_DONE; tail -n 2 ~/{a.remote}/run/*.log"
    r = sh(["ssh", "-o", "BatchMode=yes", A800, remote], timeout=3000)
    print(r.stdout[-3000:], flush=True)
    sh(["rsync", "-az", "-e", "ssh -o BatchMode=yes", "--include=*/", "--include=bases.npz",
        "--include=bases_meta.json", "--include=*.log", "--exclude=*",
        f"{A800}:{a.remote}/run/", str(kwork / "run") + "/"])
    print("pulled bases to", kwork / "run")


if __name__ == "__main__":
    main()
