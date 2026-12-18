#!/bin/bash
#SBATCH -J kzz-b124
#SBATCH --partition=CPU-256C256GB
#SBATCH --qos=qos_cpu-256c256gb
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=04:00:00
#SBATCH --mem=200G
#SBATCH --exclusive
#SBATCH -o log/slurm-%x-%j.out
#SBATCH -e log/slurm-%x-%j.err
#SBATCH --exclude=anode107,anode116,anode118,anode132
set -u
BASE=$HOME/work/kappa_zz_order_20261218
PY=$HOME/software/pybin/python3
export OMP_NUM_THREADS=64 OPENBLAS_NUM_THREADS=64 MKL_NUM_THREADS=64
cd "$BASE" || exit 1
mkdir -p log out
echo "host=$(hostname) job=b124 $(date)"
for L in 0.01 0.02 0.05 0.1 0.2 0.5; do
  echo "=== L=$L $(date)"
  "$PY" -u scripts/run_kappa_job.py --material MnIn2Se4 \
    --fc2 "$BASE/in124/fc2.hdf5" --fc3 "$BASE/in124/fc3.hdf5" \
    --indir "$BASE/in124" --out "$BASE/out/b124_L$L" --boundary-mfp "$L" 2>&1 | tee -a log/b124_L$L.log
done
echo "DONE rc=$? $(date)"
