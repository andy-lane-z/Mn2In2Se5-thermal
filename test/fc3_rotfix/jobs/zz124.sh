#!/bin/bash
#SBATCH -J rotfix-z124
#SBATCH --partition=CPU-256C768GB
#SBATCH --qos=qos_cpu-256c768gb
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=12:00:00
#SBATCH --mem=192G
#SBATCH -o log/slurm-%x-%j.out
#SBATCH -e log/slurm-%x-%j.err
# MnIn2Se4 kappa_zz mesh series 14^3 18^3 24^3 30^3, production settings:
# RTA, 300 K, natural isotopes ON, 4x4x2 FC2 + 4x4x1 FC3, write_kappa=True.
#   sbatch --export=ALL,FC3=old zz124.sh
set -u
FC3=${FC3:?old or new}
BASE=$HOME/work/fc3_rotfix_20261223
PY=$HOME/software/pybin/python3
IN=$BASE/in
export OMP_NUM_THREADS=64 OPENBLAS_NUM_THREADS=64 MKL_NUM_THREADS=64
cd "$BASE" || exit 1
mkdir -p log out
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} FC3=$FC3 $(date)"
for m in 14 18 24 30; do
  d="$BASE/out/zz_124_${FC3}/m$m"
  mkdir -p "$d"
  echo "=== mesh $m $(date)"
  ( cd "$d" && "$PY" -u "$BASE/scripts/run_rta.py" --material MnIn2Se4 \
      --indir "$IN/MnIn2Se4" --fc2 "$IN/MnIn2Se4/fc2.hdf5" \
      --fc3 "$IN/MnIn2Se4/fc3_$FC3.hdf5" --mesh $m $m $m --temps 300 \
      --isotope --write-kappa --out "$d" ) 2>&1 | tee -a "$d/run.log"
  echo "rc=$? $(date)"
done
echo "DONE $(date)"
