#!/bin/bash
#SBATCH -J rotfix-z215m
#SBATCH --partition=CPU-256C768GB
#SBATCH --qos=qos_cpu-256c768gb
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=05:00:00
#SBATCH --mem=160G
#SBATCH -o log/slurm-%x-%j.out
#SBATCH -e log/slurm-%x-%j.err
# One isotropic mesh of the Mn2In2Se5 kappa_zz series (24, 28 or 32), RTA,
# 300 K, natural isotopes ON, primitive_matrix="P", write_kappa=True.
#   sbatch --export=ALL,FC3=old,M=24 --time=02:00:00 --mem=96G jobs/zz215_one.sh
set -u
FC3=${FC3:?old or new}
M=${M:?24 28 or 32}
BASE=$HOME/work/fc3_rotfix_20261223
PY=$HOME/software/pybin/python3
IN=$BASE/in/Mn2In2Se5
export OMP_NUM_THREADS=64 OPENBLAS_NUM_THREADS=64 MKL_NUM_THREADS=64
cd "$BASE" || exit 1
mkdir -p log out
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} FC3=$FC3 M=$M $(date)"
d="$BASE/out/zz_215_${FC3}/m$M"
mkdir -p "$d"
( cd "$d" && "$PY" -u "$BASE/scripts/run_rta.py" --material Mn2In2Se5 \
    --indir "$IN" --fc2 "$IN/fc2.hdf5" --fc3 "$IN/fc3_$FC3.hdf5" \
    --mesh $M $M $M --temps 300 --isotope --write-kappa --out "$d" ) \
    2>&1 | tee -a "$d/run.log"
echo "DONE rc=$? $(date)"
