#!/bin/bash
#SBATCH -J rotfix-coh215t
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=04:00:00
#SBATCH --mem=32G
#SBATCH -o log/slurm-%x-%j.out
#SBATCH -e log/slurm-%x-%j.err
# Wigner coherence only (4.4.0, IBDB19 + SMM19, 16^3, isotopes on) at temperature TEMPS.
set -u
FC3=${FC3:?old or new}
T=${TEMPS:?temperature}
BASE=$HOME/work/fc3_rotfix_20261223
PY=$HOME/software/pybin/python3
IN=$BASE/in
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-32} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-32} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-32}
cd "$BASE" || exit 1
mkdir -p log out
OUT="$BASE/out/coh215_${FC3}_${T}"
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} FC3=$FC3 T=$T $(date)"
"$PY" -u "$BASE/scripts/run_inplane.py" --material Mn2In2Se5 --indir "$IN/Mn2In2Se5" \
    --fc2 "$IN/Mn2In2Se5/fc2.hdf5" --fc3 "$IN/Mn2In2Se5/fc3_$FC3.hdf5" \
    --mesh 16 --temps "$T" --steps coherence --variants IBDB19 SMM19 \
    --isotope --out "$OUT"
echo "DONE rc=$? $(date)"
