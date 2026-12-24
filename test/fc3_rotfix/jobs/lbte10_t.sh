#!/bin/bash
#SBATCH -J rotfix-lbte10t
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=02:00:00
#SBATCH --mem=32G
#SBATCH -o log/slurm-%x-%j.out
#SBATCH -e log/slurm-%x-%j.err
# Mn2In2Se5 LBTE/RTA ratio at 10^3 (isotopes off, 4.4.0) at temperature TEMPS (fallback for missing T).
set -u
FC3=${FC3:?old or new}
T=${TEMPS:?temperature}
BASE=$HOME/work/fc3_rotfix_20261223
PY=$HOME/software/pybin/python3
IN=$BASE/in
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-64} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-64} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-64}
cd "$BASE" || exit 1
mkdir -p log out
OUT="$BASE/out/inplane_Mn2In2Se5_${FC3}_m10_t${T}"
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} FC3=$FC3 mesh=10 T=$T $(date)"
"$PY" -u "$BASE/scripts/run_inplane.py" --material Mn2In2Se5 --indir "$IN/Mn2In2Se5" \
    --fc2 "$IN/Mn2In2Se5/fc2.hdf5" --fc3 "$IN/Mn2In2Se5/fc3_$FC3.hdf5" \
    --mesh 10 --temps "$T" --steps rta lbte --variants IBDB19 --no-isotope --out "$OUT"
echo "DONE rc=$? $(date)"
