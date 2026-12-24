#!/bin/bash
#SBATCH -J rotfix-coh
#SBATCH --partition=cpu192-mem-64G
#SBATCH --qos=regular
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=02:00:00
#SBATCH --output=log/slurm-%x-%j.out
#SBATCH --error=log/slurm-%x-%j.err
# MnIn2Se4 Wigner-RTA coherence term (SMM19, phono3py 3.24.0, the production
# choice) at the 9 production temperatures: the "coherence" half of the
# production in-plane value; the LBTE half is computed on HanHai (phono3py 4.4.0,
# where the population terms agree between versions).
set -u
MAT=${MAT:?}
FC3=${FC3:?old or new}
BASE=$HOME/work/fc3_rotfix_jzzn
PY=$HOME/miniconda3/envs/atomate2_p_a/bin/python3
IN=$BASE/in
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-64} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-64} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-64}
cd "$BASE" || exit 1
mkdir -p log out
OUT="$BASE/out/coh_${MAT}_${FC3}"
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} MAT=$MAT FC3=$FC3 coherence 9 T $(date)"
"$PY" -u "$BASE/scripts/run_inplane.py" --material "$MAT" --indir "$IN/$MAT" \
    --fc2 "$IN/$MAT/fc2.hdf5" --fc3 "$IN/$MAT/fc3_$FC3.hdf5" \
    --mesh 14 --temps 30 60 100 150 200 300 400 500 700 --steps coherence --variants SMM19 \
    --isotope --out "$OUT"
echo "DONE rc=$? $(date)"
