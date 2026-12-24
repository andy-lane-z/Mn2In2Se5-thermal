#!/bin/bash
#SBATCH -J rotfix-inpl
#SBATCH --partition=cpu192-mem-64G
#SBATCH --qos=regular
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=12:00:00
#SBATCH --output=log/slurm-%x-%j.out
#SBATCH --error=log/slurm-%x-%j.err
# In-plane production run on jzzn (phono3py 3.24.0, the version of the production
# coherence term): 14^3 LBTE+Wigner for MnIn2Se4, 16^3 LBTE+Wigner for Mn2In2Se5.
# Same physics as kappa_run_14_wigner_lbte.py / lbte_wigner_m16.
#   sbatch --export=ALL,MAT=MnIn2Se4,FC3=old,CHUNK=a inplane_jzzn.sh
set -u
MAT=${MAT:?}
FC3=${FC3:?old or new}
CHUNK=${CHUNK:?a b or c}
BASE=$HOME/work/fc3_rotfix_jzzn
PY=$HOME/miniconda3/envs/atomate2_p_a/bin/python3
IN=$BASE/in
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-64} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-64} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-64}
cd "$BASE" || exit 1
mkdir -p log out
if [ -z "${TEMPS:-}" ]; then
  case "$CHUNK" in
    a) TEMPS="300" ;;
    b) TEMPS="30 60 100 150" ;;
    c) TEMPS="200 400 500 700" ;;
    *) echo "bad CHUNK"; exit 1 ;;
  esac
fi
case "$MAT" in
  MnIn2Se4)  MESH=14 ;;
  Mn2In2Se5) MESH=16 ;;
  *) echo "bad MAT"; exit 1 ;;
esac
OUT="$BASE/out/inplane_${MAT}_${FC3}_${CHUNK}"
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} MAT=$MAT FC3=$FC3 CHUNK=$CHUNK mesh=$MESH temps=$TEMPS $(date)"
"$PY" -u "$BASE/scripts/run_inplane.py" --material "$MAT" --indir "$IN/$MAT" \
    --fc2 "$IN/$MAT/fc2.hdf5" --fc3 "$IN/$MAT/fc3_$FC3.hdf5" \
    --mesh "$MESH" --temps $TEMPS --steps rta lbte coherence --variants SMM19 \
    --isotope --out "$OUT"
echo "DONE rc=$? $(date)"
