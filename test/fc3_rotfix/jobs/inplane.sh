#!/bin/bash
#SBATCH -J rotfix-inpl
#SBATCH --partition=CPU-256C768GB
#SBATCH --qos=qos_cpu-256c768gb
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=24:00:00
#SBATCH --mem=128G
#SBATCH -o log/slurm-%x-%j.out
#SBATCH -e log/slurm-%x-%j.err
# In-plane production run: 14^3 LBTE + coherence for MnIn2Se4 (IBDB19),
# 16^3 LBTE + coherence for Mn2In2Se5 (IBDB19 and SMM19), in three temperature
# chunks (a: 300; b: 30 60 100 150; c: 200 400 500 700; union = the 9 production T)
# run_lbte_wigner.py T list.  Submit with:
#   sbatch --export=ALL,MAT=MnIn2Se4,FC3=old,CHUNK=a inplane.sh
set -u
MAT=${MAT:?}
FC3=${FC3:?old or new}
CHUNK=${CHUNK:?a b or c}
BASE=$HOME/work/fc3_rotfix_20261223
PY=$HOME/software/pybin/python3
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
  MnIn2Se4)  MESH=14; VARIANTS="IBDB19" ;;
  Mn2In2Se5) MESH=16; VARIANTS="IBDB19 SMM19" ;;
  *) echo "bad MAT"; exit 1 ;;
esac
OUT="$BASE/out/inplane_${MAT}_${FC3}_${CHUNK}"
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} MAT=$MAT FC3=$FC3 CHUNK=$CHUNK mesh=$MESH temps=$TEMPS $(date)"
"$PY" -u "$BASE/scripts/run_inplane.py" --material "$MAT" --indir "$IN/$MAT" \
    --fc2 "$IN/$MAT/fc2.hdf5" --fc3 "$IN/$MAT/fc3_$FC3.hdf5" \
    --mesh "$MESH" --temps $TEMPS --steps rta lbte coherence --variants $VARIANTS \
    --isotope --out "$OUT"
echo "DONE rc=$? $(date)"
