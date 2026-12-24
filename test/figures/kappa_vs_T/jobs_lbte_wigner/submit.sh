#!/bin/bash
# HanHai: RTA + LBTE + Wigner coherence for one material, one case, one set of temperatures.
#   sbatch --export=ALL,MAT=MnIn2Se4,CASE=vca,FC3=new,MESH=14,STEPS="rta lbte",TEMPS="300 400 500 700" submit.sh
#   sbatch --export=ALL,MAT=Mn2In2Se5,CASE=vca,FC3=old,MESH=20,STEPS=rta,TEMPS=300 submit.sh
# Optional: FC3 (old|new, default new = rotfix), MESH (default 14 / 16 from the driver),
#           STEPS (default "rta lbte coherence"), X (VCA antisite fraction),
#           WRITE_KAPPA=1 (RTA step also writes the per-mode hdf5).
# Output goes to $REPO/test/fc3_rotfix/results/vca/run_<MAT>_<CASE>_<FC3>[_m..][_steps][_T..];
# the old run_*_vca* directories are NOT touched.
# LBTE keeps the collision matrix of ALL requested temperatures in memory at once:
#   MnIn2Se4 14^3 ~2.6 GB per T, Mn2In2Se5 16^3 ~9.1 GB per T (x2 for the solver);
#   run time is ~linear in the number of T (124 14^3 ~8.2 h for 9 T, 215 12^3 ~4.8 h),
#   so LBTE is split into 300-700 K and 30-200 K batches (8 h wall limit).
#SBATCH -J lbtewig
#SBATCH --partition=CPU-256C256GB
#SBATCH --qos=qos_cpu-256c256gb
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=08:00:00
#SBATCH --mem=230G
#SBATCH --exclusive
#SBATCH -o slurm-%x-%j.out
#SBATCH --exclude=anode107,anode116,anode118,anode132
set -u
: "${MAT:?set MAT=MnIn2Se4 or MAT=Mn2In2Se5}"
: "${CASE:?set CASE=ordered or CASE=vca}"
FC3=${FC3:-new}
REPO=${REPO:-$HOME/work/vca_rotfix_20261225/repo}
PY=${PY:-$HOME/software/pybin/python3}
export OMP_NUM_THREADS=64 OPENBLAS_NUM_THREADS=64 MKL_NUM_THREADS=64
TAG=${MESH:+_m$MESH}${X:+_x$X}${STEPS:+_$(echo "$STEPS" | tr ' ' '-')}${TEMPS:+_T$(echo "$TEMPS" | tr ' ' '-')}
DRV=$REPO/test/figures/kappa_vs_T/jobs_lbte_wigner/run_lbte_wigner.py
WD=$REPO/test/fc3_rotfix/results/vca/run_${MAT}_${CASE}_${FC3}${TAG}   # one directory per job
mkdir -p "$WD" && cd "$WD" || exit 1
ARGS=(--material "$MAT" --cases "$CASE" --fc3 "$FC3")
[ -n "${MESH:-}" ]  && ARGS+=(--mesh "$MESH")
[ -n "${X:-}" ]     && ARGS+=(--x "$X")
[ -n "${TEMPS:-}" ] && ARGS+=(--temps $TEMPS)
[ -n "${STEPS:-}" ] && ARGS+=(--steps $STEPS)
[ -n "${WRITE_KAPPA:-}" ] && ARGS+=(--write-kappa)
echo "host=$(hostname) MAT=$MAT CASE=$CASE FC3=$FC3 ${ARGS[*]}"
"$PY" -c "import phono3py; print('phono3py', phono3py.__version__)"
/usr/bin/time -v "$PY" -u "$DRV" "${ARGS[@]}" 2>&1 | tee run.log
echo "DONE rc=${PIPESTATUS[0]}"
