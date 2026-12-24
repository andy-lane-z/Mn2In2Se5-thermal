#!/bin/bash
# A800 copy of test/figures/kappa_vs_T/jobs_lbte_wigner/submit.sh (CPU-only job on the
# a800 partition, QoS normal; 4.4.0 in ~/miniconda3/envs/mace). Same env vars:
# MAT, CASE, FC3 (old|new, default new), MESH, X, TEMPS, STEPS, WRITE_KAPPA.
# Output goes to $REPO/test/fc3_rotfix/results/vca/run_<MAT>_<CASE>_<FC3>[_..]
#   sbatch --export=ALL,MAT=MnIn2Se5,CASE=vca,FC3=old,MESH=20,STEPS=rta,TEMPS=300 submit_vca_a800.sh
#SBATCH -J lbtewig
#SBATCH --partition=a800
#SBATCH --qos=normal
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=12:00:00
#SBATCH --mem=150G
#SBATCH -o slurm-%x-%j.out
#SBATCH -e slurm-%x-%j.err
set -u
: "${MAT:?set MAT=MnIn2Se4 or MAT=Mn2In2Se5}"
: "${CASE:?set CASE=ordered or CASE=vca}"
FC3=${FC3:-new}
REPO=${REPO:-$HOME/work/vca_rotfix_20261225/repo}
PY=${PY:-$HOME/miniconda3/envs/mace/bin/python}
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-64} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-64} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-64}
DRV=$REPO/test/figures/kappa_vs_T/jobs_lbte_wigner/run_lbte_wigner.py
TAG=${MESH:+_m$MESH}${X:+_x$X}${STEPS:+_$(echo "$STEPS" | tr ' ' '-')}${TEMPS:+_T$(echo "$TEMPS" | tr ' ' '-')}
WD=$REPO/test/fc3_rotfix/results/vca/run_${MAT}_${CASE}_${FC3}${TAG}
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
