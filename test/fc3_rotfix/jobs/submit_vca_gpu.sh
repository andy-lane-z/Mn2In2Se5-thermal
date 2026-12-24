#!/bin/bash
# HanHai GPU-8A100 partition, CPU-only job (no GPU requested) for the long VCA runs when
# the 256-node partitions are congested. 4.4.0 in ~/software/pybin/python3.
# Same env vars as test/figures/kappa_vs_T/jobs_lbte_wigner/submit.sh:
# MAT, CASE, FC3, MESH, X, TEMPS, STEPS, WRITE_KAPPA; REPO default ~/work/vca_rotfix_20261225/repo.
# Output: $REPO/test/fc3_rotfix/results/vca/run_<MAT>_<CASE>_<FC3>[_..]
#   sbatch --export=ALL,MAT=MnIn2Se4,CASE=vca,FC3=new,MESH=14,STEPS="rta lbte",TEMPS="300 400 500 700" submit_vca_gpu.sh
#SBATCH -J lbtewig
#SBATCH --partition=GPU-8A100
#SBATCH --qos=gpu_8a100
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --time=12:00:00
#SBATCH --mem=100G
#SBATCH -o slurm-%x-%j.out
#SBATCH -e slurm-%x-%j.err
set -u
: "${MAT:?set MAT=MnIn2Se4 or MAT=Mn2In2Se5}"
: "${CASE:?set CASE=ordered or CASE=vca}"
FC3=${FC3:-new}
REPO=${REPO:-$HOME/work/vca_rotfix_20261225/repo}
PY=${PY:-$HOME/software/pybin/python3}
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-40} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-40} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-40}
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
