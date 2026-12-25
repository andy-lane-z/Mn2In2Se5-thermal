#!/bin/bash
# HanHai: ordered mesh-correction RTA, new (rotfix) FC3, isotopes on,
# T = 100 150 200 300 400 500 700 K; MnIn2Se4 on 30^3, Mn2In2Se5 on 32^3.
# Per-mode kappa is written (kappa-m<N>.hdf5); kappa_zz rest term and the
# per-branch data are extracted by test/fc3_rotfix/scripts/analyse_meshfix.py.
#   sbatch --export=ALL,MAT=MnIn2Se4 ordered_mesh.sh
#   sbatch --export=ALL,MAT=Mn2In2Se5 ordered_mesh.sh
#SBATCH -J orthmesh
#SBATCH --partition=CPU-256C256GB
#SBATCH --qos=qos_cpu-256c256gb
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=08:00:00
#SBATCH --mem=192G
#SBATCH -o log/slurm-%x-%j.out
#SBATCH -e log/slurm-%x-%j.err
set -u
: "${MAT:?set MAT=MnIn2Se4 or MAT=Mn2In2Se5}"
BASE=${REPO:-$HOME/work/vca_rotfix_20261225/repo}
PY=${PY:-$HOME/software/pybin/python3}
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-64} OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-64} MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-64}
FC3=new
TEMPS="100 150 200 300 400 500 700"
if [ "$MAT" = "MnIn2Se4" ]; then
  MESH=30; INDIR=$BASE/test/MnIn2Se4/fit
  FC2=$BASE/test/MnIn2Se4/fc2_442_phonon/fc2.hdf5
  FC3F=$BASE/test/fc3_rotfix/mninse_fc3_rotfix/fc3_MnIn2Se4_rotfix.hdf5
elif [ "$MAT" = "Mn2In2Se5" ]; then
  MESH=32; INDIR=$BASE/Mn2In2Se5/fc
  FC2=$BASE/Mn2In2Se5/fc/fc2.hdf5
  FC3F=$BASE/test/fc3_rotfix/mninse_fc3_rotfix/fc3_Mn2In2Se5_rotfix.hdf5
else
  echo "bad MAT"; exit 1
fi
OUT=$BASE/test/fc3_rotfix/results/ordered_mesh/run_${MAT}_${FC3}_m${MESH}
mkdir -p "$OUT" "$BASE/test/fc3_rotfix/results/ordered_mesh/log"
cd "$BASE" || exit 1
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} MAT=$MAT mesh=$MESH T=$TEMPS fc3=$FC3F $(date)"
"$PY" -u "$BASE/test/fc3_rotfix/scripts/run_rta.py" --material "$MAT" --indir "$INDIR" \
    --fc2 "$FC2" --fc3 "$FC3F" --mesh $MESH $MESH $MESH --temps $TEMPS \
    --isotope --write-kappa --out "$OUT" 2>&1 | tee "$OUT/run.log"
echo "DONE rc=${PIPESTATUS[0]} $(date)"
