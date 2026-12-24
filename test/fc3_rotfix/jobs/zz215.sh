#!/bin/bash
#SBATCH -J rotfix-z215
#SBATCH --partition=CPU-256C768GB
#SBATCH --qos=qos_cpu-256c768gb
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=12:00:00
#SBATCH --mem=192G
#SBATCH -o log/slurm-%x-%j.out
#SBATCH -e log/slurm-%x-%j.err
# Mn2In2Se5 kappa_zz mesh series 24^3 28^3 32^3, production standard:
# RTA, 300 K, natural isotopes ON, 4x4x1 FC2 + FC3, primitive_matrix="P",
# write_kappa=True.  The 32^3 in-plane RTA also gives the production 32^3 RTA
# value (old: 3.048 with isotopes on).
#   sbatch --export=ALL,FC3=old zz215.sh
set -u
FC3=${FC3:?old or new}
BASE=$HOME/work/fc3_rotfix_20261223
PY=$HOME/software/pybin/python3
IN=$BASE/in
export OMP_NUM_THREADS=64 OPENBLAS_NUM_THREADS=64 MKL_NUM_THREADS=64
cd "$BASE" || exit 1
mkdir -p log out
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} FC3=$FC3 $(date)"
for m in 24 28 32; do
  d="$BASE/out/zz_215_${FC3}/m$m"
  mkdir -p "$d"
  echo "=== mesh $m $(date)"
  ( cd "$d" && "$PY" -u "$BASE/scripts/run_rta.py" --material Mn2In2Se5 \
      --indir "$IN/Mn2In2Se5" --fc2 "$IN/Mn2In2Se5/fc2.hdf5" \
      --fc3 "$IN/Mn2In2Se5/fc3_$FC3.hdf5" --mesh $m $m $m --temps 300 \
      --isotope --write-kappa --out "$d" ) 2>&1 | tee -a "$d/run.log"
  echo "rc=$? $(date)"
done
echo "DONE $(date)"
