#!/bin/bash
#SBATCH -J rotfix-spin
#SBATCH --partition=CPU-256C768GB
#SBATCH --qos=qos_cpu-256c768gb
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=02:00:00
#SBATCH --mem=32G
#SBATCH -o log/slurm-%x-%j.out
#SBATCH -e log/slurm-%x-%j.err
# Mn2In2Se5 spin-disorder kappa_xx: kappa_extrinsic.py bases for PM, FM_ctl and
# prod FC2, 16x16x4, 12 production temperatures, with the old and the new FC3.
# Same command as the original R_xx_vs_T run (16x16x4, isotopes off by design).
set -u
BASE=$HOME/work/fc3_rotfix_20261223
PY=$HOME/software/pybin/python3
IN=$BASE/in/Mn2In2Se5
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
cd "$BASE" || exit 1
mkdir -p log out
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} $(date)"
TEMPS="30 60 90 100 120 150 200 300 400 500 600 700"
for fc3 in old new; do
  for s in prod FM_ctl PM; do
    case "$s" in
      prod)   fc2="$IN/fc2.hdf5" ;;
      FM_ctl) fc2="$IN/fc2_FM_ctl.hdf5" ;;
      PM)     fc2="$IN/fc2_PM.hdf5" ;;
    esac
    d="$BASE/out/spin/$fc3/$s"
    mkdir -p "$d"
    echo "=== $fc3 $s $(date)"
    ( cd "$d" && "$PY" -u "$BASE/scripts/kappa_extrinsic.py" bases \
        --disp-yaml "$IN/phono3py_disp.yaml" --fc2 "$fc2" \
        --fc3 "$IN/fc3_$fc3.hdf5" --mesh 16 16 4 --temps $TEMPS --out "$d" ) \
        2>&1 | tee "$d/run.log"
    echo "rc=$? $(date)"
  done
done
echo "DONE $(date)"
