#!/bin/bash
#SBATCH -J rotfix-gate
#SBATCH --partition=CPU-256C768GB
#SBATCH --qos=qos_cpu-256c768gb
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=00:30:00
#SBATCH --mem=32G
#SBATCH -o log/slurm-%x-%j.out
#SBATCH -e log/slurm-%x-%j.err
# Gate runs (300 K, RTA, natural isotopes, in-plane):
#   MnIn2Se4  7x7x7   : old 2.956, new 3.65
#   Mn2In2Se5 8x8x2   : old 2.868, new 3.093
# Expected values from the rotfix package (说明.html, coarse grid A).
set -u
BASE=$HOME/work/fc3_rotfix_20261223
PY=$HOME/software/pybin/python3
IN=$BASE/in
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=16 MKL_NUM_THREADS=16
cd "$BASE" || exit 1
mkdir -p log out
echo "host=$(hostname) job=${SLURM_JOB_ID:-none} $(date)"
run() {
  echo "=== $1 $2 ==="
  "$PY" -u "$BASE/scripts/run_rta.py" --material "$2" --indir "$IN/$2" \
      --fc2 "$IN/$2/fc2.hdf5" --fc3 "$IN/$2/fc3_$1.hdf5" \
      --mesh $3 --temps 300 --isotope --out "$BASE/out/gate_$2_$1"
  echo "rc=$?"
}
run old MnIn2Se4 "7 7 7"
run new MnIn2Se4 "7 7 7"
run old Mn2In2Se5 "8 8 2"
run new Mn2In2Se5 "8 8 2"
echo "GATE DONE $(date)"
