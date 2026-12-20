#!/bin/bash
#SBATCH --partition=CPU-256C256GB
#SBATCH --qos=qos_cpu-256c256gb
#SBATCH --job-name=Mn2In2Se5_R_static
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --time=24:00:00
#SBATCH --output=queue.out
#SBATCH --error=queue-%j.err

BASE=$HOME/work/stacking_fault
VASP=$HOME/software/taskflow/vasp.6.4.3-optcell/bin/vasp_std
source /etc/profile 2>/dev/null || true
module purge
module load AMD/aocc-compiler-5.0.0_module AMD/aocl-linux-aocc-5.0.0_module hpcx-v2.24.1/ompi-aocc
ulimit -s unlimited
export OMP_NUM_THREADS=1
cd $BASE/task1/Mn2In2Se5_R_static
echo "[$(date +%F_%T)] START Mn2In2Se5_R_static host=$(hostname)"
mpirun -np $SLURM_NTASKS $VASP > vasp.out 2>&1
rc=$?
echo "[$(date +%F_%T)] DONE Mn2In2Se5_R_static rc=$rc"
tail -2 OSZICAR 2>/dev/null
echo ALL_DONE
