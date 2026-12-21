#!/bin/bash
#SBATCH --partition=cpu192
#SBATCH --job-name=Mn2In2Se5_gsfe_t1_rigid
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=16
#SBATCH --output=queue.out
#SBATCH --error=queue-%j.err
#SBATCH --qos=regular
#SBATCH --time=1-00:00:00

cd $SLURM_SUBMIT_DIR
module purge
module load aocc/aocc-compiler-4.1.0 aocl/4.1.0 openmpi/4.1.5-aocc
ulimit -s unlimited
export OMPI_MCA_btl="self,vader,tcp"
export OMPI_MCA_pml=ob1
export OMPI_MCA_btl_vader_single_copy_mechanism=none
export OMPI_MCA_osc=pt2pt
echo "[$(date +%F_%T)] START Mn2In2Se5_gsfe_t1_rigid host=$(hostname)"
mpirun -np $SLURM_NTASKS /public/home/wangchao/software/vasp.6.4.3/bin/vasp_std > vasp.out 2>&1
rc=$?
echo "[$(date +%F_%T)] DONE Mn2In2Se5_gsfe_t1_rigid rc=$rc"
tail -2 OSZICAR 2>/dev/null
echo ALL_DONE
