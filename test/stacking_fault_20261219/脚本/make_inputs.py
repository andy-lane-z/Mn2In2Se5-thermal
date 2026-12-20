#!/usr/bin/env python3
'''生成 VASP 输入 (任务一 R/P 能量 + 任务二 GSFE 曲线), 设置与力常数/原弛豫一致:
  PBE+U (Mn U_eff=4 eV, Dudarev), IVDW=12 (D3-BJ), FM (Mn 5 muB), ENCUT 540, EDIFF=1e-7,
  k 点密度 0.038 (原弛豫 KSPACING): 1层胞 8x8x2, 3层胞 8x8x1; ISMEAR=0 SIGMA=0.05, PREC=Accurate,
  LASPH=.TRUE., LREAL=.FALSE., ALGO=Normal, NELM=200, LMAXMIX=4; POTCAR = Mn_pv + In_d + Se.
  NCORE=4, KPAR=4, 32 核 (jzzn cpu192).
'''
import json, shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
INP = ROOT / '02_VASP_inputs'
MATS = ('MnIn2Se4', 'Mn2In2Se5')
LAYERS = {'MnIn2Se4': 'Mn 1 In 2 Se 4', 'Mn2In2Se5': 'Mn 2 In 2 Se 5'}

COMMON = '''
ISTART = 0
ICHARG = 2
GGA    = PE
IVDW   = 12
ENCUT  = 540
PREC   = Accurate
LREAL  = .FALSE.
LASPH  = .TRUE.
ALGO   = Normal
EDIFF  = 1E-7
NELM   = 200
NELMIN = 6
ISMEAR = 0
SIGMA  = 0.05
ISPIN  = 2
LMAXMIX = 4
LDAU     = .TRUE.
LDAUTYPE = 2
LDAUL    = 2 -1 -1
LDAUU    = 4 0.0 0.0
LDAUJ    = 0.0 0.0 0.0
LDAUPRINT = 1
LWAVE  = .FALSE.
LCHARG = .FALSE.
NCORE  = 4
'''

# HanHai (USTC SCC, hanhai25) recipe: 32 ranks, VASP 6.4.3 19Mar24 build, clean hpcx env (NO OMPI_MCA overrides),
# POTCAR = Mn_pv + In_d + Se (md5 78e733daed5d71d1b01cc4ef1ada3bbf, identical to jzzn original runs).
SUBMIT = '''#!/bin/bash
#SBATCH --partition=CPU-256C256GB
#SBATCH --qos=qos_cpu-256c256gb
#SBATCH --job-name={job}
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --cpus-per-task=1
#SBATCH --mem={mem}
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
cd {dest}
echo "[$(date +%F_%T)] START {job} host=$(hostname)"
mpirun -np $SLURM_NTASKS $VASP > vasp.out 2>&1
rc=$?
echo "[$(date +%F_%T)] DONE {job} rc=$rc"
tail -2 OSZICAR 2>/dev/null
echo ALL_DONE
'''

# GSFE jobs: (t_index, t) 9 points 0..1


def incar_static(magmom):
    return (f'SYSTEM = static\n' + COMMON +
            f'MAGMOM = {magmom}\nKPAR = 4\nIBRION = -1\nNSW = 0\nISIF = 2\nISYM = 2\n')


def incar_p_relax(magmom):
    return (f'SYSTEM = P-3m1 full relaxation\n' + COMMON +
            f'MAGMOM = {magmom}\nKPAR = 4\nIBRION = 2\nISIF = 3\nNSW = 100\nEDIFFG = -0.01\nPOTIM = 0.5\nISYM = 2\n')


def incar_gsfe(magmom, t):
    return (f'SYSTEM = GSFE t={t:.4f} z-only relaxation\n' + COMMON +
            f'MAGMOM = {magmom}\nKPAR = 1\nIBRION = 2\nISIF = 2\nNSW = 80\nEDIFFG = -0.02\nPOTIM = 0.3\nISYM = 0\n')


def write_job(d, incar, kpoints, poscar, job, rel=None, mem='20G'):
    d.mkdir(parents=True, exist_ok=True)
    (d / 'INCAR').write_text(incar)
    (d / 'KPOINTS').write_text(kpoints)
    shutil.copy2(poscar, d / 'POSCAR')
    dest = f'$BASE/{rel}' if rel else '$SLURM_SUBMIT_DIR'
    (d / 'submit.sh').write_text(SUBMIT.format(job=job, dest=dest, mem=mem))


def main():
    manifest = []
    for mat in MATS:
        d1 = ROOT / '01_structures' / mat
        n_species = {'MnIn2Se4': '1*5 2*0 4*0', 'Mn2In2Se5': '2*5 2*0 5*0'}
        n_species3 = {'MnIn2Se4': '3*5 6*0 12*0', 'Mn2In2Se5': '6*5 6*0 15*0'}
        kp2 = 'K-Points 8x8x2 (k-spacing 0.038, as original relaxation)\n0\nGamma\n   8   8   2\n0.0  0.0  0.0\n'
        kp1 = 'K-Points 8x8x1 (k-spacing 0.038, 3-layer cell)\n0\nGamma\n   8   8   1\n0.0  0.0  0.0\n'
        # --- task 1: R static, P relax, P static
        write_job(INP / 'task1' / f'{mat}_R_static', incar_static(n_species[mat]), kp2,
                  d1 / 'R_primitive' / 'POSCAR', f'{mat}_R_static', f'task1/{mat}_R_static')
        write_job(INP / 'task1' / f'{mat}_P_relax', incar_p_relax(n_species[mat]), kp2,
                  d1 / 'P_single_layer' / 'POSCAR', f'{mat}_P_relax', f'task1/{mat}_P_relax')
        write_job(INP / 'task1' / f'{mat}_P_static', incar_static(n_species[mat]), kp2,
                  d1 / 'P_single_layer' / 'POSCAR', f'{mat}_P_static', f'task1/{mat}_P_static')
        manifest.append({'job': f'{mat}_R_static', 'kind': 'R static (7/9 atoms)', 'materials': mat})
        manifest.append({'job': f'{mat}_P_relax', 'kind': 'P-3m1 full relax ISIF=3', 'materials': mat})
        manifest.append({'job': f'{mat}_P_static', 'kind': 'P static (after relax)', 'materials': mat})
        # --- task 2: GSFE
        ts = [i / 8.0 for i in range(9)]
        for it, t in enumerate(ts):
            write_job(INP / 'gsfe' / f'{mat}_t{it}', incar_gsfe(n_species3[mat], t), kp1,
                      d1 / 'GSFE' / f't_{it}' / 'POSCAR', f'{mat}_gsfe_t{it}', f'gsfe/{mat}_t{it}', mem='20G')
            manifest.append({'job': f'{mat}_t{it}', 'kind': 'GSFE z-only relax', 't': t})
    (INP / '输入清单.json').write_text(json.dumps(manifest, indent=1, ensure_ascii=False) + '\n')
    print(f'wrote {len(manifest)} jobs under {INP}')


if __name__ == '__main__':
    main()
