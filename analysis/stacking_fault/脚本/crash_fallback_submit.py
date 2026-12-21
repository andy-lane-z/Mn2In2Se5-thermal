#!/usr/bin/env python3
'''用户 2026-12-22 崩溃备用规则: 因 "Sub-Space-Matrix is not hermitian" 崩溃的作业 -> 从零起算 (ISTART=0, 不拷 WAVECAR) 重跑一次,
INCAR 其余不变, LWAVE=.TRUE.; 再崩溃就停下报告.
本次: 124 t8 (6275275 崩溃) 与 215 t3 (6275410 崩溃).
'''
import subprocess, re, time
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
HOST='jzzn'; REMOTE='work/stacking_fault'
LOG=ROOT/'04_results'/'run_log.txt'; logf=open(LOG,'a')
def log(m):
    s=time.strftime('%m-%d %H:%M:%S ')+m; print(s,flush=True); logf.write(s+'\n'); logf.flush()
def sh(cmd, timeout=150):
    r=subprocess.run(['ssh','-o','BatchMode=yes',HOST,cmd],capture_output=True,text=True,timeout=timeout)
    return r.returncode,r.stdout.strip(),r.stderr.strip()
def rd(p): return Path(p).read_text()
G=ROOT/'02_VASP_inputs'/'gsfe'
import sys
JOBS = [(a.split(':')[0], int(a.split(':')[1])) for a in sys.argv[1:]] or [('MnIn2Se4', 8), ('Mn2In2Se5', 3)]
log('=== crash fallback (ISTART=0) submit: ' + str(JOBS))
for m,k in JOBS:
    inc=rd(G/f'{m}_t{k}'/'INCAR')
    inc=re.sub(r'(?m)^\s*ISTART\s*=.*$', 'ISTART = 0', inc)
    inc=re.sub(r'(?m)^\s*LWAVE\s*=.*$', 'LWAVE  = .TRUE.', inc)
    d=ROOT/'02_VASP_inputs'/'extra'/f'{m}_t{k}_scratch'; d.mkdir(parents=True,exist_ok=True)
    (d/'INCAR').write_text(inc)
    (d/'KPOINTS').write_text(rd(G/f'{m}_t{k}'/'KPOINTS'))
    (d/'POSCAR').write_text(rd(G/f'{m}_t{k}'/'POSCAR'))
    (d/'submit.sh').write_text(rd(G/f'{m}_t{k}'/'submit.sh'))
    rdir=f'gsfe/{m}_t{k}'
    subprocess.run(['rsync','-az','-e','ssh -o BatchMode=yes',str(d)+'/',f'{HOST}:{REMOTE}/{rdir}/'],check=True)
    rc,out,err=sh(f'cd ~/{REMOTE}/{rdir} && rm -f WAVECAR OUTCAR OSZICAR CONTCAR vasp.out queue.out queue-*.err CHG CHGCAR DOSCAR EIGENVAL PROCAR WAVEDER && cp ~/{REMOTE}/gsfe/MnIn2Se4_t0/POTCAR POTCAR && echo "WAVECAR_present=$(ls WAVECAR 2>/dev/null | wc -l) $(grep -E "^ISTART" INCAR) $(grep -E "^LWAVE" INCAR)" && sbatch submit.sh')
    log(f'  submit {m}_t{k} (ISTART=0 scratch): {out} {err}')
    mj=re.search(r'Submitted batch job (\d+)',out)
    if mj:
        jid=mj.group(1)
        rc2,q,_=sh(f"squeue -j {jid} -h -o '%i %j %Z'")
        log(f'  JOBMAP crash-fallback t={k} job={jid} dir=$HOME/{REMOTE}/{rdir} squeue="{q.strip()}"')
    else:
        log(f'  FAILED {m}_t{k}')
log('=== crash fallback submit done')
