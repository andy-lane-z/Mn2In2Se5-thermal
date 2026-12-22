#!/usr/bin/env python3
'''崩溃备用规则 (ISTART=0, 无 WAVECAR, LWAVE=.TRUE., 其余不变) 用于 215 的 R'/R'isif3 作业 (6275574, 6275578 因 not-hermitian 崩溃).'''
import subprocess, re, time
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
HOST='jzzn'; REMOTE='work/stacking_fault'
LOG=ROOT/'04_results'/'run_log.txt'; logf=open(LOG,'a')
def log(m):
    s=time.strftime('%m-%d %H:%M:%S ')+m; print(s,flush=True); logf.write(s+'\n'); logf.flush()
def sh(cmd,timeout=150):
    r=subprocess.run(['ssh','-o','BatchMode=yes',HOST,cmd],capture_output=True,text=True,timeout=timeout); return r.returncode,r.stdout.strip(),r.stderr.strip()
def rd(p): return Path(p).read_text()
EXTRA=ROOT/'02_VASP_inputs'/'extra'
log('=== crash fallback (ISTART=0): 215 Rprime_zrelax, 215 Rprime_isif3')
for name,rdir in (('Mn2In2Se5_Rprime_zrelax','rprime/Mn2In2Se5_Rprime_zrelax'),
                  ('Mn2In2Se5_Rprime_isif3','fullrelax/Mn2In2Se5_Rprime_isif3')):
    src=EXTRA/name
    d=EXTRA/(name+'_scratch'); d.mkdir(parents=True,exist_ok=True)
    inc=rd(src/'INCAR'); inc=re.sub(r'(?m)^\s*ISTART\s*=.*$','ISTART = 0',inc); inc=re.sub(r'(?m)^\s*LWAVE\s*=.*$','LWAVE  = .TRUE.',inc)
    (d/'INCAR').write_text(inc); (d/'KPOINTS').write_text(rd(src/'KPOINTS')); (d/'POSCAR').write_text(rd(src/'POSCAR')); (d/'submit.sh').write_text(rd(src/'submit.sh'))
    subprocess.run(['rsync','-az','-e','ssh -o BatchMode=yes',str(d)+'/',f'{HOST}:{REMOTE}/{rdir}/'],check=True)
    rc,out,err=sh(f'cd ~/{REMOTE}/{rdir} && rm -f WAVECAR OUTCAR OSZICAR CONTCAR vasp.out queue.out queue-*.err CHG CHGCAR DOSCAR EIGENVAL PROCAR WAVEDER && cp ~/{REMOTE}/gsfe/MnIn2Se4_t0/POTCAR POTCAR && echo "WAVECAR=$(ls WAVECAR 2>/dev/null | wc -l) $(grep -E "^ISTART" INCAR) $(grep -E "^LWAVE" INCAR)" && sbatch submit.sh')
    log(f'  submit {rdir}: {out} {err}')
    mj=re.search(r'Submitted batch job (\d+)',out)
    if mj:
        jid=mj.group(1); rc2,q,_=sh(f"squeue -j {jid} -h -o '%i %j %Z'")
        log(f'  JOBMAP crash-fallback {rdir} job={jid} squeue="{q.strip()}"')
    else: log(f'  FAILED {rdir}')
log('=== done')
