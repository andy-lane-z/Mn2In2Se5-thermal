#!/usr/bin/env python3
'''215 t3 重算: 等 215 t2 收敛 -> 用 t2 CONTCAR 跑单点写 WAVECAR (215_t2_wave) -> 用它的 WAVECAR 提交 215 t3.
(215 t3 原作业 6275410 在 05:53 因 "Sub-Space-Matrix is not hermitian in DAV" MPI_ABORT 崩溃, 无结果; 同 124 t3: 换 t2 的 WAVECAR 起算, INCAR 不变)'''
import subprocess, re, time, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
HOST='jzzn'; REMOTE='work/stacking_fault'; MAT='Mn2In2Se5'
LOG = ROOT/'04_results'/'run_log.txt'; logf=open(LOG,'a')
def log(m):
    s=time.strftime('%m-%d %H:%M:%S ')+m; print(s,flush=True); logf.write(s+'\n'); logf.flush()
def sh(cmd, timeout=150):
    r=subprocess.run(['ssh','-o','BatchMode=yes',HOST,cmd],capture_output=True,text=True,timeout=timeout)
    return r.returncode,r.stdout.strip(),r.stderr.strip()
def pull():
    subprocess.run(['bash',str(ROOT/'脚本'/'pull_results.sh')],capture_output=True,text=True,timeout=500)
def st():
    pull(); d={}
    p=ROOT/'03_results'/'status.txt'
    if p.exists():
        for l in p.read_text().splitlines():
            t=l.split()
            if len(t)>=2 and t[0].count('/')==1: d[t[0]]=int(t[1])
    return d
def die(m): log('STOP: '+m); sys.exit(2)
log('=== wait 215 t2 converged (then t2_wave -> t3)')
t0=time.time()
while True:
    if time.time()-t0 > 8*3600: die('timeout waiting 215 t2 (8 h)')
    S=st()
    if S.get(f'gsfe/{MAT}_t2')==1: log('215 t2 converged'); break
    rc,out,_=sh(f'squeue -u $USER -t R,PD -h -o "%.10i %.24j %.9T %.9R %.8M" | grep {MAT}_gsfe_t2')
    log(f'  wait 215 t2: {out.strip() or "(not in queue)"}')
    time.sleep(180)
EXTRA=ROOT/'02_VASP_inputs'/'extra'; G=ROOT/'02_VASP_inputs'/'gsfe'
d=EXTRA/f'{MAT}_t2_wave'; d.mkdir(parents=True,exist_ok=True)
d.joinpath('POSCAR').write_text((ROOT/'03_results'/'gsfe'/f'{MAT}_t2'/'CONTCAR').read_text())
inc=(G/f'{MAT}_t2'/'INCAR').read_text()
for k,v in (('IBRION','-1'),('NSW','0'),('LWAVE','.TRUE.'),('ISTART','1'),('ICHARG','2')):
    inc=re.sub(rf'(?m)^\s*{k}\s*=.*$', f'{k} = {v}', inc)
d.joinpath('INCAR').write_text(inc)
d.joinpath('KPOINTS').write_text((G/f'{MAT}_t2'/'KPOINTS').read_text())
d.joinpath('submit.sh').write_text((G/f'{MAT}_t2'/'submit.sh').read_text().replace(f'--job-name={MAT}_gsfe_t2', f'--job-name={MAT}_t2_wave'))
rdir=f'gsfe/{MAT}_t2_wave'
sh(f'mkdir -p ~/{REMOTE}/{rdir}')
subprocess.run(['rsync','-az','-e','ssh -o BatchMode=yes',str(d)+'/',f'{HOST}:{REMOTE}/{rdir}/'],check=True)
rc,out,err=sh(f'cd ~/{REMOTE}/{rdir} && cp ~/{REMOTE}/gsfe/{MAT}_t0/WAVECAR WAVECAR && cp ~/{REMOTE}/gsfe/MnIn2Se4_t0/POTCAR POTCAR && rm -f OUTCAR OSZICAR CONTCAR vasp.out queue.out queue-*.err && sbatch submit.sh')
log(f'  submit 215 t2_wave: {out} {err}')
mj=re.search(r'Submitted batch job (\d+)',out)
if not mj: die('215 t2_wave sbatch failed')
j_wave=mj.group(1)
rc2,q,_=sh(f"squeue -j {j_wave} -h -o '%i %j %Z'"); log(f'  JOBMAP t2_wave job={j_wave} dir={rdir} squeue="{q.strip()}"')
t0=time.time()
while True:
    if time.time()-t0 > 4*3600: die('timeout waiting 215 t2_wave (4 h)')
    rc,out,_=sh(f"squeue -j {j_wave} -h -o '%.9T %.9R %.8M'")
    if not out.strip(): break
    time.sleep(120)
rc,stt,_=sh(f'cd ~/{REMOTE}/{rdir} && echo "DAV=$(grep -c "DAV:" vasp.out 2>/dev/null) conv=$(grep -ac "aborting loop because EDIFF" OUTCAR 2>/dev/null) WAVECAR=$(ls -la WAVECAR 2>/dev/null | awk "{{print \\$5}}")"')
log('  215 t2_wave done: '+stt)
if 'conv=1' not in stt: die(f'215 t2_wave SCF not converged: {stt}')
rdir3=f'gsfe/{MAT}_t3'
sh(f'mkdir -p ~/{REMOTE}/{rdir3}')
subprocess.run(['rsync','-az','-e','ssh -o BatchMode=yes',str(G/f'{MAT}_t3')+'/',f'{HOST}:{REMOTE}/{rdir3}/'],check=True)
rc,out,err=sh(f'cd ~/{REMOTE}/{rdir3} && cp ~/{REMOTE}/{rdir}/WAVECAR WAVECAR && cp ~/{REMOTE}/gsfe/MnIn2Se4_t0/POTCAR POTCAR && echo "WAVECAR=$(ls -la WAVECAR | awk "{{print \\$5}}") $(grep -E "^ISTART" INCAR)" && rm -f OUTCAR OSZICAR CONTCAR vasp.out queue.out queue-*.err CHG CHGCAR DOSCAR EIGENVAL PROCAR && sbatch submit.sh')
log(f'  submit 215 t3 (from t2_wave WAVECAR): {out} {err}')
mj=re.search(r'Submitted batch job (\d+)',out)
if not mj: die('215 t3 sbatch failed')
j3=mj.group(1)
rc2,q,_=sh(f"squeue -j {j3} -h -o '%i %j %Z'"); log(f'  JOBMAP t=3 job={j3} dir={rdir3} squeue="{q.strip()}"')
log('=== 215 t3 restart submitted')
