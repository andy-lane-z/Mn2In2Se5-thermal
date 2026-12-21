#!/usr/bin/env python3
'''124 t8 重算 (原作业 6275275 在 06:09 因 "Sub-Space-Matrix is not hermitian in DAV" 崩溃, 无 F 行):
  等 t2_wave (6275572) 完成 -> 用其 WAVECAR 跑 t7_wave 单点 (t7 CONTCAR, LWAVE=.TRUE., IBRION=-1, NSW=0) ->
  再用 t7_wave 的 WAVECAR 提交新 t8 (清掉崩溃残留; INCAR 同 GSF 但 LWAVE=.TRUE. (用户 2026-12-22 规定新作业开 LWAVE)).
'''
import subprocess, re, time, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
HOST='jzzn'; REMOTE='work/stacking_fault'; MAT='MnIn2Se4'
LOG = ROOT/'04_results'/'run_log.txt'; logf=open(LOG,'a')
def log(m):
    s=time.strftime('%m-%d %H:%M:%S ')+m; print(s,flush=True); logf.write(s+'\n'); logf.flush()
def sh(cmd, timeout=150):
    r=subprocess.run(['ssh','-o','BatchMode=yes',HOST,cmd],capture_output=True,text=True,timeout=timeout)
    return r.returncode,r.stdout.strip(),r.stderr.strip()
def pull(): subprocess.run(['bash',str(ROOT/'脚本'/'pull_results.sh')],capture_output=True,text=True,timeout=500)
def die(m): log('STOP: '+m); sys.exit(2)
def wait_job(jid, hours=4):
    t0=time.time()
    while True:
        if time.time()-t0 > hours*3600: die(f'timeout waiting job {jid}')
        rc,out,_=sh(f"squeue -j {jid} -h -o '%.9T %.9R %.8M'")
        if not out.strip(): return
        time.sleep(120)

G=ROOT/'02_VASP_inputs'/'gsfe'; EXTRA=ROOT/'02_VASP_inputs'/'extra'
# 1) wait t2_wave
log('=== wait t2_wave (6275572) for t7_wave')
wait_job('6275572')
rc,st,_=sh(f'cd ~/{REMOTE}/gsfe/{MAT}_t2_wave && echo "DAV=$(grep -c "DAV:" vasp.out 2>/dev/null) conv=$(grep -ac "aborting loop because EDIFF" OUTCAR 2>/dev/null) WAVECAR=$(ls -la WAVECAR 2>/dev/null | awk "{{print \\$5}}")"')
log('  t2_wave done: '+st)
if 'conv=1' not in st: die('t2_wave not converged: '+st)
# 2) t7_wave single point
pull()
assert (ROOT/'03_results'/'gsfe'/'MnIn2Se4_t7'/'CONTCAR').stat().st_size > 100
d=EXTRA/f'{MAT}_t7_wave'; d.mkdir(parents=True,exist_ok=True)
d.joinpath('POSCAR').write_text((ROOT/'03_results'/'gsfe'/'MnIn2Se4_t7'/'CONTCAR').read_text())
inc=(G/f'{MAT}_t7'/'INCAR').read_text()
for k,v in (('IBRION','-1'),('NSW','0'),('LWAVE','.TRUE.'),('ISTART','1'),('ICHARG','2')):
    inc=re.sub(rf'(?m)^\s*{k}\s*=.*$', f'{k} = {v}', inc)
d.joinpath('INCAR').write_text(inc)
d.joinpath('KPOINTS').write_text((G/f'{MAT}_t7'/'KPOINTS').read_text())
d.joinpath('submit.sh').write_text((G/f'{MAT}_t7'/'submit.sh').read_text().replace(f'--job-name={MAT}_gsfe_t7', f'--job-name={MAT}_t7_wave'))
rdir=f'gsfe/{MAT}_t7_wave'
sh(f'mkdir -p ~/{REMOTE}/{rdir}')
subprocess.run(['rsync','-az','-e','ssh -o BatchMode=yes',str(d)+'/',f'{HOST}:{REMOTE}/{rdir}/'],check=True)
rc,out,err=sh(f'cd ~/{REMOTE}/{rdir} && cp ~/{REMOTE}/gsfe/{MAT}_t2_wave/WAVECAR WAVECAR && cp ~/{REMOTE}/gsfe/MnIn2Se4_t0/POTCAR POTCAR && rm -f OUTCAR OSZICAR CONTCAR vasp.out queue.out queue-*.err && sbatch submit.sh')
log(f'  submit t7_wave: {out} {err}')
mj=re.search(r'Submitted batch job (\d+)',out)
if not mj: die('t7_wave sbatch failed')
j7w=mj.group(1)
rc2,q,_=sh(f"squeue -j {j7w} -h -o '%i %j %Z'"); log(f'  JOBMAP t7_wave job={j7w} dir={rdir} squeue="{q.strip()}"')
wait_job(j7w)
rc,st,_=sh(f'cd ~/{REMOTE}/{rdir} && echo "DAV=$(grep -c "DAV:" vasp.out 2>/dev/null) conv=$(grep -ac "aborting loop because EDIFF" OUTCAR 2>/dev/null) WAVECAR=$(ls -la WAVECAR 2>/dev/null | awk "{{print \\$5}}")"')
log('  t7_wave done: '+st)
if 'conv=1' not in st: die('t7_wave not converged: '+st)
# 3) new t8 from t7_wave WAVECAR (clean crashed files)
rdir8=f'gsfe/{MAT}_t8'
subprocess.run(['rsync','-az','-e','ssh -o BatchMode=yes',str(G/f'{MAT}_t8')+'/',f'{HOST}:{REMOTE}/{rdir8}/'],check=True)
rc,out,err=sh(f'cd ~/{REMOTE}/{rdir8} && cp ~/{REMOTE}/{rdir}/WAVECAR WAVECAR && cp ~/{REMOTE}/gsfe/MnIn2Se4_t0/POTCAR POTCAR && echo "WAVECAR=$(ls -la WAVECAR | awk "{{print \\$5}}") $(grep -E "^ISTART" INCAR) $(grep -E "^LWAVE" INCAR)" && rm -f OUTCAR OSZICAR CONTCAR vasp.out queue.out queue-*.err CHG CHGCAR DOSCAR EIGENVAL PROCAR && sbatch submit.sh')
log(f'  submit t8 (from t7_wave WAVECAR): {out} {err}')
mj=re.search(r'Submitted batch job (\d+)',out)
if not mj: die('t8 sbatch failed')
j8=mj.group(1)
rc2,q,_=sh(f"squeue -j {j8} -h -o '%i %j %Z'"); log(f'  JOBMAP t=8 job={j8} dir={rdir8} squeue="{q.strip()}"')
log('=== t8 restart submitted')
