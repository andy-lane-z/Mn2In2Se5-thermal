#!/usr/bin/env python3
'''等 t2_wave (6275572) 完成 -> 用它的 WAVECAR 起算 124 的 t3 (新目录 gsfe/MnIn2Se4_t3, INCAR 不变).'''
import subprocess, re, time, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
HOST='jzzn'; REMOTE='work/stacking_fault'
LOG = ROOT/'04_results'/'run_log.txt'
logf = open(LOG,'a')
def log(m):
    s=time.strftime('%m-%d %H:%M:%S ')+m; print(s,flush=True); logf.write(s+'\n'); logf.flush()
def sh(cmd, timeout=150):
    r=subprocess.run(['ssh','-o','BatchMode=yes',HOST,cmd],capture_output=True,text=True,timeout=timeout)
    return r.returncode,r.stdout.strip(),r.stderr.strip()
def die(m): log('STOP: '+m); sys.exit(2)
log('=== wait t2_wave (6275572) for t3 restart')
t0=time.time()
while True:
    if time.time()-t0 > 4*3600: die('timeout waiting t2_wave (4 h)')
    rc,out,_=sh("squeue -j 6275572 -h -o '%.9T %.9R %.8M'")
    if not out.strip():
        break
    rc2,st,_=sh('cd ~/'+REMOTE+'/gsfe/MnIn2Se4_t2_wave && echo "DAV=$(grep -c DAV vasp.out 2>/dev/null) F=$(grep -c "F=" OSZICAR 2>/dev/null)"')
    log(f'  t2_wave: {out.strip()} {st.strip()}')
    time.sleep(120)
# job gone: check result
rc,st,_=sh('cd ~/'+REMOTE+'/gsfe/MnIn2Se4_t2_wave && echo "E0=$(grep "F=" OSZICAR 2>/dev/null | tail -1 | sed "s/.*E0= *//;s/ d E.*//") DAV=$(grep -c "DAV:" vasp.out 2>/dev/null) conv=$(grep -ac "aborting loop because EDIFF" OUTCAR 2>/dev/null) WAVECAR=$(ls -la WAVECAR 2>/dev/null | awk "{print \\$5}")"')
log('  t2_wave done: '+st)
m=re.search(r'DAV=(\d+)',st); dav=int(m.group(1)) if m else 999
if dav>=300: die(f't2_wave hit NELM (DAV={dav}) — 不可用作 t3 起点')
if 'WAVECAR=' not in st or st.endswith('WAVECAR='): die('t2_wave WAVECAR missing')
# submit t3
subprocess.run(['rsync','-az','-e','ssh -o BatchMode=yes',str(ROOT/'02_VASP_inputs'/'gsfe'/'MnIn2Se4_t3')+'/',f'{HOST}:{REMOTE}/gsfe/MnIn2Se4_t3/'],check=True)
cmd=f'cd ~/{REMOTE}/gsfe/MnIn2Se4_t3 && cp ~/{REMOTE}/gsfe/MnIn2Se4_t2_wave/WAVECAR WAVECAR && cp ~/{REMOTE}/gsfe/MnIn2Se4_t0/POTCAR POTCAR && echo "WAVECAR=$(ls -la WAVECAR | awk "{{print \\$5}}") $(grep -E "^ISTART" INCAR)" && rm -f OUTCAR OSZICAR CONTCAR vasp.out queue.out queue-*.err && sbatch submit.sh'
rc,out,err=sh(cmd)
log('  submit t3 (from t2_wave WAVECAR): '+out+' '+err)
mj=re.search(r'Submitted batch job (\d+)',out)
if not mj: die('t3 sbatch failed')
jid=mj.group(1)
rc2,q,_=sh(f"squeue -j {jid} -h -o '%i %j %Z'")
log(f'  JOBMAP t=3 job={jid} dir=$HOME/{REMOTE}/gsfe/MnIn2Se4_t3 squeue="{q.strip()}"')
log('=== t3 restart submitted')
