#!/usr/bin/env python3
'''等 215 t4 (6276445) 收敛 -> 立即 pull + analyze + analyze_polytype + final_table (不等 ISIF=3 收尾).
若 t4 崩溃 (不在队列且未收敛) -> 记录 STOP (由人处理: 再崩按规则停下报告).'''
import subprocess, re, time, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
HOST='jzzn'; REMOTE='work/stacking_fault'; MAT='Mn2In2Se5'
LOG=ROOT/'04_results'/'run_log.txt'; logf=open(LOG,'a')
def log(m):
    s=time.strftime('%m-%d %H:%M:%S ')+m; print(s,flush=True); logf.write(s+'\n'); logf.flush()
def sh(cmd,timeout=150):
    r=subprocess.run(['ssh','-o','BatchMode=yes',HOST,cmd],capture_output=True,text=True,timeout=timeout); return r.returncode,r.stdout.strip(),r.stderr.strip()
def die(m): log('STOP: '+m); sys.exit(2)
log('=== wait 215 t4 (6276445) converge for FINAL TABLE')
t0=time.time()
while True:
    if time.time()-t0 > 9*3600: die('timeout waiting 215 t4 (9 h)')
    rc,out,_=sh(f'squeue -j 6276445 -h -o "%.9T %.9R %.8M"')
    rc2,st,_=sh(f'cd ~/{REMOTE}/gsfe/{MAT}_t4 && echo "DAV=$(grep -c "DAV:" vasp.out 2>/dev/null) F=$(grep -c "F=" OSZICAR 2>/dev/null) conv=$(grep -ac "reached required accuracy" OUTCAR 2>/dev/null) nh=$(grep -ac "not hermitian" vasp.out 2>/dev/null)"')
    log(f'  t4: {out.strip() or "(not in queue)"} {st.strip()}')
    if not out.strip():
        break
    time.sleep(180)
subprocess.run(['bash',str(ROOT/'脚本'/'pull_results.sh')],capture_output=True,text=True,timeout=500)
stt=dict(kv.split('=',1) for kv in sh(f'cd ~/{REMOTE}/gsfe/{MAT}_t4 && echo "F=$(grep -c "F=" OSZICAR 2>/dev/null) conv=$(grep -ac "reached required accuracy" OUTCAR 2>/dev/null)"')[1].split())
if stt.get('conv') != '1':
    die(f'215 t4 ended NOT converged (F={stt.get("F")}, conv={stt.get("conv")}) — 需按规则处理')
log('215 t4 converged -> pull + analyze + final table')
subprocess.run(['bash',str(ROOT/'脚本'/'pull_results.sh')],capture_output=True,text=True,timeout=500)
for sc in ('analyze.py','analyze_polytype.py','final_table.py'):
    r=subprocess.run([sys.executable,str(ROOT/'脚本'/sc)],capture_output=True,text=True)
    log(f'--- {sc} rc={r.returncode}')
    if sc=='final_table.py':
        log(r.stdout[-4000:])
    if r.returncode!=0: log(r.stderr[-800:])
log('=== FINAL TABLE READY (04_results/FINAL_TABLE.md)')
