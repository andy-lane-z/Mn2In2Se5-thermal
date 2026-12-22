#!/usr/bin/env python3
'''用户 2026-12-22 17:45 指令: ISIF=3 设上限并查 c 倾斜漂移.
  - 每次查两个 R' ISIF=3 目录: 离子步数, conv, c 矢量面内分量 (a3_xy) 漂移 (初始 0,0);
  - 漂移 > 0.05 A -> 记录并 scancel (层在滑向别的对位, ISIF=3 比较失效);
  - 到 100 离子步仍未收敛 -> 记录能量/轨迹/倾斜, scancel, 收尾;
  - 收敛 -> 记录完成.
'''
import subprocess, re, time, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
HOST='jzzn'; REMOTE='work/stacking_fault'
LOG=ROOT/'04_results'/'run_log.txt'; logf=open(LOG,'a')
DIRS=['fullrelax/MnIn2Se4_Rprime_isif3','fullrelax/Mn2In2Se5_Rprime_isif3']
def log(m):
    s=time.strftime('%m-%d %H:%M:%S ')+m; print(s,flush=True); logf.write(s+'\n'); logf.flush()
def sh(cmd,timeout=150):
    r=subprocess.run(['ssh','-o','BatchMode=yes',HOST,cmd],capture_output=True,text=True,timeout=timeout); return r.returncode,r.stdout.strip(),r.stderr.strip()
done=set()
log('=== watch ISIF=3 Rprime jobs (cap 100 steps, tilt drift > 0.05 A -> stop)')
while len(done) < len(DIRS):
    for d in DIRS:
        if d in done: continue
        rc,out,_=sh(f"cd ~/{REMOTE}/{d} && echo \"steps=$(grep -c 'F=' OSZICAR 2>/dev/null) conv=$(grep -ac 'reached required accuracy' OUTCAR 2>/dev/null) E=$(grep 'F=' OSZICAR 2>/dev/null | tail -1 | sed 's/.*E0= *//;s/ d E.*//') a3=$(grep -A3 'direct lattice vectors' OUTCAR 2>/dev/null | tail -1 | awk '{{print $1, $2}}')\"")
        m=dict(kv.split('=',1) for kv in out.split('\n')[-1].split(' ',4) if '=' in kv) if out else {}
        steps=int(m.get('steps','0') or 0); conv=m.get('conv','0')=='1'
        a3=(m.get('a3') or '0 0').split(); tilt=(float(a3[0])**2+float(a3[1])**2)**0.5 if len(a3)==2 else 0.0
        log(f'  {d.split("/")[-1]}: steps={steps} conv={conv} E={m.get("E","?")} tilt={tilt:.4f} A')
        if conv:
            log(f'  DONE {d}: converged at {steps} steps'); done.add(d); continue
        if tilt > 0.05:
            log(f'  STOP {d}: c tilt drift {tilt:.4f} A > 0.05 A (层滑向别的对位) -> scancel'); done.add(d)
            sh(f"cd ~/{REMOTE}/{d} && jid=$(squeue -u $USER -t R,PD -h -o '%.10i %.80Z' | grep '/{d}' | awk '{{print $1}}'); [ -n \"$jid\" ] && scancel $jid && echo cancelled $jid")
            continue
        if steps >= 100:
            log(f'  STOP {d}: 100 ionic steps not converged -> record & scancel'); done.add(d)
            sh(f"cd ~/{REMOTE}/{d} && jid=$(squeue -u $USER -t R,PD -h -o '%.10i %.80Z' | grep '/{d}' | awk '{{print $1}}'); [ -n \"$jid\" ] && scancel $jid && echo cancelled $jid")
            continue
    if len(done) < len(DIRS): time.sleep(480)
log('=== watch ISIF=3 done')
