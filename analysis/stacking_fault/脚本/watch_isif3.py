#!/usr/bin/env python3
'''用户 2026-12-22 17:45 指令: ISIF=3 设上限并查 c 倾斜漂移.
  - 每次查两个 R' ISIF=3: 离子步数, conv, c 矢量面内分量 (a3_xy) 漂移 (初始 0,0);
  - 漂移 > 0.05 A -> 记录并 scancel; 到 100 离子步仍未收敛 -> 记录并 scancel; 收敛 -> 记录完成.
  - 2026-12-22 18:20 补充: 124 R' 约 10 min/步, 215 R' 约 39 min/步 (32 DAV/步, 27 原子) -> 215 到 100 步要 ~2 天.
    ISIF=3 只是辅助验证: 当 124 的 R' isif3 收尾 (收敛或到 100 步) 时, 215 的也一起收尾 (记录后 scancel).
'''
import subprocess, re, time, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
HOST='jzzn'; REMOTE='work/stacking_fault'
LOG=ROOT/'04_results'/'run_log.txt'; logf=open(LOG,'a')
DIRS=['fullrelax/MnIn2Se4_Rprime_isif3','fullrelax/Mn2In2Se5_Rprime_isif3']
SHORT={d:d.split('/')[-1] for d in DIRS}
def log(m):
    s=time.strftime('%m-%d %H:%M:%S ')+m; print(s,flush=True); logf.write(s+'\n'); logf.flush()
def sh(cmd,timeout=150):
    r=subprocess.run(['ssh','-o','BatchMode=yes',HOST,cmd],capture_output=True,text=True,timeout=timeout); return r.returncode,r.stdout.strip(),r.stderr.strip()
def info(d):
    rc,out,_=sh(f"cd ~/{REMOTE}/{d} && echo \"steps=$(grep -c 'F=' OSZICAR 2>/dev/null) conv=$(grep -ac 'reached required accuracy' OUTCAR 2>/dev/null) E=$(grep 'F=' OSZICAR 2>/dev/null | tail -1 | sed 's/.*E0= *//;s/ d E.*//') a3=$(grep -A3 'direct lattice vectors' OUTCAR 2>/dev/null | tail -1 | awk '{{print $1, $2}}')\"")
    line=out.split('\n')[-1] if out else ''
    kv=dict(x.split('=',1) for x in line.split(' ') if '=' in x)
    steps=int(kv.get('steps','0') or 0); conv=kv.get('conv','0')=='1'
    a3=(kv.get('a3') or '0 0').split()
    tilt=(float(a3[0])**2+float(a3[1])**2)**0.5 if len(a3)==2 else 0.0
    return steps, conv, kv.get('E','?'), tilt
def scancel(d):
    rc,out,_=sh(f"cd ~/{REMOTE}/{d} && jid=$(squeue -u $USER -t R,PD -h -o '%.10i %.90Z' | grep '/{d}' | awk '{{print $1}}'); [ -n \"$jid\" ] && scancel $jid && echo cancelled $jid")
    return out
done=set()
log('=== watch ISIF=3 Rprime jobs (cap 100 steps; tilt>0.05 -> stop; wrap 215 when 124 done)')
while len(done) < len(DIRS):
    for d in DIRS:
        if d in done: continue
        steps,conv,E,tilt=info(d)
        log(f'  {SHORT[d]}: steps={steps} conv={conv} E={E} tilt={tilt:.4f} A')
        if conv:
            log(f'  DONE {d}: converged at {steps} steps'); done.add(d); continue
        if tilt > 0.05:
            log(f'  STOP {d}: tilt {tilt:.4f} A > 0.05 -> {scancel(d)}'); done.add(d); continue
        if steps >= 100:
            log(f'  STOP {d}: 100 ionic steps not converged -> {scancel(d)}'); done.add(d); continue
    # 124 收尾 -> 215 也收尾
    if DIRS[0] in done and DIRS[1] not in done:
        steps,conv,E,tilt=info(DIRS[1])
        log(f'  WRAP 215 Rprime isif3 at {steps} steps (124 done; 215 ~39 min/step -> 100 steps ~2 days; ISIF=3 辅助验证) E={E} tilt={tilt:.4f}')
        scancel(DIRS[1]); done.add(DIRS[1])
    if len(done) < len(DIRS): time.sleep(480)
log('=== watch ISIF=3 done')
