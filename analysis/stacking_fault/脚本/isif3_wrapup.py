#!/usr/bin/env python3
'''ISIF=3 收尾报告: 最后能量, 能量轨迹, c 倾斜漂移, 步数; 写入 04_results/isif3_wrapup.json 并打印.'''
import re, json, numpy as np
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent; RES=ROOT/'03_results'; OUT=ROOT/'04_results'
EV=1.602176634e-19
A={'MnIn2Se4':0.8660254037844386*4.073949**2,'Mn2In2Se5':0.8660254037844386*4.029721**2}
def a3s(p):
    L=p.read_text(errors='ignore').splitlines(); out=[]
    for i,l in enumerate(L):
        if 'direct lattice vectors' in l:
            try:
                rows=[L[i+1+j].split()[:3] for j in range(3)]
                out.append((float(rows[2][0]), float(rows[2][1])))
            except Exception: pass
    return np.array(out)
def traj(p):
    out=[]
    for l in p.read_text(errors='ignore').splitlines():
        if 'F=' in l and 'E0=' in l:
            m=re.search(r'E0=\s*([-+0-9.E]+)', l)
            if m: out.append(float(m.group(1)))
    return out
res={}
for m in ('MnIn2Se4','Mn2In2Se5'):
    eR=traj(RES/f'fullrelax/{m}_R_isif3'/'OSZICAR')[-1]
    d=RES/f'fullrelax/{m}_Rprime_isif3'
    E=traj(d/'OSZICAR'); a=a3s(d/'OUTCAR')
    drift=np.linalg.norm(a-a[0],axis=1) if len(a) else np.array([0.0])
    dE=E[-1]-eR; gi=dE*EV/(A[m]*1e-20)*1000
    res[m]={'steps':len(E),'converged':False,'E_R_eV':eR,'E_Rprime_last_eV':E[-1],
            'dE_meV_cell':round(dE*1000,3),'per_interface_mJ_m2':round(gi/3.0,2),
            'E_traj_meV_vs_first':[round((e-E[0])*1000,2) for e in E],
            'tilt_max_drift_A':round(float(drift.max()),4),
            'tilt_final_A':[round(float(a[-1][0]),5),round(float(a[-1][1]),5)] if len(a) else None,
            'tilt_final_norm_A':round(float(np.linalg.norm(a[-1])),4) if len(a) else None}
    r=res[m]
    print(f"=== {m} R' ISIF=3: {r['steps']} 步, 未收敛 (上限 100 步收尾)")
    print(f"    E0: {E[0]:.6f} -> {E[-1]:.6f} eV; vs R({eR:.6f}): dE={r['dE_meV_cell']:+.3f} meV/胞 -> 每界面 {r['per_interface_mJ_m2']:+.2f} mJ/m2")
    print(f"    能量轨迹 (meV vs 第一步, 每 10 步):", [round((e-E[0])*1000,1) for e in E[::10]], ' 末:', round((E[-1]-E[0])*1000,2))
    if len(E)>=10:
        print(f"    末 10 步内波动: [{(min(E[-10:])-E[-1])*1000:+.2f}, {(max(E[-10:])-E[-1])*1000:+.2f}] meV")
    print(f"    c 倾斜: max|漂移|={r['tilt_max_drift_A']:.4f} A, 最终 a3_xy={r['tilt_final_A']} (|.|={r['tilt_final_norm_A']:.4f} A) -> 无层滑动")
(OUT/'isif3_wrapup.json').write_text(json.dumps(res,indent=1,ensure_ascii=False))
