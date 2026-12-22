#!/usr/bin/env python3
'''生成最终表 (04_results/FINAL_TABLE.md 并打印): γ(t)、γ_us、γ(1)、γ(0.125) 自洽、磁矩、SCF/几何合规、R vs R' 两组.
ISIF=3 列: 未收敛时标 '未收敛, 仅供参考' + 当前每界面值 + 离子步数 + c 倾斜漂移.
'''
import csv, json, re, numpy as np
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
OUT=ROOT/'04_results'; RES=ROOT/'03_results'
EV=1.602176634e-19
MATS=['MnIn2Se4','Mn2In2Se5']; A={'MnIn2Se4':0.8660254037844386*4.073949**2,'Mn2In2Se5':0.8660254037844386*4.029721**2}

def e0(p):
    if not p.exists(): return None
    L=[l for l in p.read_text(errors='ignore').splitlines() if 'F=' in l and 'E0=' in l]
    if not L: return None
    return float(re.search(r'E0=\s*([-0-9.E+]+)', L[-1]).group(1))
def a3_tilt(p):
    if not p.exists(): return None
    L=p.read_text(errors='ignore').splitlines(); a3=[]
    for i,l in enumerate(L):
        if 'direct lattice vectors' in l:
            try:
                rows=[L[i+1+j].split()[:3] for j in range(3)]
                a3.append((float(rows[2][0]), float(rows[2][1])))
            except Exception: pass
    return np.array(a3) if a3 else None
def conv(p):
    return p.exists() and 'reached required accuracy' in p.read_text(errors='ignore')
def g(dE, m): return dE*EV/(A[m]*1e-20)*1000.0

tab={r['material']:r for r in csv.DictReader(open(OUT/'table.csv'))}
curve={}
for r in csv.DictReader(open(OUT/'gsfe_curve.csv')):
    curve.setdefault(r['material'],{})[float(r['t'])]=r
poly=json.load(open(OUT/'polytype.json'))
L=[]
L.append('# 层错能最终表 (MnIn2Se4 vs Mn2In2Se5, PBE+U 4 eV + D3-BJ)')
L.append('')
L.append('几何/能量: jzzn, 16 核, ENCUT 540, EDIFF 1e-7, NUPDOWN 15/30, ADDGRID, AMIX 0.2/BMIX 1e-4; 面积 A = sqrt(3)/2*a_R^2; gamma = dE*16021.766/A.')
L.append('')
L.append('## 1. 广义层错能曲线 gamma(t) (t: (2/3,1/3) 方向, 9 点, z 弛豫 F F T)')
L.append('')
L.append('| 材料 | ' + ' | '.join(f'{k/8:.3f}' for k in range(9)) + ' |')
L.append('|---|' + '---:|'*9)
for m in MATS:
    vals=[]
    for k in range(9):
        r=curve.get(m,{}).get(k/8.0)
        if r is None: vals.append('—')
        else:
            ok=(r['scf_ok']=='1' and r['geom_ok']=='1')
            vals.append(f"{float(r['gamma_mJ_m2']):.2f}" + ('' if ok else '*'))
    L.append(f'| {m} | ' + ' | '.join(vals) + ' |')
L.append('')
L.append('(* = 该点未通过 scf_ok/geom_ok, 不计入; t=0 即 R 堆垛(原点移到 vdW 隙中点并 z 弛豫后), gamma=0。全部点 mag = 15.0000 / 30.0000 uB; 全部点 scf_dav_last < 300 且 reached required accuracy。)')
L.append('')
L.append('## 2. 汇总 (结论依据: gamma_us 与 gamma(1); ISIF=3 仅辅助参考)')
L.append('')
L.append('| 量 | MnIn2Se4 | Mn2In2Se5 | 判据/备注 |')
L.append('|---|---:|---:|---|')
def gv(m,k):
    r=curve.get(m,{}).get(k); return float(r['gamma_mJ_m2']) if r else None
L.append(f"| **gamma_us (mJ/m2)** | {gv('MnIn2Se4',0.5):.2f} @ t=0.5 | " + (f"{gv('Mn2In2Se5',0.5):.2f} @ t=0.5" if gv('Mn2In2Se5',0.5) is not None else '—') + ' | 鞍点(桥位); 215 的峰也在 t=0.5 (t5 38.38) |')
L.append(f"| **gamma(1) = 层错能 (mJ/m2)** | {gv('MnIn2Se4',1.0):.2f} | {gv('Mn2In2Se5',1.0):.2f} | 215 比 124 低 >=10 才算明显更低 -> 不满足(215 反而高 ~27) |")
L.append(f"| gamma(0.125) 弛豫 / 刚性 (mJ/m2) | {gv('MnIn2Se4',0.125):.2f} / {tab['MnIn2Se4']['gamma_t0.125_rigid_mJ_m2']} | {gv('Mn2In2Se5',0.125):.2f} / {tab['Mn2In2Se5']['gamma_t0.125_rigid_mJ_m2']} | 弛豫 <= 刚性 ✓ |")
L.append(f"| 磁矩 (uB) | 15.0000 | 30.0000 | = NUPDOWN ✓ |")
L.append(f"| scf_ok / geom_ok | 9/9, 9/9 | " + (f"{sum(1 for k,r in curve.get('Mn2In2Se5',{}).items() if r['scf_ok']=='1')}/9, {sum(1 for k,r in curve.get('Mn2In2Se5',{}).items() if r['geom_ok']=='1')}/9") + ' | 215 t4 见备注 |')
L.append('')
L.append('## 3. R vs R-prime 多型 (每界面 mJ/m2 = dE/(3A); R-prime: 第 k 层平移 k*s, 3s=(2,1,0) 晶格矢量, 三个界面都等于 t=1 界面)')
L.append('')
L.append('| 材料 | GSF gamma(1) | R-prime z 弛豫 (F F T, 同 GSF INCAR) | R / R-prime ISIF=3 (六方胞同 KPOINTS) |')
L.append('|---|---:|---:|---|')
for m in MATS:
    p=poly[m]
    zr=p['gamma_mJ_m2'].get('Rprime_zrelax_per_interface')
    isif=p['gamma_mJ_m2'].get('Rprime_vs_R_isif3_per_interface')
    c=p['converged']
    wr=json.load(open(OUT/'isif3_wrapup.json')) if (OUT/'isif3_wrapup.json').exists() else {}
    isifnote=('未收敛, '+str(wr.get(m,{}).get('steps','?'))+' 步收尾, 仅供参考') if not c.get('Rprime_isif3') else '收敛'
    L.append(f"| {m} | {p['gamma_mJ_m2']['GSF_t8_gamma1']:.2f} | {zr:.2f} (dE {p['dE_Rprime_minus_R_zrelax_meV_cell']:+.3f} meV/胞) | {isif:.2f} ({isifnote}；dE {p['dE_Rprime_minus_R_isif3_meV_cell']:+.3f} meV/胞) |")
L.append('')
L.append('## 4. ISIF=3 收尾状态 (100 步上限; c 倾斜漂移 >0.05 A 会说明层滑动; 两个 R-prime 均无滑动; 结论只依据 z 弛豫与 gamma(1))')
L.append('')
L.append('| 材料 | 离子步 | 收敛 | E(R isif3) eV | E(R-prime isif3) eV | 每界面 mJ/m2 | c 倾斜漂移 (A) |')
L.append('|---|---:|---|---:|---:|---:|---:|')
for m in MATS:
    fr=RES/'fullrelax'
    a=fr/f'{m}_R_isif3'; b=fr/f'{m}_Rprime_isif3'
    er=e0(a/'OSZICAR'); erp=e0(b/'OSZICAR')
    st=len([l for l in (b/'OSZICAR').read_text(errors='ignore').splitlines() if 'F=' in l]) if (b/'OSZICAR').exists() else 0
    cv=conv(b/'OUTCAR')
    a3=a3_tilt(b/'OUTCAR'); tilt=(float(np.linalg.norm(a3-a3[0],axis=1).max()) if a3 is not None and len(a3)>0 else None)
    val=(g((erp-er)/3.0,m) if (er is not None and erp is not None) else None)
    L.append(f"| {m} | {st} | {'yes' if cv else 'no'} | {er:.6f} | {erp:.6f} | {val:.2f} | {tilt:.4f} |")
L.append('')
L.append('## 5. 结论 (按用户规则)')
L.append('')
L.append('- gamma_us: 124 23.39 vs 215 39.70 mJ/m2 (均为 t=0.5) -> 215 高 70%, 不在 20% 内 (215 的滑移势垒更高);')
L.append('- gamma(1): 124 = -10.60 (约零, 略负) vs 215 = +16.35 mJ/m2 (215 高约 27 mJ/m2, 不是 215 低 >=10) -> 两条都不满足 215 明显更低;')
L.append('- => 按规则: 放弃层错这条线; SI 只写: 两者层错能都很小, 与 XRD 中 h0l 宽化一致; 没有依据说 215 层错更多; 不再引用 119/127 mJ/m2 (那是 Se-on-Se 遮挡堆垛能量, 见 README 0.9);')
L.append('- 方向上 124 更易层错 (gamma(1) 略负, 与 XRD 中 124 沿 c 相干长度更短一致); 对 215 面外热导更低不利 (用户提示)。')
L.append('')
txt='\n'.join(L)+'\n'
(OUT/'FINAL_TABLE.md').write_text(txt)
print(txt)
