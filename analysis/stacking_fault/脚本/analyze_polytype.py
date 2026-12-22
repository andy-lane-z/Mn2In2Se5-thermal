#!/usr/bin/env python3
'''R / R' 对比 (用户 2026-12-22 指定): z 弛豫 (F F T) 与 ISIF=3 两组, 单位 每界面 mJ/m2 = dE/(3A), 与 GSF gamma(1) 同表.
先抓取 rprime/ 与 fullrelax/ 的小文件 (不拉 vasp.out), 再算.
'''
import subprocess, re, json, sys, numpy as np
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
RES=ROOT/'03_results'; OUT=ROOT/'04_results'
HOST='jzzn'; REMOTE='work/stacking_fault'
EV=1.602176634e-19
MATS=['MnIn2Se4','Mn2In2Se5']
A={'MnIn2Se4':0.8660254037844386*4.073949**2,'Mn2In2Se5':0.8660254037844386*4.029721**2}

def fetch():
    for s in ('rprime','fullrelax'):
        subprocess.run(['rsync','-az','-e','ssh -o BatchMode=yes',
            '--include=*/','--include=*/OSZICAR','--include=*/OUTCAR','--include=*/INCAR','--include=*/POSCAR','--include=*/CONTCAR','--include=*/KPOINTS','--exclude=*',
            f'{HOST}:{REMOTE}/{s}/', str(RES/f'{s}/')], check=False)

def e0(p):
    if not p.exists(): return None
    L=[l for l in p.read_text(errors='ignore').splitlines() if 'F=' in l and 'E0=' in l]
    if not L: return None
    m=re.search(r'E0=\s*([-0-9.E+]+)', L[-1]); return float(m.group(1)) if m else None

def conv(p_osz, p_out):
    if not p_out.exists(): return None
    return 'reached required accuracy' in p_out.read_text(errors='ignore')

def g(dE): return dE*EV/(A[cur]*1e-20)*1000.0

out={}
fetch()
for cur in MATS:
    gs=RES/'gsfe'; rp=RES/'rprime'; fr=RES/'fullrelax'
    e_t0=e0(gs/f'{cur}_t0'/'OSZICAR'); e_t8=e0(gs/f'{cur}_t8'/'OSZICAR')
    e_rz=e0(rp/f'{cur}_Rprime_zrelax'/'OSZICAR'); e_ri=e0(fr/f'{cur}_R_isif3'/'OSZICAR'); e_rpi=e0(fr/f'{cur}_Rprime_isif3'/'OSZICAR')
    d={'E_R_t0_eV':e_t0,'E_gsfe_t8_eV':e_t8,'E_Rprime_zrelax_eV':e_rz,'E_R_isif3_eV':e_ri,'E_Rprime_isif3_eV':e_rpi,
       'area_A2':A[cur],'converged':{},'gamma_mJ_m2':{}}
    for nm,p in (('t8',gs/f'{cur}_t8'),('Rprime_zrelax',rp/f'{cur}_Rprime_zrelax'),('R_isif3',fr/f'{cur}_R_isif3'),('Rprime_isif3',fr/f'{cur}_Rprime_isif3')):
        d['converged'][nm]=conv(p/'OSZICAR',p/'OUTCAR')
    if e_t0 is not None and e_t8 is not None:
        d['gamma_mJ_m2']['GSF_t8_gamma1']=round(g(e_t8-e_t0),2)
    if e_t0 is not None and e_rz is not None:
        d['dE_Rprime_minus_R_zrelax_meV_cell']=round((e_rz-e_t0)*1000,3)
        d['gamma_mJ_m2']['Rprime_zrelax_per_interface']=round(g((e_rz-e_t0)/3.0),2)
    if e_ri is not None and e_rpi is not None:
        d['dE_Rprime_minus_R_isif3_meV_cell']=round((e_rpi-e_ri)*1000,3)
        d['gamma_mJ_m2']['Rprime_vs_R_isif3_per_interface']=round(g((e_rpi-e_ri)/3.0),2)
    if e_t0 is not None and e_ri is not None:
        d['dE_R_isif3_minus_t0_meV_cell']=round((e_ri-e_t0)*1000,3)
    out[cur]=d
(OUT/'polytype.json').write_text(json.dumps(out,indent=1,ensure_ascii=False))
print(json.dumps(out,indent=1,ensure_ascii=False))
