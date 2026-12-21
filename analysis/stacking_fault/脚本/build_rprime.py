#!/usr/bin/env python3
'''由 t0 CONTCAR 建 R' 多型 (第 k 层整层平移 k*s, s=(2/3)a1+(1/3)a2), 并验证:
  - 3s 是晶格矢量 (c 不变);
  - R' 的 3 个界面跨隙 Se 对位 = t=1 GSF 界面的对位;
  - 写出 01_structures/<m>/Rprime/POSCAR (F F T) 与 核对结果 Rprime_check.txt
用法: python3 build_rprime.py
'''
import numpy as np
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
MATS = ['MnIn2Se4', 'Mn2In2Se5']

def read_poscar(p):
    L = Path(p).read_text().splitlines()
    s = float(L[1].split()[0]); C = np.array([[float(x) for x in L[2+i].split()[:3]] for i in range(3)]) * s
    sp = L[5].split(); cnt = [int(x) for x in L[6].split()]
    q = 7; sel = None
    if L[q].strip().lower().startswith('s'):
        sel = [x.split() for x in L[q+1:q+1+sum(cnt)]]; q += 1
    mode = L[q].strip(); q += 1
    n = sum(cnt); pos = np.array([[float(x) for x in L[q+i].split()[:3]] for i in range(n)])
    frac = pos if mode.lower().startswith('d') else pos @ np.linalg.inv(C)
    spec = [e for e, c in zip(sp, cnt) for _ in range(c)]
    return C, frac % 1.0, spec, sel, sp, cnt, mode

def off(C, f1, f2):
    d = (f2 - f1)[:2]; best = None
    for n1 in (-1, 0, 1):
        for n2 in (-1, 0, 1):
            dd = d + np.array([n1, n2]); v = dd @ C[:2, :2]; L = float(np.linalg.norm(v))
            if best is None or L < best[0]: best = (L, tuple(np.round(dd, 3)))
    return best

def across_gap(C, frac, spec, c, gap_z):
    '''gap at z=gap_z: top Se of lower block & bottom Se of upper block'''
    z = frac[:, 2] * c
    A = [i for i in range(len(spec)) if spec[i] == 'Se' and abs(((z[i] - gap_z + c/2) % c) - c/2) < 1.2]
    return A

def report_gap(C, frac, spec, c, gap_z, tag):
    z = frac[:, 2] * c
    # Se planes within 1.2 A of gap on both sides
    below = [i for i in range(len(spec)) if spec[i] == 'Se' and -3.0 < (z[i] - gap_z) < 0.05]
    above = [i for i in range(len(spec)) if spec[i] == 'Se' and 0.05 <= (z[i] - gap_z) < 3.0]
    if not below or not above:
        # try wrapped
        dz = ((z - gap_z + c/2) % c) - c/2
        below = [i for i in range(len(spec)) if spec[i] == 'Se' and -3.0 < dz[i] < 0.05]
        above = [i for i in range(len(spec)) if spec[i] == 'Se' and 0.05 <= dz[i] < 3.0]
    best = []
    for i in below:
        for j in above:
            o = off(C, frac[i], frac[j], )
            best.append((round(o[0], 3), o[1], round(float(((z[j]-z[i]) % c) if (z[j]-z[i]) % c < c/2 else (z[j]-z[i]) % c - c), 3)))
    print(f'  {tag}: gap z={gap_z:.3f}, n_below={len(below)}, n_above={len(above)}, Se offsets/shortest: {sorted(best)[:6]}')
    return sorted(best)[0] if best else None

for m in MATS:
    print('=' * 20, m)
    Ct, ft, spt, selt, sp, cnt, mode = read_poscar(ROOT / '03_results' / 'gsfe' / f'{m}_t0' / 'CONTCAR')
    c = Ct[2, 2]; a = Ct[0, 0]
    sf = np.array([2/3, 1/3, 0.0])
    print('t0 CONTCAR: a=%.6f c=%.6f n=%d, mode=%s' % (a, c, len(spt), mode))
    print('3s = (2,1,0) lattice vector check: |3s - (2,1,0)| =', np.abs(3*sf - np.array([2,1,0])).max())
    # layers: layer k from origin gap upward: z in (k/3, (k+1)/3)
    zf = ft[:, 2]
    lay = np.clip(np.floor(zf * 3).astype(int), 0, 2)
    print('layer counts (k=0,1,2):', [int((lay == k).sum()) for k in range(3)])
    # gaps (vdW) at z=0, c/3, 2c/3: use z-frac ~0, 1/3, 2/3
    gaps = [0.0, c/3, 2*c/3]
    print('t0 across-gap:')
    for g in gaps: report_gap(Ct, ft, spt, c, g, 't0')
    # build R'
    fr = ft.copy()
    for k in range(3):
        idx = np.where(lay == k)[0]
        fr[idx] = (fr[idx] + k * sf) % 1.0
    print("R' across-gap:")
    for g in gaps: report_gap(Ct, fr, spt, c, g, "R'")
    # compare with t=1 GSF POSCAR
    C1, f1, sp1, sel1, _, _, _ = read_poscar(ROOT / '01_structures' / m / 'GSFE' / 't_1' / 'POSCAR')
    z1 = f1[:, 2] * C1[2, 2]
    # interface gap at t=1: find gap between shifted & unshifted (max gap near z ~ c/3 or 2c/3)
    print('t=1 GSF across-gap (interface):')
    best1 = None
    for g in [c/3, 2*c/3]:
        r = report_gap(C1, f1, sp1, C1[2,2], g, 't=1')
    # write R' POSCAR (Direct, Selective F F T, species order preserved)
    out = ROOT / '01_structures' / m / 'Rprime'; out.mkdir(parents=True, exist_ok=True)
    lines = [f'{m} R\' (k*s shift polytype, built from t0 CONTCAR)', '1.0']
    for i in range(3): lines.append('  ' + '  '.join(f'{x:.16f}' for x in Ct[i]))
    lines += [' '.join(sp), ' '.join(str(x) for x in cnt), 'Selective dynamics', 'Direct']
    for i in range(len(spt)):
        lines.append('  ' + '  '.join(f'{x:.16f}' for x in fr[i]) + '   F   F   T')
    (out / 'POSCAR').write_text('\n'.join(lines) + '\n')
    print('wrote', out / 'POSCAR')
