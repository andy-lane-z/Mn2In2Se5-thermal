#!/usr/bin/env python3
'''215 几何核查: 3 个 vdW 隙各自的 (隙宽, 跨隙 Se-Se) (POSCAR & CONTCAR), POSCAR->CONTCAR 面内位移,
以及 用本点实测隙宽 的预期 Se-Se = sqrt(gap_meas^2 + L(t)^2) 残差.'''
import sys, numpy as np
from pathlib import Path
D = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('03_results/gsfe')
mat = sys.argv[2] if len(sys.argv) > 2 else 'Mn2In2Se5'
a = 4.029721 if mat == 'Mn2In2Se5' else 4.073949

def rd(p):
    L = p.read_text().splitlines()
    s = float(L[1].split()[0]); C = np.array([[float(x) for x in L[2+i].split()[:3]] for i in range(3)]) * s
    sp = L[5].split(); cnt = [int(x) for x in L[6].split()]
    q = 7
    if L[q].strip().lower().startswith('s'): q += 1
    mode = L[q].strip(); q += 1
    n = sum(cnt); pos = np.array([[float(x) for x in L[q+i].split()[:3]] for i in range(n)])
    frac = pos if mode.lower().startswith('d') else pos @ np.linalg.inv(C)
    spec = [e for e, cc in zip(sp, cnt) for _ in range(cc)]
    return C, frac % 1.0, spec

def L_of_t(t):
    a1 = np.array([a, 0.0]); a2 = np.array([-a/2, a*np.sqrt(3)/2])
    off = np.array([(2/3)*(1+t), (1/3)*(1+t)])
    best = 9e9
    for n1 in (-2, -1, 0, 1, 2):
        for n2 in (-2, -1, 0, 1, 2):
            best = min(best, float(np.linalg.norm((off + np.array([n1, n2])) @ np.vstack([a1, a2]))))
    return best

def gaps(C, frac, spec):
    c = C[2, 2]; z = frac[:, 2] * c
    zs = np.sort(z); gp = np.diff(np.r_[zs, zs[0] + c])
    res = []
    for k in np.argsort(gp)[-3:]:
        zt = zs[k]; zb = zs[(k + 1) % len(zs)]
        A = [i for i in range(len(spec)) if spec[i] == 'Se' and min(abs(z[i]-zt), c-abs(z[i]-zt)) < 1.0]
        B = [i for i in range(len(spec)) if spec[i] == 'Se' and min(abs(z[i]-zb), c-abs(z[i]-zb)) < 1.0]
        best = 9e9
        for i in A:
            for j in B:
                for n1 in (-1, 0, 1):
                    for n2 in (-1, 0, 1):
                        for n3 in (-1, 0, 1):
                            d = float(np.linalg.norm((frac[j] - frac[i] + np.array([n1, n2, n3])) @ C))
                            best = min(best, d)
        res.append((float(gp[k]), best))
    res.sort(key=lambda r: r[1])
    return res

print(f'=== {mat}: t | exp(unrelaxed) | POSCAR 3 gaps (gap, SeSe) | CONTCAR 3 gaps | in-plane max | relax-exp(cid:0)')
for k in range(9):
    P = D/f'{mat}_t{k}'/'POSCAR'; Cc = D/f'{mat}_t{k}'/'CONTCAR'
    if not P.exists(): continue
    Cp, fp, sp = rd(P)
    pos = gaps(Cp, fp, sp)
    line = f't{k/8:.3f}  L={L_of_t(k/8.0):.3f} | '
    line += 'P: ' + ' '.join(f'[{g:.3f},{s:.3f}]' for g, s in pos)
    if Cc.exists() and Cc.stat().st_size > 200:
        Cc_, fc, sc = rd(Cc)
        gc = gaps(Cc_, fc, sc)
        line += ' | C: ' + ' '.join(f'[{g:.3f},{s:.3f}]' for g, s in gc)
        if fp.shape == fc.shape:
            dcart = (fc - fp) @ Cc_
            line += f' | dxy={np.linalg.norm(dcart[:,:2],axis=1).max():.4f}'
        g_fault, s_fault = gc[0]
        exp_relax = float(np.sqrt(g_fault**2 + L_of_t(k/8.0)**2))
        line += f' | relax-exp={exp_relax:.3f} (res {s_fault-exp_relax:+.3f})'
    print(line)
