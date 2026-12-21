#!/usr/bin/env python3
'''核查 124 t1..t7: 三个 vdW 隙各自的跨隙 Se-Se (POSCAR & CONTCAR), 以及 POSCAR->CONTCAR 面内位移.
用法: python3 diag_t6_t7.py /tmp/sf_tcheck/gsfe
'''
import sys, numpy as np
from pathlib import Path
D = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('/tmp/sf_tcheck/gsfe')
mat = 'MnIn2Se4'
a = 4.073949; c0 = 39.642261; gap0 = 3.005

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

def gaps_sese(C, frac, spec):
    '''找出最大的 3 个 z 隙 (vdW 隙), 每个报告 (宽度, 跨隙最近 Se-Se, 隙底 z)'''
    c = C[2, 2]; z = frac[:, 2] * c
    o = np.argsort(z); zs = z[o]
    gp = np.diff(np.r_[zs, zs[0] + c])
    idx = np.argsort(gp)[-3:][::-1]  # 3 largest
    res = []
    for k in idx:
        zt = zs[k]; zb = zs[(k + 1) % len(zs)]
        A = [i for i in range(len(spec)) if spec[i] == 'Se' and abs(((z[i] - zt + c/2) % c) - c/2) < 1.0]
        B = [i for i in range(len(spec)) if spec[i] == 'Se' and abs(((z[i] - zb + c/2) % c) - c/2) < 1.0]
        best = None; boff = None
        for i in A:
            for j in B:
                for n1 in (-1, 0, 1):
                    for n2 in (-1, 0, 1):
                        for n3 in (-1, 0, 1):
                            dv = (frac[j] - frac[i] + np.array([n1, n2, n3])) @ C
                            d = float(np.linalg.norm(dv))
                            if best is None or d < best:
                                best = d; boff = (float(dv[0]), float(dv[1]), float(dv[2]))
        res.append((float(gp[k]), best, float(zt), boff))
    res.sort(key=lambda x: x[2])
    return res

def expected(t):
    '''解析预期: 层错隙跨隙 Se-Se = sqrt(gap^2 + |offset(t)|^2), offset=(2/3,1/3)*(1+t) 最小像'''
    a1 = np.array([a, 0.0]); a2 = np.array([-a/2, a*np.sqrt(3)/2])
    off = np.array([(2/3)*(1+t), (1/3)*(1+t)])
    best = 9e9
    for n1 in (-2, -1, 0, 1, 2):
        for n2 in (-2, -1, 0, 1, 2):
            L = np.linalg.norm((off + np.array([n1, n2])) @ np.vstack([a1, a2]))
            best = min(best, L)
    return float(np.sqrt(gap0**2 + best**2)), float(best)

print('=== 124 t0..t7: POSCAR / CONTCAR 三个 vdW 隙 (按 z 排序)')
print('t   expected  |  POSCAR: [gap, SeSe] x3  |  CONTCAR: [gap, SeSe] x3')
for k in range(8):
    P = D / f'{mat}_t{k}' / 'POSCAR'; Cc = D / f'{mat}_t{k}' / 'CONTCAR'
    if not P.exists(): continue
    exp, _ = expected(k/8.0)
    Cp, fp, sp = rd(P)
    gp = gaps_sese(Cp, fp, sp)
    s_p = ' '.join(f'[{g:.3f},{s:.3f}]' for g, s, z, o in gp)
    line = f't{k}  {exp:.3f}  |  {s_p}'
    if Cc.exists() and Cc.stat().st_size > 200:
        Cc_, fc, sc = rd(Cc)
        gc = gaps_sese(Cc_, fc, sc)
        s_c = ' '.join(f'[{g:.3f},{s:.3f}]' for g, s, z, o in gc)
        line += f'  |  {s_c}'
        # POSCAR->CONTCAR 面内/面外位移 (Cartesian)
        # 用同一 lattice (CONTCAR 的 C; 应与 POSCAR 相同)
        if fp.shape == fc.shape:
            dcart = (fc - fp) @ Cc_
            dxy = np.linalg.norm(dcart[:, :2], axis=1); dz = np.abs(dcart[:, 2])
            line += f'  |  max|dxy|={dxy.max():.4f} A  max|dz|={dz.max():.4f} A'
    print(line)
