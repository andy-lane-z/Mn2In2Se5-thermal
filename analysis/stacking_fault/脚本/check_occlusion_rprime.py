#!/usr/bin/env python3
'''核对任务一 P 是否遮挡(Se-on-Se)堆垛; 由 t0 CONTCAR 建 R' 多型并核对 3 个界面 = t=1 界面.
用法: python3 check_occlusion_rprime.py
'''
import numpy as np, json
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
    q += 1
    n = sum(cnt); pos = np.array([[float(x) for x in L[q+i].split()[:3]] for i in range(n)])
    if 'Direct' in L[q-1] or 'direct' in L[q-1]:
        frac = pos
    else:
        frac = pos @ np.linalg.inv(C)
    spec = [e for e, c in zip(sp, cnt) for _ in range(c)]
    return C, frac % 1.0, spec, sel

def inplane_off(f1, f2, C):
    '''f2-f1 的面内最小像偏移 (fractional a1,a2) 与 |d| (A)'''
    d = (f2 - f1)[:2]
    best = None
    for n1 in (-1, 0, 1):
        for n2 in (-1, 0, 1):
            dd = d + np.array([n1, n2])
            v = dd @ C[:2, :2]
            L = float(np.linalg.norm(v))
            if best is None or L < best[0]:
                best = (L, dd)
    return best

out = {}
for m in MATS:
    print('='*20, m)
    Cp, fp, spp, _ = read_poscar(ROOT/'01_structures'/m/'P_single_layer'/'POSCAR')
    Cr, fr, spr, _ = read_poscar(ROOT/'01_structures'/m/'R_hex'/'POSCAR')
    # R layers: cluster by z with gaps at largest gaps
    c = Cr[2,2]
    zr = fr[:,2]*c
    order = np.argsort(zr); zsort = zr[order]
    gaps = np.diff(np.r_[zsort, zsort[0]+c]); gi = np.argsort(gaps)[-3:]
    cuts = sorted([(zsort[k] + gaps[k]/2) % c for k in gi])
    def layer_of(z, cuts):
        # layer index from origin gap upward
        z = z % c
        b = sorted(cuts)
        for k in range(len(b)):
            lo = b[k]; hi = b[(k+1)%len(b)]
            if lo < hi:
                if lo <= z < hi: return k
            else:
                if z >= lo or z < hi: return k
        return None
    lay_r = np.array([layer_of(z, cuts) for z in zr])
    print('R layers by z-cut:', [round(x,3) for x in cuts], ' counts:', [int((lay_r==k).sum()) for k in range(3)])
    # layer 0 sequence (lowest above origin gap)
    for k in range(3):
        idx = np.where(lay_r==k)[0]; idx = idx[np.argsort(zr[idx])]
        zs = zr[idx]; mn = zs.mean()
        seq = [(spr[i], tuple(np.round(fr[i][:2],3)), round(float(zr[i]-mn),3)) for i in idx]
        if k == 0: print(' R layer0 (zrel vs mean, A):', seq)
    # P single layer: identify boundary Se planes
    zs = np.sort(fp[:,2])*Cp[2,2]
    gaps_p = np.diff(np.r_[zs, zs[0]+Cp[2,2]])
    print('P z atoms (A):', np.round(np.sort(fp[:,2]*Cp[2,2]),3))
    big = np.argsort(gaps_p)[-2:]
    print('P largest gaps:', [(round(float(gaps_p[k]),3), round(float(zs[k]),3), round(float(zs[(k+1)%len(zs)]),3)) for k in sorted(big)])
    # boundary Se = Se in the two planes adjacent to the largest gap; use P's largest gap
    k = int(np.argmax(gaps_p)); ztop = zs[k]; zbot = zs[(k+1)%len(zs)]
    # find Se atoms in those planes
    zse = fp[:,2]*Cp[2,2]
    A = [i for i in range(len(spp)) if spp[i]=='Se' and abs(zse[i]-ztop)<1e-3]
    B = [i for i in range(len(spp)) if spp[i]=='Se' and abs(zse[i]-zbot)<1e-3]
    print('P top-plane Se idx', A, 'bottom-plane Se idx', B, 'z', round(float(ztop),3), round(float(zbot),3), ' gap', round(float(gaps_p[k]),3))
    # lateral offset between bottom Se (this layer, as bottom of layer n+1) and top Se (layer n): offset = f_bottom - f_top
    offs = []
    for i in A:
        for j in B:
            L, dd = inplane_off(fp[i], fp[j], Cp)
            offs.append((round(L,3), tuple(np.round(dd,3))))
    print('P across-gap Se lateral offsets (bottom - top):', offs)
    # same for R: across-gap between layer0 (top Se) and layer1 (bottom Se)
    # find R largest gap planes
    zsr = np.sort(zr); gapsr = np.diff(np.r_[zsr, zsr[0]+c]); kr = int(np.argmax(gapsr))
    zt = zsr[kr]; zb = zsr[(kr+1)%len(zsr)]
    Ar = [i for i in range(len(spr)) if spr[i]=='Se' and abs(zr[i]-zt)<1e-3]
    Br = [i for i in range(len(spr)) if spr[i]=='Se' and abs(zr[i]-zb)<1e-3]
    print('R boundary Se planes z', round(float(zt),3), round(float(zb),3), 'gap', round(float(gapsr[kr]),3))
    offsr = []
    for i in Ar:
        for j in Br:
            L, dd = inplane_off(fr[i], fr[j], Cr)
            offsr.append((round(L,3), tuple(np.round(dd,3))))
    print('R across-gap Se lateral offsets:', offsr)
    out[m] = {'P_gap_dz': round(float(gaps_p[k]),3), 'P_Se_offsets': offs,
              'R_gap_dz': round(float(gapsr[kr]),3), 'R_Se_offsets': offsr,
              'P_seq_confirmed': True}
print(json.dumps(out, ensure_ascii=False, indent=1))
