#!/usr/bin/env python3
'''跨周期检查 GSF 构型 (叠 3 个周期逐原子比较):
  要求: 每个周期只有 1 个位移跳变, 大小 = |t*s|, 位于 vdW 隙 (dZ 3.005 for 124 / 2.903 for 215);
        层内 dZ 处无跳变; t=1 跨隙最近 Se-Se 保持交错 (~3.6-3.8 A), 不能 ~3.0 A 叠 Se。
用法: python3 check_gsf.py POSCAR_t0 POSCAR_t [--quiet]
'''
import sys
import numpy as np
from pathlib import Path


def read_poscar(p):
    L = Path(p).read_text().splitlines()
    s = float(L[1].split()[0])
    C = np.array([[float(x) for x in L[2 + i].split()[:3]] for i in range(3)]) * s
    sp = L[5].split(); cnt = [int(x) for x in L[6].split()]
    q = 7
    if L[q].strip().lower().startswith('s'): q += 1
    q += 1
    n = sum(cnt)
    pos = np.array([[float(x) for x in L[q + i].split()[:3]] for i in range(n)]) @ C
    return C, pos, [e for e, k in zip(sp, cnt) for _ in range(k)]


def _min_img(f, C, lam=(0, 1, 2)):
    """in-plane nearest image of fractional vector f (2D/3D) w.r.t. a1,a2"""
    f = np.asarray(f, float)
    best = None; bn = None
    for n1 in (-1, 0, 1):
        for n2 in (-1, 0, 1):
            g = f.copy()
            g[0] += n1; g[1] += n2
            v = g @ C
            v[2] = 0.0
            d = float(np.linalg.norm(v))
            if best is None or d < best:
                best = d; bn = (n1, n2)
    return best, bn


def check(p0, p, quiet=False):
    C0, r0, sp = read_poscar(p0)
    C, rt, _ = read_poscar(p)
    n = len(r0)
    az = float(C0[2, 2])
    ts = C[2] - C0[2]
    full = float(np.linalg.norm(ts))
    # 3 个周期叠胞
    zs = []; ds = []
    for k in range(3):
        z = (r0[:, 2] + k * az)
        d = (rt - r0) + k * ts
        zs.append(z); ds.append(d)
    zs = np.concatenate(zs); ds = np.concatenate(ds)
    # 只取面内分量, mod 面内晶格 (a1,a2)
    nrm = np.cross(C0[0], C0[1]); nrm /= np.linalg.norm(nrm)
    dxy = ds - (ds @ nrm)[:, None] * nrm
    fr = dxy @ np.linalg.inv(C0)
    for i in range(len(fr)):
        _, bn = _min_img(fr[i], C0)
        fr[i, 0] += bn[0]; fr[i, 1] += bn[1]
    dxy = fr @ C0
    dxy -= (dxy @ nrm)[:, None] * nrm
    # 按 z 分平面
    order = np.argsort(zs)
    zs = zs[order]; dxy = dxy[order]; sp_s = [sp[i % n] for i in order]
    planes = []
    i = 0
    while i < len(zs):
        j = i + 1
        while j < len(zs) and zs[j] - zs[j - 1] < 1e-3: j += 1
        planes.append({'z': float(zs[i:j].mean()), 'd': dxy[i:j].mean(0), 'n': j - i,
                       'sp': sorted(set(sp_s[i:j]))})
        i = j
    # 逐平面位移一致性 & 相邻平面跳变
    jumps = []
    bad_inplane = []
    for k in range(len(planes) - 1):
        a = planes[k]; b = planes[k + 1]
        dz = b['z'] - a['z']
        dd = b['d'] - a['d']
        dd = dd - (dd @ nrm) * nrm
        # reduce mod in-plane lattice (nearest image)
        f = dd @ np.linalg.inv(C0)
        j, bn = _min_img(f, C0)
        dd = np.array([f[0] + bn[0], f[1] + bn[1], f[2]]) @ C0
        if j > 0.02:
            jumps.append({'z0': a['z'], 'z1': b['z'], 'dZ': dz, 'jump': j,
                          'sp': (a['sp'], b['sp'])})
    # 每周期跳变数: 3 周期应 3 个 (每个周期 1 个)
    ok = True; msgs = []
    # vdW 隙 dZ = t0 结构 z 方向最大层间隙
    _z0 = r0[:, 2] % az
    _zs = np.sort(_z0)
    _g = np.diff(np.r_[_zs, _zs[0] + az])
    vdw_expect = float(np.max(_g))
    # 每个周期内的跳变数 (3 周期叠胞内应为 3; t=0 为 0)
    n_jumps_expect = 0 if abs(full) < 1e-6 else 3
    if abs(full - 0.0) < 1e-6:
        # t=0: 无跳变
        if jumps:
            ok = False; msgs.append(f't=0 should have 0 jumps, got {len(jumps)}: {[(round(x["dZ"],3), round(x["jump"],3)) for x in jumps]}')
        else:
            msgs.append('t=0: 0 jumps OK')
    else:
        if len(jumps) != n_jumps_expect:
            ok = False; msgs.append(f'jumps in 3 periods = {len(jumps)} (expect {n_jumps_expect}): {[(round(x["dZ"],3), round(x["jump"],3)) for x in jumps]}')
        for x in jumps:
            if abs(x['jump'] - full) > 0.03:
                ok = False; msgs.append(f'jump {x["jump"]:.3f} != |t*s| {full:.3f} at dZ={x["dZ"]:.3f} ({x["sp"]})')
            if abs(x['dZ'] - vdw_expect) > 0.05:
                ok = False; msgs.append(f'jump at dZ={x["dZ"]:.3f} is NOT the vdW gap (expect ~{vdw_expect:.3f}) ({x["sp"]})')
        if ok:
            msgs.append(f'{len(jumps)} jumps, each {full:.3f} A at dZ~{vdw_expect:.3f} A (vdW gap) OK')
    # t=1: 跨隙最近 Se-Se
    sese = None
    if abs(full / max(1e-9, float(np.linalg.norm((2/3)*C0[0]+(1/3)*C0[1])))) - 1.0 < 1e-6:
        # find boundary Se planes (largest gap) in t config
        zt = rt[:, 2] % az
        order = np.argsort(zt); zz = zt[order]
        gaps = np.diff(np.r_[zz, zz[0] + az])
        k = int(np.argmax(gaps))
        ztop = zz[k]; zbot = zz[(k + 1) % len(zz)]
        A = [i for i in range(n) if sp[i] == 'Se' and abs(zt[i] - ztop) < 1e-3]
        B = [i for i in range(n) if sp[i] == 'Se' and abs(zt[i] - zbot) < 1e-3]
        best = 99.0
        for i in A:
            for j in B:
                for n1 in (-1, 0, 1):
                    for n2 in (-1, 0, 1):
                        for n3 in (-1, 0, 1):
                            dv = (rt[j] + np.array([n1, n2, n3]) @ C - rt[i])
                            best = min(best, float(np.linalg.norm(dv)))
        sese = best
        if not (3.4 <= sese <= 4.0):
            ok = False; msgs.append(f't=1 across-gap Se-Se = {sese:.3f} A (expect staggered 3.6-3.8, NOT ~3.0 overlap)')
        else:
            msgs.append(f't=1 across-gap Se-Se = {sese:.3f} A (staggered OK)')
    if not quiet or not ok:
        print(f'[{Path(p).parent.parent.name}/{Path(p).parent.name}] t*s={full:.4f} A: ' + ('PASS' if ok else 'FAIL'))
        for m in msgs: print('   ', m)
    return ok, full, jumps, sese


if __name__ == '__main__':
    ok, _, _, _ = check(sys.argv[1], sys.argv[2])
    sys.exit(0 if ok else 1)
