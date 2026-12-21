#!/usr/bin/env python3
'''建正确的 GSF 层错胞 (纯 numpy):
  1) 原点移到某 vdW 隙中点 (所有原子沿 c 平移 + wrap), 保证无层跨胞边界;
  2) 选胞内另一层隙 z_gap, 把 z > z_gap 的整层原子在笛卡尔坐标里刚体平移 t*s, s=(2/3)a1+(1/3)a2;
  3) c -> c + t*s (倾斜胞, 每胞只有一个层错);
  输出 POSCAR (Selective dynamics, 全部 F F T, Direct).
用法: python3 build_gsf.py <R_hex_POSCAR> <t> <outdir>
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
    return C, pos, sp, cnt


def write_poscar(path, title, C, pos, sp, cnt):
    frac = pos @ np.linalg.inv(C)
    frac[:, :2] %= 1.0
    lines = [title, '   1.0000000000000000']
    for v in C: lines.append('  ' + '  '.join(f'{x:20.14f}' for x in v))
    lines.append('  ' + '  '.join(sp))
    lines.append('  ' + '  '.join(str(c) for c in cnt))
    lines.append('Selective dynamics'); lines.append('Direct')
    for f in frac:
        lines.append('  ' + '  '.join(f'{x:20.14f}' for x in f) + '   F   F   T')
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text('\n'.join(lines) + '\n')


def main():
    rhex, t, outdir = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    C, pos, sp, cnt = read_poscar(rhex)
    n = len(pos)
    a, c = float(np.linalg.norm(C[0])), float(C[2, 2])
    # z 方向平面与间隙
    order = np.argsort(pos[:, 2] % c)
    zs = (pos[order, 2] % c)
    gaps = np.diff(np.r_[zs, zs[0] + c])
    # 3 个最大间隙 = vdW 隙 (取排序后前 3)
    gidx = sorted(np.argsort(gaps)[-3:].tolist())
    # ---- 1) 原点移到第 0 个 vdW 隙中点: 位于 z_sorted[gidx[0]] 与 z_sorted[gidx[0]+1] 之间
    g0 = gidx[0]
    z_mid = zs[g0] + gaps[g0] / 2.0
    znew = (pos[:, 2] - z_mid) % c
    # 取最小者原点一致: 之后 z in [0, c)
    pos = pos.copy(); pos[:, 2] = znew
    # ---- 重新找间隙 (在移原点后的次序下), 选胞内另一个间隙 z_gap: 离 c/2 最近的那个 (的两个)
    order = np.argsort(pos[:, 2])
    zs = pos[order, 2]
    gaps = np.diff(np.r_[zs, zs[0] + c])
    gidx = sorted(np.argsort(gaps)[-3:].tolist())
    # 内部间隙: 不在 0 附近 (即 z 间隙中点不与 0/c 重合): 取中点离 c/2 最近者
    mids = [zs[i] + gaps[i] / 2.0 for i in gidx]
    k_gap = int(np.argmin([abs(m - c / 2.0) for m in mids]))
    z_gap = zs[gidx[k_gap]] + gaps[gidx[k_gap]] / 2.0
    # ---- 2) 刚体平移: z > z_gap 的原子 (整层) 平移 t*s
    s = (2.0 / 3.0) * C[0] + (1.0 / 3.0) * C[1]
    up = pos[:, 2] > z_gap
    pos_t = pos.copy()
    pos_t[up] += t * s
    # ---- 3) c -> c + t*s; 用倾斜胞写分数坐标 z 保持原值, xy 依倾斜修正
    Ct = C.copy(); Ct[2] = C[2] + t * s
    write_poscar(Path(outdir) / 'POSCAR',
                 f'{Path(rhex).parent.parent.name} GSFE t={t:.4f} (build_gsf: origin at vdW gap mid; rigid whole-layer shift {t:.4f}*s; tilted c)',
                 Ct, pos_t, sp, cnt)
    # 统计
    lift = int(up.sum())
    print(f't={t:.4f}: z_mid_origin={z_mid:.4f} A, z_gap={z_gap:.4f} A, shifted_atoms={lift}/{n}, |t*s|={t*np.linalg.norm(s):.4f} A')


if __name__ == '__main__':
    main()
