#!/usr/bin/env python3
'''从 t0 弛豫后的 CONTCAR 生成刚性 t=0.125 (或任意 t) 构型:
  - 坐标取自 t0 CONTCAR (已弛豫, 原点已在 vdW 隙中点, 不再移动原点);
  - 选胞内层隙 z_gap (与 build_gsf 相同规则: 最大 3 个间隙中中点离 c/2 最近者);
  - z > z_gap 的整层原子笛卡尔平移 t*s (s=(2/3)a1+(1/3)a2);
  - c -> c + t*s; 写 POSCAR (F F T)。
用法: python3 build_rigid_from_contcar.py <t0_CONTCAR> <t> <outdir>
'''
import sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from build_gsf import read_poscar, write_poscar  # noqa: E402


def main():
    contcar, t, outdir = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    C, pos, sp, cnt = read_poscar(contcar)
    a, c = float(np.linalg.norm(C[0])), float(C[2, 2])
    order = np.argsort(pos[:, 2] % c)
    zs = pos[order, 2] % c
    gaps = np.diff(np.r_[zs, zs[0] + c])
    gidx = sorted(np.argsort(gaps)[-3:].tolist())
    mids = [zs[i] + gaps[i] / 2.0 for i in gidx]
    # 边界隙 (中点 ~0/~c) 排除: 取中点离 c/2 最近的内部隙 (与 build_gsf 同规则; 若最近的是边界隙则取另一个内部隙)
    cand = [k for k, m in zip(gidx, mids) if 0.15 < m < c - 0.15]
    k_gap = min(cand, key=lambda i: abs((zs[i] + gaps[i] / 2.0) - c / 2.0))
    z_gap = zs[k_gap] + gaps[k_gap] / 2.0
    s = (2.0 / 3.0) * C[0] + (1.0 / 3.0) * C[1]
    up = pos[:, 2] % c > z_gap
    pos_t = pos.copy()
    pos_t[up] += t * s
    Ct = C.copy(); Ct[2] = C[2] + t * s
    write_poscar(Path(outdir) / 'POSCAR',
                 f'RIGID t={t:.4f} from relaxed t0 CONTCAR ({Path(contcar).parent.name}): whole-layer Cartesian shift {t:.4f}*s; c->c+t*s',
                 Ct, pos_t, sp, cnt)
    print(f'rigid t={t:.4f}: z_gap={z_gap:.4f} A, shifted_atoms={int(up.sum())}/{len(pos)}, |t*s|={t*np.linalg.norm(s):.4f} A -> {Path(outdir) / "POSCAR"}')


if __name__ == '__main__':
    main()
