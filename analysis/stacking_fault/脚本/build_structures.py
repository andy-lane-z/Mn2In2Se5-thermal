#!/usr/bin/env python3
'''构建 MnIn2Se4 / Mn2In2Se5 的堆垛层错结构 (R-3m 原胞 -> P-3m1 单层, 3层六方惯用胞, GSFE 倾斜胞).

输入: 01_structures/<mat>/R_primitive/POSCAR  (已弛豫 R-3m 原胞: MnIn2Se4 7 原子, Mn2In2Se5 9 原子)
输出:
  01_structures/<mat>/R_hex/POSCAR            3 层六方惯用胞 (21 / 27 原子, spglib 标准设置)
  01_structures/<mat>/P_single_layer/POSCAR   1 层 P-3m1 (沿 c 直接对齐)
  01_structures/<mat>/GSFE/t_<k>/POSCAR       9 个倾斜胞 (选择性动力学: 只弛豫 z)
  01_structures/结构检查.json

做法:
  * R_primitive -> R-3m 六方惯用胞: spglib.standardize_cell(to_primitive=False, no_idealize=False).
  * 按 z 方向最大的层间隙 (范德华间隙) 把 3 层分开; 层心 = 该层 Mn 的 z (环状平均);
    用 Mn 的面内位移 (按层内相对高度匹配) 定出相邻层相对位移 s_AB.
  * P-3m1: 取最下面一层 (layer0) 放进 a1,a2,c/3 的 1 层胞 (z_P = 3*z_hex mod 1), 其余层 = 直接对齐.
  * GSFE: 选 layer0 与 layer1 之间的范德华间隙; 上方两层 (layer1, layer2) 整体刚性平移 t*Delta0, 同时
    c' = c + t*Delta0; 上层原子的分数坐标为 (x + t(1-z)*Dx, y + t(1-z)*Dy, z), 下层不变.
    Delta0 = (-s_AB) mod 1 (使 t=1 时界面上层与下层直接对齐 = P); 优先 (1/3,2/3), 否则用 (2/3,1/3).
    t = 0, 1/8, ..., 1 共 9 点; POSCAR 带 Selective dynamics (F F T).
'''
import json
from pathlib import Path
import numpy as np
import spglib

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
MATS = ('MnIn2Se4', 'Mn2In2Se5')
NS = 9  # 9 个平移点 t = 0..1


def read_poscar(path):
    lines = Path(path).read_text().splitlines()
    title = lines[0]
    scale = float(lines[1].split()[0])
    lat = np.array([[float(x) for x in lines[2+i].split()[:3]] for i in range(3)]) * scale
    tok = lines[5].split()
    if all(t.replace('-', '').replace('.', '').isdigit() for t in tok):
        species = None; counts = [int(x) for x in tok]; p = 6
    else:
        species = tok; counts = [int(x) for x in lines[6].split()]; p = 7
    if lines[p].strip().lower().startswith('s'):
        p += 1
    assert lines[p].strip().lower().startswith('d'), lines[p]
    p += 1
    n = sum(counts)
    coords = np.array([[float(x) for x in lines[p+i].split()[:3]] for i in range(n)])
    return title, lat, species, counts, coords


def write_poscar(path, title, lat, species, counts, coords, selective=False):
    out = [title, '   1.0000000000000000']
    for v in lat:
        out.append('  ' + '  '.join(f'{x:20.14f}' for x in v))
    out.append('  ' + '  '.join(species))
    out.append('  ' + '  '.join(str(c) for c in counts))
    if selective:
        out.append('Selective dynamics')
    out.append('Direct')
    for c in coords:
        s = '  ' + '  '.join(f'{x:20.14f}' for x in c)
        if selective:
            s += '   F   F   T'
        out.append(s)
    out.append('')
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text('\n'.join(out) + '\n')


def spg(lat, coords, numbers):
    numbers = list(numbers)
    if len(numbers) and isinstance(numbers[0], str):
        uniq = sorted(set(numbers))
        numbers = [uniq.index(x) + 1 for x in numbers]
    return spglib.get_symmetry_dataset((lat, coords, numbers), symprec=1e-5)


def wrap(v):
    return (np.asarray(v) % 1.0 + 1.0) % 1.0


def main():
    report = {}
    for mat in MATS:
        d = ROOT / '01_structures' / mat
        title, lat, species, counts, coords = read_poscar(d / 'R_primitive' / 'POSCAR')
        nums = []
        for i, (sp, c) in enumerate(zip(species, counts)):
            nums += [i + 1] * c
        nat = sum(counts)
        ds0 = spg(lat, coords, nums)
        cell = spglib.standardize_cell((lat, coords, nums), to_primitive=False,
                                       no_idealize=False, symprec=1e-5)
        lat_h, pos_h, num_h = np.array(cell[0]), np.array(cell[1]), np.array(cell[2])
        elem_of_num = {i + 1: species[i] for i in range(len(species))}
        sp_h = [elem_of_num[int(n)] for n in num_h]
        # spglib 的 std 原子顺序是逐层交错的 (如 Mn,Mn,In,In,Se*5 每层), 写 POSCAR 必须按元素分组 (Mn, In, Se)
        ord_h = []
        for e in species:
            ord_h += [j for j, s in enumerate(sp_h) if s == e]
        pos_h = pos_h[ord_h]
        sp_h = [sp_h[j] for j in ord_h]
        counts_h = [sum(1 for s in sp_h if s == e) for e in species]
        nat_h = len(pos_h)
        assert nat_h == 3 * nat, (nat_h, nat)
        ds_h = spg(lat_h, pos_h, sp_h)
        a_hex = float(np.linalg.norm(lat_h[0]))
        c_hex = float(lat_h[2, 2])
        z = pos_h[:, 2] % 1.0
        # ---- 分层: z 方向最大的 3 个间隙 = 范德华间隙
        order = np.argsort(z); zs = z[order]; n = len(zs)
        zz = np.concatenate([zs, zs + 1.0]); gaps = np.diff(zz)
        gl = sorted([(gaps[i], i) for i in range(n)], reverse=True)
        gap_idx = sorted([i for g, i in gl[:3]])
        layer_of = np.full(n, -1, dtype=int)
        for k in range(3):
            i0 = gap_idx[k]; i1 = gap_idx[(k + 1) % 3] + (n if k == 2 else 0)
            for j in range(i0 + 1, i1 + 1):
                layer_of[j % n] = k
        layers = [order[layer_of == k] for k in range(3)]
        # 层心 = 该层 Mn 的 z 环状平均
        centers = []
        for k in range(3):
            zm = z[[i for i in layers[k] if sp_h[i] == 'Mn']]
            c = np.angle(np.mean(np.exp(2j * np.pi * zm))) / (2 * np.pi) % 1.0
            centers.append(float(c))
        zrel = np.array([(z[i] - centers[layer_of[np.where(order == i)[0][0]]] + 0.5) % 1.0 - 0.5
                         for i in range(n)])
        # 层内相对高度匹配 -> 相邻层相对面内位移 (用 Mn)
        def mn_pairs(k):
            idx = [i for i in layers[k] if sp_h[i] == 'Mn']
            idx.sort(key=lambda i: zrel[i])
            return idx
        mn0 = mn_pairs(0)
        def shift_between(k, base):
            for i in base:
                for j in mn_pairs(k):
                    if abs(zrel[j] - zrel[i]) < 1e-3:
                        return wrap(pos_h[j, :2] - pos_h[i, :2])
            raise RuntimeError('no matched Mn')
        sh1 = shift_between(1, mn0); sh2 = shift_between(2, mn0)
        adj = [sh1, wrap(sh2 - sh1), wrap(-sh2)]
        same = lambda u, v: np.abs(((u - v) + 0.5) % 1.0 - 0.5).max() < 1e-3
        adj_equal = all(same(a, sh1) for a in adj)
        # ---- GSFE 平移方向 (用户 2026-12-21 更正):
        #   正确方向 (2/3, 1/3, 0)  [R -> P 堆垛];  旧方向 (1/3, 2/3, 0) 是 Se-Se 重叠方向, 仅作参考.
        #   注意: 两者在 t<=0.25 小位移段等价 (简谐区).
        cand1 = np.array([1/3, 2/3]); cand2 = np.array([2/3, 1/3])
        target = wrap(-sh1)
        dirs = [('GSFE', cand2, '2/3,1/3 (correct, R->P)'),
                ('GSFE_se_overlap', cand1, '1/3,2/3 (Se-Se overlap direction)')]
        assert same(cand1, target) or same(cand2, target)

        def min_pair_dist(lat, pos, idxA, idxB):
            best = 99.0
            for i in idxA:
                for j in idxB:
                    for n1 in (-1, 0, 1):
                        for n2 in (-1, 0, 1):
                            for n3 in (-1, 0, 1):
                                dv = (pos[j] + np.array([n1, n2, n3]) - pos[i]) @ lat
                                best = min(best, float(np.linalg.norm(dv)))
            return best

        # 跨间隙 Se-Se 距离 (P 弛豫好的结构): 取 z 方向最大的层间隙 (范德华间隙), 其上下两个原子面之间的最近 Se-Se
        def p_across_gap_sese(mat_name):
            pc = ROOT / '03_results' / 'task1' / f'{mat_name}_P_relax' / 'CONTCAR'
            if not pc.exists():
                return None
            _t, Lt, sp_t, cnt_t, x_t = read_poscar(pc)
            sp_list = [e for e, c in zip(sp_t, cnt_t) for _ in range(c)]
            zt = x_t[:, 2] % 1.0
            order = np.argsort(zt); zs = zt[order]
            zz = np.concatenate([zs, zs + 1.0])
            gaps = np.diff(zz)
            k = int(np.argmax(gaps[:len(zs)]))  # 最大间隙: 上平面在 order[k], 下平面在 order[k+1]
            top_i = order[k]; bot_i = order[(k + 1) % len(zs)]
            ztop = zt[top_i]; zbot = zt[bot_i]
            A = [i for i, s in enumerate(sp_list) if s == 'Se' and abs(zt[i] - ztop) < 1e-3]
            B = [i for i, s in enumerate(sp_list) if s == 'Se' and abs(zt[i] - zbot) < 1e-3]
            if not A or not B:
                return None
            d = min_pair_dist(Lt, x_t, A, B)
            return {'a_A': float(np.linalg.norm(Lt[0])), 'c_A': float(Lt[2, 2]),
                    'across_gap_SeSe_A': round(d, 4),
                    'gap_vertical_A': round(float(gaps[k] * Lt[2, 2]), 4),
                    'n_top_Se': len(A), 'n_bottom_Se': len(B),
                    'top_z': round(float(ztop), 4), 'bot_z': round(float(zbot), 4)}
        # ---- P-3m1 单层胞: 取 layer 0
        idx0 = layers[0]
        lat_P = np.array([lat_h[0], lat_h[1], lat_h[2] / 3.0])
        pos_P = pos_h[idx0].copy()
        pos_P[:, 2] = (3.0 * pos_P[:, 2]) % 1.0
        sp_P = [sp_h[i] for i in idx0]
        ordP = []
        for e in species:
            ordP += [j for j, s in enumerate(sp_P) if s == e]
        pos_P = pos_P[ordP]; sp_P = [sp_P[j] for j in ordP]
        counts_P = [sum(1 for s in sp_P if s == e) for e in species]
        assert sum(counts_P) == nat
        ds_P = spg(lat_P, pos_P, sp_P)
        # Mn-Se 最近邻键长 (P vs R) 对比: 同一层几何应一致
        def mn_se(l, p, sp):
            out = []
            for i in range(len(p)):
                if sp[i] != 'Mn':
                    continue
                ds = []
                for j in range(len(p)):
                    if sp[j] != 'Se':
                        continue
                    for n1 in (-1, 0, 1):
                        for n2 in (-1, 0, 1):
                            for n3 in (-1, 0, 1):
                                dv = (p[j] + np.array([n1, n2, n3]) - p[i]) @ l
                                ds.append(float(np.linalg.norm(dv)))
                ds.sort()
                out.append([round(x, 4) for x in ds[:6]])
            return out
        mn_se_R = mn_se(lat, coords, nums if not isinstance(nums[0], str) else [elem_of_num[i] for i in nums])
        mn_se_R = mn_se(lat, coords, [species[i] for i in range(len(species)) for _ in range(counts[i])])
        mn_se_P = mn_se(lat_P, pos_P, sp_P)
        # ---- 写结构
        write_poscar(d / 'R_hex' / 'POSCAR',
                     f'{mat} R-3m hex conventional (3 layers, spglib standard); a={a_hex:.4f} c={c_hex:.4f}',
                     lat_h, species, counts_h, pos_h)
        write_poscar(d / 'P_single_layer' / 'POSCAR',
                     f'{mat} P-3m1 single layer (1 layer, direct stacking); a={a_hex:.4f} c={c_hex/3:.4f}',
                     lat_P, species, counts_P, pos_P)
        up = sorted(list(layers[1]) + list(layers[2]))
        low = sorted(list(layers[0]))
        ts = np.arange(NS) / (NS - 1.0)
        boundary_low = [i for i in layers[0] if sp_h[i] == 'Se' and zrel[i] > 0.12]
        boundary_up = [i for i in layers[1] if sp_h[i] == 'Se' and zrel[i] < -0.12]
        gsfe_meta = {}
        for dname, D0, dir_note in dirs:
            pts = []
            for it, t in enumerate(ts):
                lat_t = lat_h.copy()
                lat_t[2] = lat_h[2] + t * (D0[0] * lat_h[0] + D0[1] * lat_h[1])
                pos_t = pos_h.copy()
                for i in up:
                    zz_ = pos_t[i, 2]
                    pos_t[i, 0] += t * (1.0 - zz_) * D0[0]
                    pos_t[i, 1] += t * (1.0 - zz_) * D0[1]
                write_poscar(d / dname / f't_{it}' / 'POSCAR',
                             f'{mat} GSFE t={t:.4f} (9-point, shift {dir_note}, tilted c)',
                             lat_t, species, counts_h, pos_t, selective=True)
                chk = None
                if abs(t - 1.0) < 1e-9:
                    # 界面 = layer0 (下) / layer1 (上, 紧邻界面的那一层)
                    err = 0.0; ncmp = 0
                    for i in layers[1]:
                        for j in low:
                            if sp_h[i] != sp_h[j] or abs(zrel[i] - zrel[j]) > 1e-3:
                                continue
                            dfrac = wrap(pos_h[i, :2] + D0 - pos_h[j, :2])
                            dfrac = (dfrac + 0.5) % 1.0 - 0.5
                            err = max(err, float(np.linalg.norm(dfrac @ lat_h[:2, :2]))); ncmp += 1
                    # 跨间隙最近 Se-Se (界面上方边界 Se 与下方边界 Se)
                    sese = min_pair_dist(lat_t, pos_t, boundary_low, boundary_up)
                    ds_t1 = spg(lat_t, pos_t, sp_h)
                    chk = {'atoms_compared': ncmp, 'max_inplane_misalign_A': round(err, 4),
                           'across_gap_SeSe_A': round(sese, 4),
                           't1_spglib_number': int(ds_t1.number), 't1_international': ds_t1.international,
                           'interface_rel_shift_frac': [round(float(x), 4) for x in wrap(sh1 + D0)]}
                pts.append({'t': float(t), 'dir': f't_{it}', 'check_t1': chk})
            gsfe_meta[dname] = pts
        # 跨间隙 Se-Se 参考值: t=0 (R 堆垛) 与 P 弛豫后
        t0_sese = None
        for dname, D0, dir_note in dirs:
            p0 = read_poscar(d / dname / 't_0' / 'POSCAR')
            t0_sese = round(min_pair_dist(p0[1], p0[4], boundary_low, boundary_up), 4)
        p_rel = p_across_gap_sese(mat)
        vdw_gap_A = [float(gaps[i] * c_hex) for i in sorted(gap_idx)]
        report[mat] = {
            'R_primitive': {'natoms': int(nat), 'spglib_number': int(ds0.number),
                            'international': ds0.international, 'a_A': a_hex, 'c_A': c_hex},
            'R_hex': {'natoms': int(nat_h), 'spglib_number': int(ds_h.number),
                      'international': ds_h.international, 'a_A': a_hex, 'c_A': c_hex,
                      'volume_A3': float(abs(np.linalg.det(lat_h)))},
            'P_single_layer': {'natoms': int(sum(counts_P)), 'spglib_number': int(ds_P.number),
                               'international': ds_P.international, 'a_A': a_hex, 'c_A': c_hex / 3,
                               'volume_A3': float(abs(np.linalg.det(lat_P)))},
            'layers': {'n_per_layer': [int(len(layers[k])) for k in range(3)],
                       'centers_z_frac': [float(c) for c in centers],
                       'vdw_gap_z_bottom_frac': [float(zs[i]) for i in gap_idx],
                       'vdw_gap_A': vdw_gap_A},
            'stacking': {'s_AB_frac': [float(x) for x in sh1],
                         'shift_1_to_2_frac': [float(x) for x in adj[1]],
                         'shift_2_to_0next_frac': [float(x) for x in adj[2]],
                         'adjacent_all_equal': bool(adj_equal)},
            'checks': {'mn_se_bonds_R_A': mn_se_R, 'mn_se_bonds_P_A': mn_se_P,
                       'mn_se_match': bool(np.allclose(np.array(mn_se_R), np.array(mn_se_P), atol=2e-3))},
            'across_gap_SeSe_ref_A': {'t0_R_stacking': t0_sese, 'P_relaxed': p_rel,
                                      't1_GSFE_correct': gsfe_meta['GSFE'][-1]['check_t1'],
                                      't1_GSFE_se_overlap': gsfe_meta['GSFE_se_overlap'][-1]['check_t1']},
            'gsfe_directions': [{'name': n, 'D0_frac': [float(x) for x in D0], 'note': note} for n, D0, note in dirs],
            'gsfe_points': gsfe_meta,
        }
        print(f'== {mat}: R spg={ds0.number} ({ds0.international}) nat={nat}; hex spg={ds_h.number} '
              f'({ds_h.international}) nat={nat_h} a={a_hex:.4f} c={c_hex:.4f}; P spg={ds_P.number} '
              f'({ds_P.international}) nat={sum(counts_P)}')
        print('   layers n=', [int(len(layers[k])) for k in range(3)], 'centers=', [round(c, 4) for c in centers],
              'vdw gap A=', [round(x, 3) for x in vdw_gap_A])
        print('   s_AB=', [round(float(x), 4) for x in sh1], 'adj=', [[round(float(x), 4) for x in a] for a in adj],
              'all_equal=', adj_equal)
        print('   Mn-Se P vs R:', report[mat]['checks']['mn_se_match'], mn_se_P[0])
        print('   across-gap Se-Se (A): t=0:', t0_sese, '| P_relaxed:', p_rel)
        for dname, D0, dir_note in dirs:
            print(f'   [{dname}] D0={[round(float(x), 4) for x in D0]} t=1 check:', gsfe_meta[dname][-1]['check_t1'])
    (ROOT / '01_structures' / '结构检查.json').write_text(json.dumps(report, indent=1, ensure_ascii=False) + '\n')
    print('wrote 01_structures/结构检查.json')


if __name__ == '__main__':
    main()
