#!/usr/bin/env python3
'''后处理: 任务一 ΔE(P-R) 与 任务二 GSFE (正确方向 (2/3,1/3,0); 旧方向 (1/3,2/3,0) 另存为 Se-Se 重叠方向).

读 03_results/{task1,gsfe,gsfe_se_overlap}/<job>/OSZICAR 与 status.txt (收敛标记), 01_structures/结构检查.json (端点 Se-Se 检查).
输出 04_results/: table.csv, gsfe_curve.csv, gsfe_curve_se_overlap.csv, endpoints.json, task1_energies.json,
  gsfe_curves.png, gsfe_curves_se_overlap.png
'''
import csv, json, re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RES = ROOT / '03_results'
OUT = ROOT / '04_results'
MATS = ('MnIn2Se4', 'Mn2In2Se5')
EV = 1.602176634e-19
ANG2 = 1e-20
FIELDS = ['material', 't_index', 't', 'shift_frac_a1', 'shift_frac_a2', 'shift_A', 'E0_eV',
          'E_minus_E0_eV', 'gamma_mJ_m2', 'mag_uB', 'converged', 'scf_dav_last', 'dav_steps',
          'nelm_intermediate', 'geom_gap_A', 'geom_SeSe_A', 'exp_SeSe_A', 'exp_relax_SeSe_A', 'geom_ok', 'scf_ok', 'last_line']
NELM = 300


def read_poscar_lat(path):
    lines = Path(path).read_text().splitlines()
    scale = float(lines[1].split()[0])
    return np.array([[float(x) for x in lines[2+i].split()[:3]] for i in range(3)]) * scale


def read_oszicar(path):
    if not path.exists():
        return None
    lines = [l for l in path.read_text().splitlines() if l.strip()]
    for l in reversed(lines):
        if 'F=' in l and 'E0=' in l:
            m = re.search(r'F=\s*([-0-9.E+]+)\s+E0=\s*([-0-9.E+]+)', l)
            mm = re.search(r'mag=\s*([-0-9.E+]+)', l)
            return float(m.group(2)), (float(mm.group(1)) if mm else None), l.strip()
    return None


def dav_last_step(path):
    '''最后一个离子步的 DAV 数 (OSZICAR: 每个 F= 行之前的 DAV 行数)'''
    if not path.exists():
        return None
    cnt = 0; counts = []
    for l in path.read_text(errors='ignore').splitlines():
        if l.strip().startswith('DAV'):
            cnt += 1
        elif 'F=' in l and 'E0=' in l:
            counts.append(cnt); cnt = 0
    return counts[-1] if counts else None


def dav_steps(path):
    '''每个离子步的 DAV 数 (OSZICAR: 每个 F= 行之前的 DAV 行数)'''
    if not path.exists():
        return []
    cnt = 0; counts = []
    for l in path.read_text(errors='ignore').splitlines():
        if l.strip().startswith('DAV'):
            cnt += 1
        elif 'F=' in l and 'E0=' in l:
            counts.append(cnt); cnt = 0
    return counts


def lateral_offset(a, t):
    '''层错隙两侧 Se 的面内横向偏移 |L(t)|: offset=(2/3,1/3)*(1+t) 最小像 (A)'''
    off = np.array([(2/3)*(1+t), (1/3)*(1+t)])
    a1 = np.array([a, 0.0]); a2 = np.array([-a/2, a*np.sqrt(3)/2])
    best = None
    for n1 in (-2, -1, 0, 1, 2):
        for n2 in (-2, -1, 0, 1, 2):
            L = float(np.linalg.norm((off + np.array([n1, n2])) @ np.vstack([a1, a2])))
            best = L if best is None else min(best, L)
    return best


def expected_sese(a, gap0, t):
    '''解析预期: 层错隙跨隙 Se-Se = sqrt(gap0^2 + |offset(t)|^2), offset=(2/3,1/3)*(1+t) 最小像 (用户 2026-12-22 表, 未弛豫隙宽 gap0)'''
    L = lateral_offset(a, t)
    return float(np.sqrt(gap0*gap0 + L*L))


def geom(path):
    '''从 POSCAR/CONTCAR 求 3 个 vdW 隙的跨隙 Se-Se, 取最小的那个隙为层错隙;
    返回 (层错隙宽度 A, 层错隙跨隙 Se-Se A)。(2026-12-22 修: 原来按最大 z 隙选, t6/t7 弛豫后选到了无层错的隙)'''
    if not path.exists() or path.stat().st_size < 200:
        return (None, None)
    try:
        L = path.read_text(errors='ignore').splitlines()
        s = float(L[1].split()[0]); C = np.array([[float(x) for x in L[2+i].split()[:3]] for i in range(3)]) * s
        sp = L[5].split(); cnt = [int(x) for x in L[6].split()]
        q = 7
        if L[q].strip().lower().startswith('s'):
            q += 1
        mode = L[q].strip(); q += 1
        n = sum(cnt); pos = np.array([[float(x) for x in L[q+i].split()[:3]] for i in range(n)])
        frac = pos if mode.lower().startswith('d') else pos @ np.linalg.inv(C)
        frac = frac % 1.0
    except Exception:
        return (None, None)
    spec = [x for x, c in zip(sp, cnt) for _ in range(c)]
    c = C[2, 2]; z = frac[:, 2] * c
    zs = np.sort(z); gp = np.diff(np.r_[zs, zs[0] + c])
    res = []
    for k in np.argsort(gp)[-3:]:          # 3 个最大的 z 隙 = 3 个 vdW 隙
        zt = zs[k]; zb = zs[(k + 1) % n]; gap = float(gp[k])
        A = [i for i in range(n) if spec[i] == 'Se' and abs(((z[i] - zt + c/2) % c) - c/2) < 1.0]
        B = [i for i in range(n) if spec[i] == 'Se' and abs(((z[i] - zb + c/2) % c) - c/2) < 1.0]
        best = None
        for i in A:
            for j in B:
                for n1 in (-1, 0, 1):
                    for n2 in (-1, 0, 1):
                        for n3 in (-1, 0, 1):
                            d = float(np.linalg.norm((frac[j] - frac[i] + np.array([n1, n2, n3])) @ C))
                            if best is None or d < best:
                                best = d
        res.append((gap, best))
    res = [r for r in res if r[1] is not None]
    res.sort(key=lambda r: r[1])          # 层错隙 = 跨隙 Se-Se 最小的那个隙 (t=0/1 三个相等 -> 取 3.816)
    return res[0]


def area_A2(a):
    return float(np.sqrt(3.0) / 2.0 * a * a)


def gamma_mJ_m2(dE_eV, A_A2):
    return float(dE_eV * EV / (A_A2 * ANG2) * 1000.0)


def read_status():
    st = {}
    p = RES / 'status.txt'
    if p.exists():
        for l in p.read_text().splitlines():
            parts = l.split()
            if len(parts) >= 2 and parts[0].count('/') == 1:
                st[parts[0]] = int(parts[1]) > 0
    return st


def curve(mat, dset, a_R, status):
    rows = []; g = {}; pts = {}
    for it in range(9):
        d = RES / dset / f'{mat}_t{it}'
        r = read_oszicar(d / 'OSZICAR')
        if r is None:
            continue
        e0, mag, last = r
        conv = status.get(f'{dset}/{mat}_t{it}', False)
        ds = dav_steps(d / 'OSZICAR')
        dav = ds[-1] if ds else None
        gel = d / 'CONTCAR'
        if not gel.exists() or gel.stat().st_size < 200:
            gel = d / 'POSCAR'
        gg, gs = geom(gel)
        gap0 = 3.005 if mat == 'MnIn2Se4' else 2.907
        ee = expected_sese(a_R, gap0, it / 8.0)
        # 用户 2026-12-22 ±0.03 A 门禁; 用**本点实测层错隙宽**的预期 sqrt(gap_meas^2 + L(t)^2) 判 (215 的 z 弛豫会把
        # 层错隙张开最多 ~0.07 A, 未弛豫表会误报; L(t) 由构造固定, 残差 <=0.001 A 说明横向构造/选隙正确; 同时仍报未弛豫预期)
        ee_relax = (float(np.sqrt(gg*gg + lateral_offset(a_R, it / 8.0)**2)) if gg is not None else None)
        gok = bool(gs is not None and ee_relax is not None and abs(gs - ee_relax) <= 0.03)
        pts[it] = {'E0': e0, 'mag': mag, 'last': last, 'conv': conv, 'dav': dav, 'dav_steps': ds,
                   'nelm_inter': (sum(1 for x in ds[:-1] if x >= NELM) if ds else 0),
                   'gap': gg, 'sese': gs, 'exp': ee, 'exp_relax': ee_relax, 'geom_ok': gok,
                   'scf_ok': bool(conv and dav is not None and dav < NELM and gok)}
    if 0 not in pts:
        return rows, g, pts
    E0 = pts[0]['E0']
    for it in sorted(pts):
        t = it / 8.0
        dE = pts[it]['E0'] - E0
        gm = gamma_mJ_m2(dE, area_A2(a_R))  # A = sqrt(3)/2 a_R^2
        g[it] = gm
        rows.append({'material': mat, 't_index': it, 't': f'{t:.4f}',
                     'shift_frac_a1': f'{t*2/3:.4f}', 'shift_frac_a2': f'{t/3:.4f}',
                     'shift_A': f'{t * a_R / np.sqrt(3.0):.4f}',
                     'E0_eV': f"{pts[it]['E0']:.6f}", 'E_minus_E0_eV': f'{dE:.6f}',
                     'gamma_mJ_m2': f'{gm:.3f}',
                     'mag_uB': (f"{pts[it]['mag']:.3f}" if pts[it]['mag'] is not None else ''),
                     'converged': int(bool(pts[it]['conv'])),
                     'scf_dav_last': (str(pts[it]['dav']) if pts[it]['dav'] is not None else ''),
                     'dav_steps': ','.join(str(x) for x in pts[it]['dav_steps']),
                     'nelm_intermediate': pts[it]['nelm_inter'],
                     'geom_gap_A': (f"{pts[it]['gap']:.3f}" if pts[it]['gap'] is not None else ''),
                     'geom_SeSe_A': (f"{pts[it]['sese']:.3f}" if pts[it]['sese'] is not None else ''),
                     'exp_SeSe_A': f"{pts[it]['exp']:.3f}",
                     'exp_relax_SeSe_A': (f"{pts[it]['exp_relax']:.3f}" if pts[it]['exp_relax'] is not None else ''),
                     'geom_ok': int(bool(pts[it]['geom_ok'])),
                     'scf_ok': int(bool(pts[it]['scf_ok'])), 'last_line': pts[it]['last']})
    return rows, g, pts


def summarize(g, pts):
    '''只用 SCF 收敛 (最后离子步 DAV<NELM 且 reached required accuracy) 的点算 γ_us / γ(1)'''
    if not g:
        return None
    valid = {k: v for k, v in g.items() if pts[k]['scf_ok']}
    invalid = sorted(k / 8.0 for k in pts if not pts[k]['scf_ok'])
    out = {'gamma_us_mJ_m2': None, 't_us': None, 'tmax_idx': None,
           'gamma_us_parabolic_mJ_m2': None, 'gamma_t1_mJ_m2': None,
           'all_scf_ok': len(invalid) == 0, 'invalid_t': invalid,
           'n_points': len(g), 'n_valid': len(valid)}
    if not valid:
        return out
    tmax = max(valid, key=lambda k: valid[k])
    out['gamma_us_mJ_m2'] = valid[tmax]; out['t_us'] = tmax / 8.0; out['tmax_idx'] = tmax
    out['gamma_t1_mJ_m2'] = valid.get(8)
    if 0 < tmax < 8 and (tmax - 1) in valid and (tmax + 1) in valid:
        y0, y1, y2 = valid[tmax-1], valid[tmax], valid[tmax+1]
        den = y0 - 2*y1 + y2
        if den < 0:
            dt = 0.5 * (y0 - y2) / den
            out['gamma_us_parabolic_mJ_m2'] = float(y1 - 0.25 * (y0 - y2) * dt)
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    status = read_status()
    chk_path = ROOT / '01_structures' / '结构检查.json'
    chk = json.load(open(chk_path, encoding='utf-8')) if chk_path.exists() else {}
    table = []; energies = {}; endpoints = {}; consistencies = {}; rows_c = []; rows_o = []
    for mat in MATS:
        er = read_oszicar(RES / 'task1' / f'{mat}_R_static' / 'OSZICAR')
        ep = read_oszicar(RES / 'task1' / f'{mat}_P_static' / 'OSZICAR')
        lat_R = read_poscar_lat(ROOT / '01_structures' / mat / 'R_primitive' / 'POSCAR')
        a_R = float(np.linalg.norm(lat_R[0]))
        e = {'a_R_A': a_R, 'area_R_A2': area_A2(a_R)}
        if er and ep:
            pc = RES / 'task1' / f'{mat}_P_relax' / 'CONTCAR'
            lat_P = read_poscar_lat(pc) if (pc.exists() and pc.stat().st_size > 100) else None
            a_P = float(np.linalg.norm(lat_P[0])) if lat_P is not None else a_R
            dE = ep[0] - er[0]
            e.update({'R_static_E0_eV': er[0], 'P_static_E0_eV': ep[0],
                      'dE_P_minus_R_eV_per_layer': dE,
                      'dE_P_minus_R_meV_per_layer': dE * 1000.0,
                      'dE_P_minus_R_mJ_per_m2': gamma_mJ_m2(dE, area_A2(a_P)),
                      'a_P_A': a_P, 'c_P_A': (float(lat_P[2, 2]) if lat_P is not None else None)})
        energies[mat] = e
        rows, g, pts = curve(mat, 'gsfe', a_R, status)
        rows_c += rows
        s = summarize(g, pts) if g else None
        if s:
            e['gsfe_correct'] = {'gamma_t1_mJ_m2': s['gamma_t1_mJ_m2'],
                                 'gamma_us_mJ_m2': s['gamma_us_mJ_m2'], 't_us': s['t_us'],
                                 'gamma_us_parabolic_mJ_m2': s['gamma_us_parabolic_mJ_m2'],
                                 'all_scf_ok': s['all_scf_ok'], 'invalid_t': s['invalid_t'],
                                 'n_points': s['n_points'], 'n_valid': s['n_valid'],
                                 'gamma_t_by_t': {f'{k/8.0:.3f}': round(v, 2) for k, v in sorted(g.items())}}
        # 旧方向 / 旧构型均作废 (INVALID_boundary_split), 不在此输出; 见 04_results_INVALID_boundary_split/
        c = chk.get(mat, {})
        ref = c.get('across_gap_SeSe_ref_A', {})
        # 用户 2026-12-22: 结构检查.json 里 GSFE_correct t=1 的 3.631/3.5377 来自旧 builder (目标几何检查) 已作废;
        # 现从写出的 POSCAR 实测 (t_8 POSCAR 的跨隙 Se-Se, 3.816/3.723)
        g8 = geom(ROOT / '01_structures' / mat / 'GSFE' / 't_8' / 'POSCAR')
        ep_chk = {'across_gap_SeSe_A': {
                      'R_t0': ref.get('t0_R_stacking'),
                      'P_relaxed': (ref.get('P_relaxed') or {}).get('across_gap_SeSe_A'),
                      'GSFE_correct_t1': (round(g8[1], 3) if g8[1] is not None else None),
                      'GSFE_correct_t1_source': 'computed from 01_structures/<mat>/GSFE/t_8/POSCAR (t=1.0); old 结构检查 values 3.631/3.5377 VOID (old builder target-geometry check)',
                      'GSFE_se_overlap_t1': (ref.get('t1_GSFE_se_overlap') or {}).get('across_gap_SeSe_A')}}
        if s and 'dE_P_minus_R_mJ_per_m2' in e and s['gamma_t1_mJ_m2'] is not None:
            dEA = e['dE_P_minus_R_mJ_per_m2']
            ep_chk.update({'dE_over_A_mJ_m2': dEA, 'gamma_t1_mJ_m2': s['gamma_t1_mJ_m2'],
                           'ratio_gamma_t1_over_dE_A': s['gamma_t1_mJ_m2'] / dEA,
                           'gate_ratio_le_2': bool(s['gamma_t1_mJ_m2'] <= 2.0 * dEA)})
        endpoints[mat] = ep_chk
        # ---------- 自洽检查: 刚性 t=0.125 单点 (gsfe_accept) vs z 弛豫后的 γ(0.125); 磁矩应 = 15/30 uB
        nup = 15 if mat == 'MnIn2Se4' else 30
        e_rig = read_oszicar(RES / 'gsfe_accept' / f'{mat}_t1_rigid' / 'OSZICAR')
        consist = {'nupdown': nup, 'mag_expected_uB': nup}
        g_relax = g.get(1) if (g and pts.get(1, {}).get('scf_ok')) else None
        g_rig = None
        if pts and 0 in pts and e_rig is not None:
            g_rig = gamma_mJ_m2(e_rig[0] - pts[0]['E0'], area_A2(a_R))
        if g_relax is not None:
            consist['gamma_t0.125_relaxed_mJ_m2'] = round(g_relax, 2)
        if g_rig is not None:
            consist['gamma_t0.125_rigid_mJ_m2'] = round(g_rig, 2)
        if g_relax is not None and g_rig is not None:
            consist['relaxed_le_rigid'] = bool(g_relax <= g_rig + 0.2)  # 数值容差 0.2 mJ/m2; 用户要求: 弛豫 γ(0.125) <= 刚性值 (124: 4.80)
            consist['relaxed_minus_rigid_mJ_m2'] = round(g_relax - g_rig, 2)
        mags = [pts[k]['mag'] for k in pts if pts.get(k) and pts[k].get('mag') is not None]
        if mags:
            consist['mag_range_uB'] = [round(min(mags), 3), round(max(mags), 3)]
            consist['mag_ok'] = bool(all(abs(m - nup) <= 0.2 for m in mags))
        consistencies[mat] = consist
        row = {'material': mat,
               'dE_P_minus_R_meV_per_layer': (f"{e['dE_P_minus_R_meV_per_layer']:.2f}" if 'dE_P_minus_R_meV_per_layer' in e else ''),
               'dE_P_minus_R_over_A_mJ_m2': (f"{e['dE_P_minus_R_mJ_per_m2']:.1f}" if 'dE_P_minus_R_mJ_per_m2' in e else ''),
               'gamma_t1_mJ_m2': (f"{s['gamma_t1_mJ_m2']:.1f}" if (s and s['gamma_t1_mJ_m2'] is not None) else ''),
               'gamma_us_mJ_m2': (f"{s['gamma_us_mJ_m2']:.1f}" if (s and s['gamma_us_mJ_m2'] is not None) else ''),
               'gamma_us_t': (f"{s['t_us']:.3f}" if (s and s['t_us'] is not None) else ''),
               'gamma_us_parabolic_mJ_m2': (f"{s['gamma_us_parabolic_mJ_m2']:.1f}" if (s and s['gamma_us_parabolic_mJ_m2'] is not None) else ''),
               'scf_invalid_t': (str(s['invalid_t']) if (s and s['invalid_t']) else ''),
               'gamma_t1_over_dE_A': (f"{ep_chk['ratio_gamma_t1_over_dE_A']:.2f}" if 'ratio_gamma_t1_over_dE_A' in ep_chk else ''),
               'SeSe_P_relaxed_A': ep_chk['across_gap_SeSe_A']['P_relaxed'],
               'SeSe_t1_correct_A': ep_chk['across_gap_SeSe_A']['GSFE_correct_t1'],
               'gamma_t0.125_rigid_mJ_m2': (f"{consist['gamma_t0.125_rigid_mJ_m2']:.2f}" if 'gamma_t0.125_rigid_mJ_m2' in consist else ''),
               'gamma_t0.125_relaxed_mJ_m2': (f"{consist['gamma_t0.125_relaxed_mJ_m2']:.2f}" if 'gamma_t0.125_relaxed_mJ_m2' in consist else ''),
               'relaxed_le_rigid': (str(consist['relaxed_le_rigid']) if 'relaxed_le_rigid' in consist else ''),
               'mag_ok': (str(consist['mag_ok']) if 'mag_ok' in consist else ''),
               'a_R_A': f'{a_R:.4f}', 'area_m2': f'{area_A2(a_R) * ANG2:.4e}'}
        table.append(row)
    with open(OUT / 'gsfe_curve.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS); w.writeheader(); w.writerows(rows_c)
    with open(OUT / 'table.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(table[0].keys())); w.writeheader(); w.writerows(table)
    (OUT / 'task1_energies.json').write_text(json.dumps(energies, indent=1, ensure_ascii=False) + '\n')
    (OUT / 'endpoints.json').write_text(json.dumps(endpoints, indent=1, ensure_ascii=False) + '\n')
    (OUT / 'consistency.json').write_text(json.dumps(consistencies, indent=1, ensure_ascii=False) + '\n')
    def plot(rows, fname, title):
        fig, ax = plt.subplots(figsize=(7.2, 4.8))
        for mat, c in zip(MATS, ('C0', 'C3')):
            pts = [(float(r['shift_A']), float(r['gamma_mJ_m2'])) for r in rows if r['material'] == mat]
            if not pts:
                continue
            pts.sort()
            x = [p[0] for p in pts]; y = [p[1] for p in pts]
            ax.plot(x, y, 'o-', color=c, label=mat, lw=1.8, ms=5)
            imax = int(np.argmax(y))
            ax.annotate(f'γ_us={y[imax]:.0f}', (x[imax], y[imax]), textcoords='offset points', xytext=(5, 5), color=c, fontsize=9)
            ax.annotate(f'γ(1)={y[-1]:.0f}', (x[-1], y[-1]), textcoords='offset points', xytext=(-55, -14), color=c, fontsize=9)
        ax.set_xlabel('rigid shift of upper layers [Å]')
        ax.set_ylabel('γ = (E(t) − E(0)) / A   [mJ/m²]')
        ax.set_title(title)
        ax.legend(); ax.grid(alpha=0.3)
        fig.tight_layout(); fig.savefig(OUT / fname, dpi=200); plt.close(fig)
    plot(rows_c, 'gsfe_curves.png', 'GSFE along (2/3, 1/3, 0): R->P direction (PBE+U+D3, FM)')
    # 旧方向/旧构型作废, 不再出图
    print('wrote 04_results/*')
    for r in table:
        print(r)


if __name__ == '__main__':
    main()
