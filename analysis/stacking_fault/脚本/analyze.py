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
          'E_minus_E0_eV', 'gamma_mJ_m2', 'mag_uB', 'converged', 'last_line']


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
        pts[it] = {'E0': e0, 'mag': mag, 'last': last,
                   'conv': status.get(f'{dset}/{mat}_t{it}', False)}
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
                     'converged': int(bool(pts[it]['conv'])), 'last_line': pts[it]['last']})
    return rows, g, pts


def summarize(g, pts):
    if not g:
        return None
    tmax = max(g, key=lambda k: g[k])
    gus_fit = None
    if 0 < tmax < 8 and (tmax - 1) in g and (tmax + 1) in g:
        y0, y1, y2 = g[tmax-1], g[tmax], g[tmax+1]
        den = y0 - 2*y1 + y2
        if den < 0:
            dt = 0.5 * (y0 - y2) / den
            gus_fit = float(y1 - 0.25 * (y0 - y2) * dt)
    return {'gamma_us_mJ_m2': g[tmax], 't_us': tmax / 8.0, 'tmax_idx': tmax,
            'gamma_us_parabolic_mJ_m2': gus_fit,
            'gamma_t1_mJ_m2': g.get(8), 'all_converged': all(pts[k]['conv'] for k in pts),
            'n_points': len(g)}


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
                                 'all_converged': s['all_converged'], 'n_points': s['n_points'],
                                 'gamma_t_by_t': {f'{k/8.0:.3f}': round(v, 2) for k, v in sorted(g.items())}}
        # 旧方向 / 旧构型均作废 (INVALID_boundary_split), 不在此输出; 见 04_results_INVALID_boundary_split/
        c = chk.get(mat, {})
        ref = c.get('across_gap_SeSe_ref_A', {})
        ep_chk = {'across_gap_SeSe_A': {
                      'R_t0': ref.get('t0_R_stacking'),
                      'P_relaxed': (ref.get('P_relaxed') or {}).get('across_gap_SeSe_A'),
                      'GSFE_correct_t1': (ref.get('t1_GSFE_correct') or {}).get('across_gap_SeSe_A'),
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
        g_relax = g.get(1) if g else None
        g_rig = None
        if pts and 0 in pts and e_rig is not None:
            g_rig = gamma_mJ_m2(e_rig[0] - pts[0]['E0'], area_A2(a_R))
        if g_relax is not None:
            consist['gamma_t0.125_relaxed_mJ_m2'] = round(g_relax, 2)
        if g_rig is not None:
            consist['gamma_t0.125_rigid_mJ_m2'] = round(g_rig, 2)
        if g_relax is not None and g_rig is not None:
            consist['relaxed_le_rigid'] = bool(g_relax <= g_rig + 0.5)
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
               'gamma_us_mJ_m2': (f"{s['gamma_us_mJ_m2']:.1f}" if s else ''),
               'gamma_us_t': (f"{s['t_us']:.3f}" if s else ''),
               'gamma_us_parabolic_mJ_m2': (f"{s['gamma_us_parabolic_mJ_m2']:.1f}" if (s and s['gamma_us_parabolic_mJ_m2'] is not None) else ''),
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
