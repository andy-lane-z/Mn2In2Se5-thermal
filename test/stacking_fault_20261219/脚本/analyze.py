#!/usr/bin/env python3
'''后处理: 任务一 ΔE(P-R)、任务二 GSFE 曲线 (γ_isf, γ_us), 表 + CSV + 图.

读 03_results/task1/<job>/OSZICAR (末行 E0), 03_results/gsfe/<mat>_t<k>/OSZICAR;
输出 04_results/table.csv, 04_results/gsfe_curve.csv, 04_results/task1_energies.json,
     04_results/gsfe_curves.png, 04_results/task1_checks.json.
'''
import csv, gzip, json, re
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
EV = 1.602176634e-19      # J per eV
ANG2 = 1e-20              # m^2 per A^2


def read_poscar_lat(path):
    lines = Path(path).read_text().splitlines()
    scale = float(lines[1].split()[0])
    lat = np.array([[float(x) for x in lines[2+i].split()[:3]] for i in range(3)]) * scale
    return lat


def read_last_oszicar(path):
    lines = [l for l in Path(path).read_text().splitlines() if l.strip()]
    for l in reversed(lines):
        if 'F=' in l and 'E0=' in l:
            m = re.search(r'F=\s*([-0-9.E+]+)\s+E0=\s*([-0-9.E+]+)', l)
            return float(m.group(1)), float(m.group(2)), l.strip()
    return None, None, None


def read_outcar_checks(path):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rt') as fh:
        txt = fh.read()
    # 最后一个 TOTAL-FORCE 块的最大力
    idx = txt.rfind('TOTAL-FORCE (eV/Angst)')
    fmax = None
    if idx >= 0:
        rows = []
        for l in txt[idx:].splitlines()[2:]:
            p = l.split()
            if len(p) != 6:
                break
            rows.append([float(x) for x in p])
        if rows:
            f = np.array(rows)[:, 3:6]
            fmax = float(np.abs(f).max())
    press = None
    m = re.findall(r'external pressure\s*=\s*([-0-9.]+)\s*kB', txt)
    if m:
        press = float(m[-1])
    elapsed = None
    m = re.findall(r'Elapsed time \(sec\):\s*([0-9.]+)', txt)
    if m:
        elapsed = float(m[-1])
    conv = 'reached required accuracy' in txt
    nelect = None
    m = re.search(r'NELECT\s*=\s*([0-9.]+)', txt)
    if m:
        nelect = float(m.group(1))
    return {'max_force_eV_A': fmax, 'external_pressure_kB': press, 'elapsed_s': elapsed,
            'reached_required_accuracy': bool(conv), 'NELECT': nelect}


def area_A2(a):
    return float(np.sqrt(3.0) / 2.0 * a * a)


def gamma_mJ_m2(dE_eV, A_A2):
    return float(dE_eV * EV / (A_A2 * ANG2) * 1000.0)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    table = []
    energies = {}
    checks = {}
    curve_rows = []
    # ---------- 任务一
    for mat in MATS:
        e = {}
        if not ((RES / 'task1' / f'{mat}_R_static' / 'OSZICAR').exists()
                and (RES / 'task1' / f'{mat}_P_static' / 'OSZICAR').exists()):
            energies[mat] = {'status': 'incomplete (P_static / R_static not finished)'}
            continue
        for job in ('R_static', 'P_relax', 'P_static'):
            d = RES / 'task1' / f'{mat}_{job}'
            f, e0, line = read_last_oszicar(d / 'OSZICAR')
            e[job] = {'F_eV': f, 'E0_eV': e0, 'last_line': line}
            oc = d / ('OUTCAR.gz' if (d / 'OUTCAR.gz').exists() else 'OUTCAR')
            if oc.exists():
                checks[f'task1/{mat}_{job}'] = read_outcar_checks(oc)
        # 晶格常数
        lat_R = read_poscar_lat(ROOT / '01_structures' / mat / 'R_primitive' / 'POSCAR')
        a_R = float(np.linalg.norm(lat_R[0])); c_R = float(lat_R[2, 2])
        pc = RES / 'task1' / f'{mat}_P_relax' / 'CONTCAR'
        if pc.exists() and pc.stat().st_size > 100:
            lat_P = read_poscar_lat(pc)
        else:
            lat_P = read_poscar_lat(ROOT / '01_structures' / mat / 'P_single_layer' / 'POSCAR')
        a_P = float(np.linalg.norm(lat_P[0])); c_P = float(lat_P[2, 2])
        dE = e['P_static']['E0_eV'] - e['R_static']['E0_eV']
        A_P = area_A2(a_P); A_R = area_A2(a_R)
        energies[mat] = {'R_static_E0_eV': e['R_static']['E0_eV'], 'P_static_E0_eV': e['P_static']['E0_eV'],
                         'P_relax_last_E0_eV': e['P_relax']['E0_eV'],
                         'dE_P_minus_R_eV_per_layer': dE,
                         'dE_P_minus_R_meV_per_layer': dE * 1000.0,
                         'dE_P_minus_R_mJ_per_m2_using_aP': gamma_mJ_m2(dE, A_P),
                         'dE_P_minus_R_mJ_per_m2_using_aR': gamma_mJ_m2(dE, A_R),
                         'a_R_A': a_R, 'c_R_A': c_R, 'a_P_A': a_P, 'c_P_A': c_P,
                         'area_P_A2': A_P, 'area_R_A2': A_R,
                         'R_spglib_note': 'R-3m (166), 7/9 atoms, 1 layer',
                         'P_spglib_note': 'P-3m1 (164), 7/9 atoms, 1 layer',
                         'last_lines': {k: e[k]['last_line'] for k in e}}
        # ---------- 任务二
        E_t = {}
        for it in range(9):
            d = RES / 'gsfe' / f'{mat}_t{it}'
            if not (d / 'OSZICAR').exists():
                continue
            f, e0, line = read_last_oszicar(d / 'OSZICAR')
            if e0 is None:
                continue  # 未完成 / 空 OSZICAR
            E_t[it] = (f, e0, line)
            oc = d / ('OUTCAR.gz' if (d / 'OUTCAR.gz').exists() else 'OUTCAR')
            if oc.exists():
                checks[f'gsfe/{mat}_t{it}'] = read_outcar_checks(oc)
        if 0 in E_t:
            E0 = E_t[0][1]
            for it in range(9):
                if it not in E_t:
                    continue
                t = it / 8.0
                dE = E_t[it][1] - E0
                curve_rows.append({'material': mat, 't_index': it, 't': f'{t:.4f}',
                                   'shift_frac_a1': f'{t/3:.4f}', 'shift_frac_a2': f'{2*t/3:.4f}',
                                   'shift_A': f'{t * a_R / np.sqrt(3.0):.4f}',
                                   'E0_eV': f'{E_t[it][1]:.6f}', 'E_minus_E0_eV': f'{dE:.6f}',
                                   'gamma_mJ_m2': f'{gamma_mJ_m2(dE, A_R):.3f}',
                                   'last_line': E_t[it][2]})
            g = {it: gamma_mJ_m2(E_t[it][1] - E0, A_R) for it in E_t}
            tmax = max(g, key=lambda k: g[k])
            # 抛物线 3 点细化 gamma_us
            gus_fit = None
            if 0 < tmax < 8 and (tmax - 1) in g and (tmax + 1) in g:
                y0, y1, y2 = g[tmax-1], g[tmax], g[tmax+1]
                denom = (y0 - 2*y1 + y2)
                if denom < 0:
                    dt = 0.5 * (y0 - y2) / denom
                    gus_fit = {'t': (tmax + dt) / 8.0, 'gamma_mJ_m2': float(y1 - 0.25*(y0 - y2)*dt)}
            local_mins = [it for it in range(1, 8) if it in g and (it - 1) in g and (it + 1) in g
                          and g[it] <= g[it-1] and g[it] <= g[it+1]]
            isf_candidates = {'endpoint_t1': g.get(8)}
            for it in local_mins:
                isf_candidates[f'local_min_t{it}'] = g[it]
            energies[mat]['gsfe'] = {'gamma_us_sampled_mJ_m2': g[tmax], 't_us_index': int(tmax),
                                     't_us': tmax / 8.0, 'gamma_us_parabolic': gus_fit,
                                     'gamma_isf_endpoint_t1_mJ_m2': g.get(8),
                                     'gamma_at_local_minima': isf_candidates,
                                     'gamma_t': {f'{it/8.0:.3f}': g[it] for it in sorted(g)},
                                     'gamma_t1_vs_dE_over_A_mJ_m2': gamma_mJ_m2(dE, A_R) if False else
                                     (gamma_mJ_m2(energies[mat]['dE_P_minus_R_eV_per_layer'], A_R)),
                                     'area_hex_A2': A_R}
            # ISF: 若内部有局部极小取最深的, 否则取终点
            isf_val = g.get(8)
            t_isf = '1.000' if 8 in g else ''
            if local_mins:
                deep = min(local_mins, key=lambda k: g[k])
                if isf_val is None or g[deep] < isf_val:
                    isf_val = g[deep]; t_isf = f'{deep/8.0:.3f}'
                elif 8 not in g:
                    isf_val = g[deep]; t_isf = f'{deep/8.0:.3f}'
            table.append({'material': mat,
                          'dE_P_minus_R_meV_per_layer': f"{energies[mat]['dE_P_minus_R_meV_per_layer']:.2f}",
                          'dE_P_minus_R_mJ_m2': f"{energies[mat]['dE_P_minus_R_mJ_per_m2_using_aP']:.1f}",
                          'gamma_isf_mJ_m2': (f'{isf_val:.1f}' if isf_val is not None else ''),
                          'gamma_us_mJ_m2': f'{g[tmax]:.1f}',
                          'gamma_us_t': f'{tmax/8.0:.3f}',
                          'gamma_us_parabolic_mJ_m2': f"{gus_fit['gamma_mJ_m2']:.1f}" if gus_fit else '',
                          't_isf': t_isf,
                          'a_P_A': f'{a_P:.4f}', 'a_R_A': f'{a_R:.4f}',
                          'area_m2': f'{A_R * ANG2:.4e}'})
    # ---------- 写结果
    with open(OUT / 'gsfe_curve.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=['material', 't_index', 't', 'shift_frac_a1', 'shift_frac_a2',
                                           'shift_A', 'E0_eV', 'E_minus_E0_eV', 'gamma_mJ_m2', 'last_line'])
        w.writeheader(); w.writerows(curve_rows)
    with open(OUT / 'table.csv', 'w', newline='') as fh:
        if table:
            w = csv.DictWriter(fh, fieldnames=list(table[0].keys()))
            w.writeheader(); w.writerows(table)
        else:
            fh.write('material,dE_P_minus_R_meV_per_layer,dE_P_minus_R_mJ_m2,gamma_isf_mJ_m2,gamma_us_mJ_m2,gamma_us_t,gamma_us_parabolic_mJ_m2,t_isf,a_P_A,a_R_A,area_m2' + chr(10))
    (OUT / 'task1_energies.json').write_text(json.dumps(energies, indent=1, ensure_ascii=False) + '\n')
    (OUT / 'task1_checks.json').write_text(json.dumps(checks, indent=1, ensure_ascii=False) + '\n')
    # ---------- 图
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    for mat, c in zip(MATS, ('C0', 'C3')):
        if not any(r['material'] == mat for r in curve_rows):
            continue
        pts = [(float(r['shift_A']), float(r['gamma_mJ_m2'])) for r in curve_rows if r['material'] == mat]
        if not pts:
            continue
        pts.sort()
        x = [p[0] for p in pts]; y = [p[1] for p in pts]
        ax.plot(x, y, 'o-', color=c, label=mat, lw=1.8, ms=5)
        imax = int(np.argmax(y))
        ax.annotate(f'γ_us={y[imax]:.0f}', (x[imax], y[imax]), textcoords='offset points', xytext=(5, 5), color=c, fontsize=9)
        ax.annotate(f'γ_isf={y[-1]:.0f}', (x[-1], y[-1]), textcoords='offset points', xytext=(-45, -14), color=c, fontsize=9)
    ax.set_xlabel('rigid shift of upper layers along (1/3, 2/3, 0)  [Å]')
    ax.set_ylabel('γ = (E(t) − E(0)) / A   [mJ/m²]')
    ax.set_title('Generalized stacking fault energy (PBE+U+D3, FM)')
    ax.legend(); ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / 'gsfe_curves.png', dpi=200)
    print('wrote 04_results/{table.csv,gsfe_curve.csv,task1_energies.json,task1_checks.json,gsfe_curves.png}')
    for r in table:
        print(r)


if __name__ == '__main__':
    main()
