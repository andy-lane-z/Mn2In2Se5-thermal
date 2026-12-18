#!/usr/bin/env python3
"""Texture (orientation-averaging) model for the 300 K kappa_zz ordering check.

Pure post-processing (no recomputation). Reads
  * the boundary-scattering table of ../results/summary_tables.md (section B, L = 0.01-0.5 um)
    and its L = infinity rows from section A (the old FC2/FC3 baseline): 300 K RTA,
    20^3 mesh, natural isotopes, kappa_zz = rest term (total minus the first Gamma-Z q-point);
  * the 303 K experimental kappa_tot of experiment/kappa_tot_digitized.csv.
and writes texture_model.csv next to this script.

Model
-----
Uniaxial grains, axisymmetric texture about the pressing direction:
    f = <cos^2 theta>,  theta = angle between a grain's c axis and the pressing direction
    (f = 1/3 for a random texture, f = 1 for perfectly aligned grains).
    Para = kappa_in + (kappa_zz - kappa_in) * f
    Perp = kappa_in + (kappa_zz - kappa_in) * (1 - f) / 2

Outputs (one row per L and material)
------------------------------------
1. f* at which both materials have the same Para:
       f* = (kappa_in,124 - kappa_in,215)
            / [(kappa_in,124 - kappa_zz,124) - (kappa_in,215 - kappa_zz,215)]
   plus the check whether Perp(Mn2In2Se5) < Perp(MnIn2Se4) for every f in [0, 1].
2. the f and the scale s = experimental / model that reproduce the measured Perp/Para
   ratio of each sample -- INFERRED FROM THE RATIO, NOT MEASURED.
"""
import argparse
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
MATS = ('MnIn2Se4', 'Mn2In2Se5')
T_EXP = 303.0

# 303 K experimental kappa_tot (W/mK), identical to the rows of
# experiment/kappa_tot_digitized.csv; used only if that file is not found.
EXP_FALLBACK = {'MnIn2Se4': {'Perp': 0.933, 'Para': 0.485},
                'Mn2In2Se5': {'Perp': 0.741, 'Para': 0.320}}


def parse_summary(path):
    """{L_key: {material: {"inplane": x, "kzz_rest": y}}}; L_key is a float or the string "inf"."""
    data = {}
    section = None
    for line in path.read_text().splitlines():
        s = line.strip()
        if s.startswith('## A.'):
            section = 'A'
            continue
        if s.startswith('## B.'):
            section = 'B'
            continue
        if s.startswith('## '):
            section = None
            continue
        if section is None or not s.startswith('|') or set(s) <= set('|-: '):
            continue
        cells = [c.strip() for c in s.strip('|').split('|')]
        if section == 'A':
            # the baseline rows of section A are the L = infinity boundary values
            name = cells[0]
            if name.startswith('MnIn2Se4 old (phonopy'):
                data['inf'] = {'MnIn2Se4': {'inplane': float(cells[1]), 'kzz_rest': float(cells[3])}}
            elif name.startswith('Mn2In2Se5 old (fc/'):
                data.setdefault('inf', {})['Mn2In2Se5'] = {'inplane': float(cells[1]), 'kzz_rest': float(cells[3])}
        else:
            try:
                L = float(cells[0])
            except ValueError:
                continue  # header row
            data[L] = {'MnIn2Se4': {'inplane': float(cells[1]), 'kzz_rest': float(cells[3])},
                       'Mn2In2Se5': {'inplane': float(cells[4]), 'kzz_rest': float(cells[6])}}
    return data


def find_experiment():
    for base in (HERE.parent.parent.parent, HERE.parent, HERE):
        p = base / 'experiment' / 'kappa_tot_digitized.csv'
        if p.exists():
            return p, str(p.relative_to(base))
    return None, None


def parse_experiment(path):
    """303 K kappa_tot per material and direction from the digitised experiment CSV."""
    out = {}
    with open(path, newline='') as fh:
        rows = [l for l in fh if not l.lstrip().startswith('#')]
    for r in csv.DictReader(rows):
        if abs(float(r['T_K']) - T_EXP) < 1e-6:
            out.setdefault(r['material'], {})[r['direction']] = float(r['kappa_tot_WmK'])
    return out


def infer_f(kin, kzz, ratio):
    """f from Perp(f)/Para(f) = ratio (linear in f, exact solution)."""
    d = kzz - kin
    return (kin * (1.0 - ratio) + d / 2.0) / (d * (ratio + 0.5))


COLS = ['L_um', 'material', 'kappa_in_W_mK', 'kappa_zz_rest_W_mK',
        'f_star_Para_equal', 'Para_at_f_star_W_mK', 'Perp_at_f_star_W_mK',
        'Perp_215_minus_Perp_124_at_f0_W_mK', 'Perp_215_minus_Perp_124_at_f1_W_mK',
        'Perp_215_lower_for_all_f_0_1',
        'Para_exp_303K_W_mK', 'Perp_exp_303K_W_mK', 'ratio_Perp_over_Para_exp',
        'f_inferred_not_measured', 's_inferred_not_measured', 'ratio_Perp_over_Para_model']


def build_rows(summary, exp):
    Ls = sorted(L for L in summary if L != 'inf') + ['inf']
    rows = []
    for L in Ls:
        v = summary[L]
        kin124, kzz124 = v['MnIn2Se4']['inplane'], v['MnIn2Se4']['kzz_rest']
        kin215, kzz215 = v['Mn2In2Se5']['inplane'], v['Mn2In2Se5']['kzz_rest']
        d124, d215 = kzz124 - kin124, kzz215 - kin215
        fstar = (kin124 - kin215) / ((kin124 - kzz124) - (kin215 - kzz215))
        para_star = kin124 + d124 * fstar
        d0 = (kin215 + d215 / 2) - (kin124 + d124 / 2)   # Perp_215 - Perp_124 at f = 0
        d1 = kin215 - kin124                              # Perp_215 - Perp_124 at f = 1
        always_lower = max(d0, d1) < 0.0                  # linear in f -> endpoint check
        for m in MATS:
            kin, kzz = v[m]['inplane'], v[m]['kzz_rest']
            d = kzz - kin
            pa, pe = exp[m]['Para'], exp[m]['Perp']
            r = pe / pa
            f = infer_f(kin, kzz, r)
            para_m = kin + d * f
            s = pa / para_m
            ratio_model = (kin + d * (1 - f) / 2) / para_m
            rows.append([('inf' if L == 'inf' else f'{L:g}'), m,
                         f'{kin:.4f}', f'{kzz:.4f}',
                         f'{fstar:.4f}', f'{para_star:.4f}', f'{kin + d * (1 - fstar) / 2:.4f}',
                         f'{d0:.4f}', f'{d1:.4f}', 'yes' if always_lower else 'no',
                         f'{pa:.4f}', f'{pe:.4f}', f'{r:.4f}',
                         f'{f:.4f}', f'{s:.4f}', f'{ratio_model:.4f}'])
    return rows


HEADER = [
    '# Texture (orientation-averaging) model for the 300 K kappa_zz ordering check.',
    '# Script: texture_model.py (this directory). Inputs: ../results/summary_tables.md (sections A/B);',
    '#   experiment: {exp_src}.',
    '# Kappa values: 300 K RTA, 20^3 mesh, natural isotopes; kappa_in = in-plane, kappa_zz_rest = rest term',
    '#   (kappa_zz total minus the first Gamma-Z q-point).',
    '# Model: f = <cos^2 theta> (theta = c-axis / pressing-direction angle; 1/3 random):',
    '#   Para = kappa_in + (kappa_zz - kappa_in) * f',
    '#   Perp = kappa_in + (kappa_zz - kappa_in) * (1 - f) / 2',
    '# L_um = inf is the L = infinity baseline (section A old FC2/FC3 rows).',
    '# f_star_Para_equal: f at which Para(MnIn2Se4) = Para(Mn2In2Se5).',
    '# Perp_215_minus_Perp_124_at_f0 / _at_f1: Perp(Mn2In2Se5) - Perp(MnIn2Se4) at f = 0 and f = 1',
    '#   (linear in f, so both < 0 <=> Mn2In2Se5 Perp is lower for every f in [0, 1]).',
    '# inferred, not measured: f_inferred_not_measured and s_inferred_not_measured are inferred from the',
    '#   measured Perp/Para ratio (s = experimental / model); they are NOT directly measured.',
    '# Experiment: 303 K kappa_tot (kappa_e not subtracted): MnIn2Se4 Perp 0.933 / Para 0.485,',
    '#   Mn2In2Se5 Perp 0.741 / Para 0.320 (W/mK).',
    '# Limitation: the model is an arithmetic average over orientations (parallel approximation, upper bound).',
]


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument('--summary', default=str(HERE.parent / 'results' / 'summary_tables.md'))
    ap.add_argument('--experiment', default=None)
    ap.add_argument('--out', default=str(HERE / 'texture_model.csv'))
    a = ap.parse_args()

    summary = parse_summary(Path(a.summary))
    if a.experiment:
        exp_path, exp_src = Path(a.experiment), str(a.experiment)
    else:
        exp_path, exp_src = find_experiment()
    if exp_path is not None:
        exp = parse_experiment(exp_path)
    else:
        exp = EXP_FALLBACK
        exp_src = 'embedded 303 K values (experiment/kappa_tot_digitized.csv not found)'
    for m in MATS:
        assert m in summary['inf'] and m in exp, (m, 'missing input')

    rows = build_rows(summary, exp)
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, 'w', newline='') as fh:
        for l in HEADER:
            fh.write(l.format(exp_src=exp_src) + '\n')
        w = csv.writer(fh)
        w.writerow(COLS)
        w.writerows(rows)

    print(f'wrote {out} ({len(rows)} rows)')
    print(f'experiment source: {exp_src}')
    print()
    print('L       f*      dPerp(f=0)  dPerp(f=1)  Perp215 lower | inferred f (124 / 215)   s (124 / 215)')
    for i in range(0, len(rows), 2):
        r0, r1 = rows[i], rows[i + 1]
        print(f'{r0[0]:5s} {r0[4]:>9s} {r0[7]:>11s} {r0[8]:>11s} {r0[9]:>14s} | '
              f'{r0[13]} / {r1[13]}        {r0[14]} / {r1[14]}')


if __name__ == '__main__':
    main()
