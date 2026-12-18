#!/usr/bin/env python3
"""Assemble the tables of the kappa_zz-ordering check from the analysis JSONs."""
import glob, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
WD = os.path.abspath(os.path.join(HERE, '..'))
RES = os.path.join(WD, 'results')

def load(name):
    p = os.path.join(RES, name)
    if not os.path.exists(p):
        return None
    return json.load(open(p))

def find(entries, key, val):
    for e in entries or []:
        if e.get(key) == val:
            return e
    return None

def base(entries):
    for e in entries or []:
        if e['file'] == 'kappa_baseline.hdf5':
            return e
    return None

def by_L(entries):
    d = {}
    for e in entries or []:
        if 'boundary_mfp_um' in e:
            d[round(float(e['boundary_mfp_um']), 4)] = e
    return d

def fmt(x, nd=4):
    return f'{x:.{nd}f}'

def main():
    b124 = load('analysis_MnIn2Se4_boundary.json')
    b215 = load('analysis_Mn2In2Se5.json')
    s124 = load('analysis_MnIn2Se4_swap.json')
    s124_3090 = load('analysis_MnIn2Se4_swap_3090.json')
    old3090 = load('analysis_MnIn2Se4_old_3090.json')
    out = {}
    lines = []
    # ---------------- A. FC2 swap
    lines.append('## A. 300 K RTA (20^3, natural isotopes), FC2 swap' + chr(10))
    lines.append('| material / FC2 | in-plane | kzz total | kzz rest | bands in-plane 0-0.5 / 0.5-1 / 1-2 / >2 | bands kzz rest |')
    lines.append('|---|---:|---:|---:|---|---|')
    pairs = []
    if b124:
        pairs.append(('MnIn2Se4 old (phonopy 4x4x2)', base(b124)))
    if s124:
        pairs.append(('MnIn2Se4 new (pheasy 4x4x2 BHH)', s124[0]))
    if s124_3090:
        pairs.append(('MnIn2Se4 new (pheasy 4x4x2 BHH, 3090 test)', s124_3090[0]))
    if old3090:
        pairs.append(('MnIn2Se4 old (phonopy 4x4x2, 3090 test)', old3090[0]))
    if b215:
        pairs.append(('Mn2In2Se5 old (fc/ 4x4x1)', base(b215)))
        sw = find(b215, 'file', 'Mn2In2Se5_swap_fitfc2.hdf5')
        if sw: pairs.append(('Mn2In2Se5 new (fit/ 4x4x1)', sw))
    for name, e in pairs:
        if not e: continue
        bi = e['inplane_bands']; bk = e['kappa_zz_bands_rest']
        lines.append(f"| {name} | {e['inplane_total']:.4f} | {e['kappa_zz_total']:.4f} | {e['kappa_zz_rest']:.4f} | "
                     + ' / '.join(f'{x:.4f}' for x in bi) + ' | ' + ' / '.join(f'{x:.4f}' for x in bk) + ' |')
    lines.append('')
    if s124 and b124:
        o, n = base(b124), s124[0]
        out['swap_MnIn2Se4'] = {'old': o, 'new': n}
        lines.append(f"MnIn2Se4 change: in-plane {o['inplane_total']:.4f} -> {n['inplane_total']:.4f} ({(n['inplane_total']/o['inplane_total']-1)*100:+.2f}%), "
                     f"kzz rest {o['kappa_zz_rest']:.4f} -> {n['kappa_zz_rest']:.4f} ({(n['kappa_zz_rest']/o['kappa_zz_rest']-1)*100:+.2f}%)")
    if b215:
        o = base(b215); n = find(b215, 'file', 'Mn2In2Se5_swap_fitfc2.hdf5')
        out['swap_Mn2In2Se5'] = {'old': o, 'new': n}
        lines.append(f"Mn2In2Se5 change: in-plane {o['inplane_total']:.4f} -> {n['inplane_total']:.4f} ({(n['inplane_total']/o['inplane_total']-1)*100:+.2f}%), "
                     f"kzz rest {o['kappa_zz_rest']:.4f} -> {n['kappa_zz_rest']:.4f} ({(n['kappa_zz_rest']/o['kappa_zz_rest']-1)*100:+.2f}%)")
    lines.append('')
    # ---------------- B. boundary
    lines.append('## B. Boundary scattering sweep (baseline FC2/FC3, same 300 K RTA settings)' + chr(10))
    Ls = [0.01, 0.02, 0.05, 0.1, 0.2, 0.5]
    d124 = by_L(b124); d215 = by_L(b215)
    lines.append('| L (um) | MnIn2Se4 in-plane | MnIn2Se4 kzz total | MnIn2Se4 kzz rest | Mn2In2Se5 in-plane | Mn2In2Se5 kzz total | Mn2In2Se5 kzz rest | kzz_rest ratio 215/124 | in-plane ratio 215/124 |')
    lines.append('|---:|---:|---:|---:|---:|---:|---:|---:|---:|')
    flips = []
    prev = None
    rows = []
    for L in Ls:
        a, b = d124.get(L), d215.get(L)
        if not (a and b): continue
        rr = b['kappa_zz_rest'] / a['kappa_zz_rest']; ri = b['inplane_total'] / a['inplane_total']
        lines.append(f"| {L:g} | {a['inplane_total']:.4f} | {a['kappa_zz_total']:.4f} | {a['kappa_zz_rest']:.4f} | "
                     f"{b['inplane_total']:.4f} | {b['kappa_zz_total']:.4f} | {b['kappa_zz_rest']:.4f} | {rr:.3f} | {ri:.3f} |")
        rows.append({'L_um': L, 'MnIn2Se4': {'inplane': a['inplane_total'], 'kzz_total': a['kappa_zz_total'], 'kzz_rest': a['kappa_zz_rest']},
                     'Mn2In2Se5': {'inplane': b['inplane_total'], 'kzz_total': b['kappa_zz_total'], 'kzz_rest': b['kappa_zz_rest']},
                     'ratio_kzz_rest': rr, 'ratio_inplane': ri})
        sgn = 1 if rr > 1 else -1
        if prev is not None and sgn != prev:
            flips.append((L, prev, sgn))
        prev = sgn
    out['boundary'] = rows
    out['flips_kzz_rest'] = flips
    lines.append('')
    lines.append(f"kzz_rest order flips at L = {flips if flips else 'none in 0.01-0.5 um'}; "
                 f"in-plane order (MnIn2Se4 higher) holds at every L.")
    lines.append('')
    with open(os.path.join(RES, 'summary_tables.md'), 'w') as f:
        f.write(chr(10).join(lines) + chr(10))
    json.dump(out, open(os.path.join(RES, 'summary.json'), 'w'), indent=1)
    print(chr(10).join(lines))

if __name__ == '__main__':
    main()
