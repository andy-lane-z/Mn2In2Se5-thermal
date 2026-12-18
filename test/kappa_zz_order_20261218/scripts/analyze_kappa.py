#!/usr/bin/env python3
"""Analyse phono3py RTA kappa hdf5 (20^3, 300 K): in-plane kappa, kappa_zz total,
kappa_zz rest-of-zone (first Gamma-Z q-point removed) and frequency-band
contributions (0-0.5, 0.5-1, 1-2, >2 THz).

Gamma-Z line: same definition as test/MnIn2Se4/kappa_zz_decompose.py (q-point on
the layer-normal line, in-plane Cartesian component zero).  MnIn2Se4: POSCAR
7 atoms, primitive_matrix [[1,1,2],[-1,-2,-1],[1,1,1]]; Mn2In2Se5: 9-atom cell,
primitive_matrix P.
"""
import argparse, json, os
import numpy as np, h5py
from phonopy.interface.vasp import read_vasp

BANDS = [(0.0, 0.5), (0.5, 1.0), (1.0, 2.0), (2.0, 1e9)]
BAND_LABELS = ['0-0.5', '0.5-1', '1-2', '>2']

def reciprocal_rows(poscar, pmat):
    cell = read_vasp(poscar)
    lat_p = (np.asarray(cell.cell).T @ np.asarray(pmat, float).reshape(3, 3)).T
    return np.linalg.inv(lat_p).T

def min_image_cart(q_red, rec):
    q = np.asarray(q_red, float)
    q = q - np.round(q)
    shifts = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])
    cand = (q[:, None, :] + shifts[None]) @ rec
    best = np.argmin(np.linalg.norm(cand, axis=2), axis=1)
    return cand[np.arange(len(q)), best]

def analyse(h5path, poscar, pmat, temp_index=0):
    with h5py.File(h5path, 'r') as h:
        d = {k: h[k][()] for k in h}
    freq = np.asarray(d['frequency'])            # (nq, nb) THz
    w = np.asarray(d['weight'])
    n_bz = int(w.sum())
    mk = np.asarray(d['mode_kappa'])[temp_index] / n_bz   # (nq, nb, 6)
    kip = 0.5 * (mk[:, :, 0] + mk[:, :, 1])
    kzz = mk[:, :, 2]
    rec = reciprocal_rows(poscar, pmat)
    qc = min_image_cart(d['qpoint'], rec)
    qn = np.linalg.norm(qc, axis=1)
    q_ip = np.linalg.norm(qc[:, :2], axis=1)
    on_line = (q_ip < 1e-6 * max(qn.max(), 1)) & (qn > 1e-9)
    line = np.where(on_line)[0]
    line = line[np.argsort(qn[line])]
    first = int(line[0])
    kzz_first = float(kzz[first].sum())
    kzz_tot = float(kzz.sum())
    kip_tot = float(kip.sum())
    # frequency-band sums
    def band_sums(arr, exclude_first_kzz=False):
        out = []
        for lo, hi in BANDS:
            m = (freq >= lo) & (freq < hi)
            if exclude_first_kzz:
                a = arr.copy(); a[first] = 0.0; s = float(a[m].sum())
            else:
                s = float(arr[m].sum())
            out.append(s)
        return out
    kzz_rest_arr = kzz.copy(); kzz_rest_arr[first] = 0.0
    res = {
        'file': os.path.basename(h5path), 'mesh': [int(x) for x in d['mesh']],
        'T_K': float(np.asarray(d['temperature'])[temp_index]),
        'n_bz_grid': n_bz,
        'inplane_total': kip_tot, 'kappa_zz_total': kzz_tot,
        'kappa_zz_first_gamma_z_point': kzz_first,
        'kappa_zz_rest': kzz_tot - kzz_first,
        'first_gamma_z_qpoint_index': first,
        'first_gamma_z_qpoint_reduced': np.asarray(d['qpoint'])[first].tolist(),
        'band_edges_THz': [0.0, 0.5, 1.0, 2.0],
        'inplane_bands': band_sums(kip),
        'kappa_zz_bands_total': band_sums(kzz),
        'kappa_zz_bands_rest': band_sums(kzz, exclude_first_kzz=True),
        'inplane_bands_frac': [x / kip_tot for x in band_sums(kip)],
        'kappa_zz_rest_bands_frac': [x / (kzz_tot - kzz_first) for x in band_sums(kzz, exclude_first_kzz=True)],
    }
    if 'boundary_mfp' in d:
        res['boundary_mfp_um'] = float(np.asarray(d['boundary_mfp']).ravel()[0])
    if 'gamma' in d:
        res['note_gamma_present'] = True
    return res

MATCFG = {
    'MnIn2Se4': dict(poscar='repo/test/MnIn2Se4/fit/POSCAR', pmat=[[1,1,2],[-1,-2,-1],[1,1,1]]),
    'Mn2In2Se5': dict(poscar='repo/test/Mn2In2Se5/fit/POSCAR', pmat=[[1,0,0],[0,1,0],[0,0,1]]),
}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--material', required=True, choices=['MnIn2Se4', 'Mn2In2Se5'])
    ap.add_argument('--hdf5', nargs='+', required=True)
    ap.add_argument('--json', default=None)
    a = ap.parse_args()
    cfg = MATCFG[a.material]
    out = []
    for f in a.hdf5:
        r = analyse(f, cfg['poscar'], cfg['pmat'])
        r['material'] = a.material
        out.append(r)
        print(f"{os.path.basename(os.path.dirname(f))}/{os.path.basename(f)}: "
              f"inplane={r['inplane_total']:.4f} kzz_tot={r['kappa_zz_total']:.4f} "
              f"kzz_rest={r['kappa_zz_rest']:.4f} bands_ip={np.round(r['inplane_bands'],4).tolist()} "
              f"bands_kzzrest={np.round(r['kappa_zz_bands_rest'],4).tolist()}", flush=True)
    if a.json:
        json.dump(out, open(a.json, 'w'), indent=1)
        print('wrote', a.json)

if __name__ == '__main__':
    main()
