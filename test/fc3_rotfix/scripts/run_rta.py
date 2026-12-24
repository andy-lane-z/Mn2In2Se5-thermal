#!/usr/bin/env python3
"""RTA kappa for the FC3 rotational-fix check (HanHai, phono3py 4.4.0).

Fixed production settings (only the FC3 file changes between the two sets):
  MnIn2Se4 : test/MnIn2Se4/fit/POSCAR (7 atoms), 4x4x1 FC3 supercell,
             4x4x2 phonon supercell, primitive_matrix=[[1,1,2],[-1,-2,-1],[1,1,1]]
  Mn2In2Se5: Mn2In2Se5/fc/phono3py_disp.yaml (9-atom cell, 4x4x1), primitive_matrix="P"

Writes result.json and (with --write-kappa) kappa-m<mesh>.hdf5 in --out.
"""
import argparse
import json
import os
import time

import numpy as np
import phono3py
from phono3py.file_IO import read_fc2_from_hdf5, read_fc3_from_hdf5
from phonopy.interface.vasp import read_vasp


def build(material, indir, fc2, fc3):
    if material == 'MnIn2Se4':
        uc = read_vasp(os.path.join(indir, 'POSCAR'))
        ph3 = phono3py.Phono3py(
            uc,
            supercell_matrix=[[4, 0, 0], [0, 4, 0], [0, 0, 1]],
            phonon_supercell_matrix=[[4, 0, 0], [0, 4, 0], [0, 0, 2]],
            primitive_matrix=[[1, 1, 2], [-1, -2, -1], [1, 1, 1]],
            log_level=0)
    elif material == 'Mn2In2Se5':
        p = phono3py.load(os.path.join(indir, 'phono3py_disp.yaml'),
                          produce_fc=False, log_level=0)
        ph3 = phono3py.Phono3py(
            p.unitcell, supercell_matrix=np.array(p.supercell_matrix, int),
            primitive_matrix='P', log_level=0)
    else:
        raise SystemExit('unknown material ' + material)
    ph3.fc2 = read_fc2_from_hdf5(fc2)
    ph3.fc3 = read_fc3_from_hdf5(fc3)
    return ph3


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--material', required=True, choices=['MnIn2Se4', 'Mn2In2Se5'])
    ap.add_argument('--indir', required=True)
    ap.add_argument('--fc2', required=True)
    ap.add_argument('--fc3', required=True)
    ap.add_argument('--mesh', nargs=3, type=int, required=True)
    ap.add_argument('--temps', nargs='+', type=float, default=[300.0])
    ap.add_argument('--isotope', action='store_true')
    ap.add_argument('--write-kappa', action='store_true')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    out = os.path.abspath(a.out)
    os.makedirs(out, exist_ok=True)
    os.chdir(out)
    ph3 = build(a.material, a.indir, a.fc2, a.fc3)
    ph3.mesh_numbers = a.mesh
    ph3.init_phph_interaction()
    print('start', a.material, 'mesh', a.mesh, 'iso', a.isotope,
          'T', a.temps, 'fc3', a.fc3, flush=True)
    t0 = time.time()
    ph3.run_thermal_conductivity(temperatures=a.temps, is_isotope=a.isotope,
                                 write_kappa=a.write_kappa, log_level=0)
    dt = time.time() - t0
    k = np.asarray(ph3.thermal_conductivity.kappa, float).reshape(len(a.temps), 6)
    res = {
        'material': a.material, 'method': 'RTA', 'mesh': a.mesh,
        'T_K': [float(t) for t in a.temps], 'isotope': bool(a.isotope),
        'fc2': a.fc2, 'fc3': a.fc3,
        'inplane': [float(0.5 * (r[0] + r[1])) for r in k],
        'kappa_xx': [float(r[0]) for r in k],
        'kappa_yy': [float(r[1]) for r in k],
        'kappa_zz': [float(r[2]) for r in k],
        'seconds': round(dt, 1), 'phono3py': phono3py.__version__,
    }
    with open('result.json', 'w') as f:
        json.dump(res, f, indent=1)
    print('result:', json.dumps({x: res[x] for x in
                                 ('mesh', 'T_K', 'inplane', 'kappa_zz', 'seconds')}),
          flush=True)
    print('DONE', flush=True)


if __name__ == '__main__':
    main()
