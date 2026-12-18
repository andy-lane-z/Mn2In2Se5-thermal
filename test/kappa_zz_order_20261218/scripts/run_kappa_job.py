#!/usr/bin/env python3
"""HanHai job driver: 300 K RTA kappa (20^3, natural isotopes) for the
kappa_zz-order check. Runs on the cluster only (no local computation).

Materials / inputs (same settings as the 300 K kappa_baseline runs):
  MnIn2Se4 : POSCAR 7 atoms, supercell 4x4x1 (FC3 6.45 A), phonon supercell
             4x4x2 (FC2), primitive_matrix [[1,1,2],[-1,-2,-1],[1,1,1]]
  Mn2In2Se5: 9-atom cell (phono3py_disp.yaml), supercell 4x4x1, primitive P

Modes:
  --boundary-mfp L   evaluate at fixed boundary MFP in micrometre (one L per call)
"""
import argparse
import json
import os
import time

import numpy as np
import phono3py
from phonopy.interface.vasp import read_vasp
from phono3py.file_IO import read_fc2_from_hdf5, read_fc3_from_hdf5

MESH = [20, 20, 20]


def build(material, fc2, fc3, indir):
    if material == 'MnIn2Se4':
        uc = read_vasp(os.path.join(indir, 'POSCAR'))
        ph3 = phono3py.Phono3py(
            uc,
            supercell_matrix=[[4, 0, 0], [0, 4, 0], [0, 0, 1]],
            phonon_supercell_matrix=[[4, 0, 0], [0, 4, 0], [0, 0, 2]],
            primitive_matrix=[[1, 1, 2], [-1, -2, -1], [1, 1, 1]],
            log_level=0,
        )
    elif material == 'Mn2In2Se5':
        p = phono3py.load(os.path.join(indir, 'phono3py_disp.yaml'),
                          produce_fc=False, log_level=0)
        ph3 = phono3py.Phono3py(
            p.unitcell,
            supercell_matrix=np.array(p.supercell_matrix, int),
            primitive_matrix='P',
            log_level=0,
        )
    else:
        raise SystemExit('unknown material ' + material)
    ph3.fc2 = read_fc2_from_hdf5(fc2)
    ph3.fc3 = read_fc3_from_hdf5(fc3)
    ph3.mesh_numbers = MESH
    return ph3


def snap(k):
    a = np.asarray(k).reshape(-1, 6)[0]
    return {'inplane': float(0.5 * (a[0] + a[1])), 'kappa_zz': float(a[2])}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--material', required=True, choices=['MnIn2Se4', 'Mn2In2Se5'])
    ap.add_argument('--fc2', required=True)
    ap.add_argument('--fc3', required=True)
    ap.add_argument('--indir', default='in')
    ap.add_argument('--out', required=True)
    ap.add_argument('--boundary-mfp', type=float, default=None)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    indir = a.indir if os.path.isabs(a.indir) else os.path.abspath(a.indir)
    os.chdir(a.out)
    ph3 = build(a.material, a.fc2, a.fc3, indir)
    ph3.init_phph_interaction()
    t0 = time.time()
    ph3.run_thermal_conductivity(temperatures=[300.0], is_isotope=True,
                                 boundary_mfp=a.boundary_mfp, write_kappa=True,
                                 log_level=0)
    res = snap(ph3.thermal_conductivity.kappa)
    res['material'] = a.material
    res['mesh'] = MESH
    res['T_K'] = 300.0
    res['is_isotope'] = True
    res['fc2'] = a.fc2
    res['fc3'] = a.fc3
    res['boundary_mfp_um'] = a.boundary_mfp
    res['seconds'] = round(time.time() - t0, 1)
    with open(os.path.join(a.out, 'result.json'), 'w') as f:
        json.dump(res, f, indent=1)
    print(json.dumps(res, indent=1), flush=True)
    print('DONE', flush=True)


if __name__ == '__main__':
    main()
