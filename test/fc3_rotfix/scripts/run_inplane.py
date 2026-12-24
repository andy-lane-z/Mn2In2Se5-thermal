#!/usr/bin/env python3
"""LBTE + Wigner-coherence kappa for the FC3 rotational-fix check (phono3py 4.4.0).

Follows the production drivers:
  MnIn2Se4  : test/figures/kappa_vs_T/jobs_lbte_wigner/run_lbte_wigner.py
              (14^3; LBTE; coherence with transport_type="IBDB19" -- the 4.4.0
              SMM19 value is invalid for MnIn2Se4, REPORT_MnIn2Se4_20261115.md §7)
  Mn2In2Se5 : test/Mn2In2Se5/lbte_wigner_m16/ (16^3; LBTE + coherence)
plus the kappa_zz / gamma-line / vca material settings of the repository:
  MnIn2Se4 : POSCAR fit/POSCAR, 4x4x1 FC3, 4x4x2 FC2, pmat=[[1,1,2],[-1,-2,-1],[1,1,1]]
  Mn2In2Se5: Mn2In2Se5/fc/phono3py_disp.yaml, 4x4x1, pmat="P"

Each step is independent and written to its own JSON immediately, so a killed
job loses only the step in progress and a job can be restarted (existing step
files are skipped).  Temperature chunks of one material are combined later.

Output files in --out:
  result_rta.json
  result_lbte.json
  result_coherence_<variant>.json      (variant: IBDB19 / SMM19)
  result.json                          (combined, when every requested step is present)
"""
import argparse
import json
import os
import time

import numpy as np
import phono3py
from phono3py.file_IO import read_fc2_from_hdf5, read_fc3_from_hdf5
from phonopy.interface.vasp import read_vasp


def snap(k, nT):
    a = np.asarray(k, float).reshape(nT, 6)
    return {
        'inplane': [float(0.5 * (r[0] + r[1])) for r in a],
        'kappa_zz': [float(r[2]) for r in a],
    }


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
    ap.add_argument('--mesh', type=int, required=True)
    ap.add_argument('--temps', nargs='+', type=float, required=True)
    ap.add_argument('--steps', nargs='+', default=['rta', 'lbte', 'coherence'],
                    choices=['rta', 'lbte', 'coherence'])
    ap.add_argument('--variants', nargs='+', default=['IBDB19'],
                    help='coherence transports (4.x): IBDB19 / SMM19 / NJC23')
    ap.add_argument('--isotope', action='store_true', default=True)
    ap.add_argument('--no-isotope', dest='isotope', action='store_false')
    ap.add_argument('--force', action='store_true', help='recompute existing step files')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    out = os.path.abspath(a.out)
    os.makedirs(out, exist_ok=True)
    os.chdir(out)
    nT = len(a.temps)
    meta = {
        'material': a.material, 'mesh': [a.mesh] * 3,
        'T_K': [float(t) for t in a.temps], 'isotope': bool(a.isotope),
        'fc2': a.fc2, 'fc3': a.fc3,
        'phono3py': phono3py.__version__,
        'primitive_matrix': 'P' if a.material == 'Mn2In2Se5'
                            else [[1, 1, 2], [-1, -2, -1], [1, 1, 1]],
    }
    combined = dict(meta)
    combined['steps'] = {}

    for step in a.steps:
        jobs = []
        if step == 'coherence':
            for v in a.variants:
                jobs.append(('coherence_' + v, step, v))
        else:
            jobs.append((step, step, None))
        for key, kind, variant in jobs:
            major = int(phono3py.__version__.split('.')[0])
            if major < 4 and kind == 'coherence':
                key = 'coherence_SMM19'   # 3.x conductivity_type="wigner" is SMM19
            fn = f'result_{key}.json'
            if os.path.exists(fn) and not a.force:
                print('[skip]', fn, flush=True)
                combined['steps'][key] = json.load(open(fn))
                continue
            ph3 = build(a.material, a.indir, a.fc2, a.fc3)
            ph3.mesh_numbers = [a.mesh] * 3
            ph3.init_phph_interaction()
            print(f'start {a.material} {key} {a.mesh}^3 {nT} T', flush=True)
            t0 = time.time()
            if kind == 'rta':
                ph3.run_thermal_conductivity(
                    temperatures=a.temps, is_isotope=a.isotope, log_level=0)
                tc = ph3.thermal_conductivity
                res = {'TOT': snap(tc.kappa, nT)}
            elif kind == 'lbte':
                ph3.run_thermal_conductivity(
                    temperatures=a.temps, is_LBTE=True, is_isotope=a.isotope,
                    log_level=0)
                tc = ph3.thermal_conductivity
                res = {'population_LBTE': snap(tc.kappa, nT)}
            else:
                major = int(phono3py.__version__.split('.')[0])
                if major < 4:
                    # phono3py 3.x: conductivity_type="wigner" is SMM19
                    ph3.run_thermal_conductivity(
                        temperatures=a.temps, is_isotope=a.isotope,
                        conductivity_type='wigner', log_level=0)
                    tc = ph3.thermal_conductivity
                    res = {
                        'TOT': snap(tc.kappa_TOT_RTA, nT),
                        'population': snap(tc.kappa_P_RTA, nT),
                        'coherence': snap(tc.kappa_C, nT),
                    }
                else:
                    ph3.run_thermal_conductivity(
                        temperatures=a.temps, is_isotope=a.isotope,
                        transport_type=variant, log_level=0)
                    tc = ph3.thermal_conductivity
                    ex = tc.get_extra_kappa_output()
                    res = {
                        'TOT': snap(tc.kappa, nT),
                        'population': snap(ex['kappa_intra'], nT),
                        'coherence': snap(ex['kappa_inter'], nT),
                    }
            dt = round(time.time() - t0, 1)
            res.update(meta)
            res['step'] = key
            res['seconds'] = dt
            with open(fn, 'w') as f:
                json.dump(res, f, indent=1)
            print('  wrote', fn, 'in', dt, 's; inplane TOT',
                  res.get('TOT', res.get('population_LBTE'))['inplane'], flush=True)
            combined['steps'][key] = res

    if all(any(k == st or k.startswith(st + '_') for k in combined['steps'])
           for st in a.steps):
        combined['status'] = 'complete'
    else:
        combined['status'] = 'partial'
    with open('result.json', 'w') as f:
        json.dump(combined, f, indent=1)
    print('DONE', combined['status'], flush=True)


if __name__ == '__main__':
    main()
