#!/usr/bin/env python3
"""Print the two C44 routes for one FC2 hdf5 (q||c TA and in-plane c-pol TA)."""
import os, sys, json, argparse
import numpy as np, h5py
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fc2_common import c44_routes, load_fc2
ap = argparse.ArgumentParser()
ap.add_argument('--fc2', nargs='+', required=True)
ap.add_argument('--json', default=None)
a = ap.parse_args()
out = {}
for f in a.fc2:
    try:
        fc = load_fc2(f)
    except Exception as e:
        print('SKIP', f, e); continue
    if fc.shape[:2] != (224, 224):
        print('SKIP', f, 'shape', fc.shape); continue
    c1, c2, det = c44_routes(fc, os.path.basename(f))
    print(f'{os.path.basename(f)}: C44(q||c) = {c1:.3f} GPa, C44(in-plane c-pol) = {c2:.3f} GPa; v_qc={det["v_qc_m_s"]} v_ip={det["v_inplane_m_s"]} z-weight={det["cpol_z_weights"]}', flush=True)
    out[os.path.basename(f)] = {'C44_qc_GPa': round(c1, 3), 'C44_inplane_cpol_GPa': round(c2, 3), **det}
if a.json:
    json.dump(out, open(a.json, 'w'), indent=1)
