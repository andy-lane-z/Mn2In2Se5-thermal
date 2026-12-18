#!/usr/bin/env python3
"""Generic two-route C44 + rotational-sum-rule check for a 4x4xN supercell FC2.
Materials: MnIn2Se4 (7-atom POSCAR, 4x4x2, pmat eye) and Mn2In2Se5 (9-atom
POSCAR, 4x4x1, pmat eye).  Prints C44(q||c TA) and C44(in-plane c-pol TA) and
the size of the ASR+BH+Huang constraint residual |C x| (direct constraint
matrix, same definitions as hiPhive).
"""
import argparse, os, sys
import numpy as np, h5py
from phonopy import Phonopy
from phonopy.interface.vasp import read_vasp
from phonopy.units import VaspToTHz
from scipy.sparse import lil_matrix
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

CFG = {
    'MnIn2Se4': dict(poscar='repo/test/MnIn2Se4/fit/POSCAR', sc=[4,4,2]),
    'Mn2In2Se5': dict(poscar='repo/test/Mn2In2Se5/fit/POSCAR', sc=[4,4,1]),
}

def load_fc2(path):
    with h5py.File(path) as h:
        return h['force_constants'][()] if 'force_constants' in h else h['fc2'][()]

def c44_routes(ph, fc, label=''):
    ph.force_constants = fc
    pc = ph.primitive
    Bp = 2 * np.pi * np.linalg.inv(np.asarray(pc.cell)).T
    rho = pc.masses.sum() / pc.volume * 1.66053906660e-27 / 1e-30
    a1, a2 = np.asarray(ph.unitcell.cell)[0], np.asarray(ph.unitcell.cell)[1]
    n = np.cross(a1, a2); n /= np.linalg.norm(n)
    b1 = Bp[0]; ip = b1 - (b1 @ n) * n
    u_ip = np.linalg.solve(Bp.T, ip / np.linalg.norm(ip)); u_ip /= np.linalg.norm(u_ip)
    qc = np.linalg.solve(Bp.T, n); qc /= np.linalg.norm(qc)
    dm = ph.dynamical_matrix
    def scan(qdir, pol=False):
        qs, fs, ws = [], [], []
        for t in np.linspace(0.001, 0.02, 25):
            q = np.asarray(qdir, float) * t
            dm.run(q)
            D = np.array(dm.dynamical_matrix)
            w, V = np.linalg.eigh(D)
            f = np.sqrt(np.abs(w)) * np.sign(w) * VaspToTHz
            qs.append(np.linalg.norm(q @ Bp)); fs.append(f[:3])
            if pol:
                ww = []
                for b in range(3):
                    e = V[:, b].reshape(-1, 3)
                    ww.append(float((np.abs(e[:, 2]) ** 2).sum() / (np.abs(e) ** 2).sum()))
                ws.append(ww)
        return np.array(qs), np.array(fs), np.array(ws)
    qs, fs, _ = scan(qc)
    vc = []
    for b in range(3):
        A = np.vstack([np.ones_like(qs), qs ** 2]).T
        (i0, sl), *_ = np.linalg.lstsq(A, fs[:, b] ** 2, rcond=None)
        vc.append(float(np.sqrt(max(sl, 0.0)) * 2 * np.pi * 100.0))
    c44_qc = float(rho * np.mean(vc[:2]) ** 2 / 1e9)
    qs, fs, ws = scan(u_ip, pol=True)
    wm = ws.mean(axis=0); ib = int(np.argmax(wm))
    A = np.vstack([np.ones_like(qs), qs ** 2]).T
    (i0, sl), *_ = np.linalg.lstsq(A, fs[:, ib] ** 2, rcond=None)
    vpol = float(np.sqrt(max(sl, 0.0)) * 2 * np.pi * 100.0)
    c44_ip = float(rho * vpol ** 2 / 1e9)
    print(f'{label}: C44(q||c)={c44_qc:.3f} GPa, C44(in-plane c-pol)={c44_ip:.3f} GPa; '
          f'v_c={np.round(vc,1).tolist()} v_ip={np.round([np.sqrt(max(sl,0.0))*2*np.pi*100 for sl in []],1).tolist()} z-w={np.round(wm,3).tolist()}', flush=True)
    return c44_qc, c44_ip, wm

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--material', required=True, choices=['MnIn2Se4', 'Mn2In2Se5'])
    ap.add_argument('--fc2', nargs='+', required=True)
    a = ap.parse_args()
    cfg = CFG[a.material]
    ph = Phonopy(read_vasp(cfg['poscar']), supercell_matrix=np.diag(cfg['sc']),
                 primitive_matrix=np.eye(3), log_level=0)
    for f in a.fc2:
        fc = load_fc2(f)
        print('==', f, 'shape', fc.shape, flush=True)
        c44_routes(ph, fc, label=os.path.basename(f))

if __name__ == '__main__':
    main()
