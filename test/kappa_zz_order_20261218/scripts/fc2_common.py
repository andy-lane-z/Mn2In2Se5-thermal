#!/usr/bin/env python3
"""Shared helpers for the kappa_zz-order check: load an FC2, compute the two C44
routes (q || c interlayer TA, and in-plane q with c-polarised TA) with the branch
identified from the dynamical-matrix eigenvectors (not by proximity), and load
the 4x4x2 MnIn2Se4 supercell.

Conventions
-----------
* MnIn2Se4 POSCAR = 7-atom primitive cell; supercell matrix diag(4,4,2), 224 atoms.
  The frames' supercell ordering (phonopy_disp.yaml) is the ordering of fc2.hdf5.
* C44(q||c TA) = rho * v_TA^2; C44(in-plane c-pol TA) = rho * v_cpol^2.
  For a rotationally invariant FC2 the two must agree (and both equal the DFT
  elastic C44 = 9.402 GPa, REF).
"""
import os
import numpy as np
import h5py
from phonopy import Phonopy
from phonopy.interface.vasp import read_vasp
from phonopy.units import VaspToTHz

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get("KAPPA_ZZ_ROOT") or os.path.abspath(os.path.join(HERE, "..", "..", ".."))
POSCAR = os.path.join(ROOT, "test", "MnIn2Se4", "fit", "POSCAR")
SUPERCELL = [[4, 0, 0], [0, 4, 0], [0, 0, 2]]
REF_C44_GPA = 9.402


def load_fc2(path):
    with h5py.File(path) as h:
        if "force_constants" in h:
            return h["force_constants"][()]
        return h["fc2"][()]


def save_fc2(path, fc, key="force_constants"):
    with h5py.File(path, "w") as h:
        h.create_dataset(key, data=np.asarray(fc))


def make_phonopy(fc=None, poscar=POSCAR):
    ph = Phonopy(read_vasp(poscar), supercell_matrix=np.asarray(SUPERCELL),
                 primitive_matrix=np.eye(3), log_level=0)
    if fc is not None:
        ph.force_constants = fc
    return ph


def c44_routes(fc, label="", verbose=False, poscar=POSCAR):
    """Return (C44_qc, C44_inplane, detail) in GPa."""
    ph = make_phonopy(fc, poscar)
    pc = ph.primitive
    Bp = 2 * np.pi * np.linalg.inv(np.asarray(pc.cell)).T
    rho = pc.masses.sum() / pc.volume * 1.66053906660e-27 / 1e-30
    a1, a2 = np.asarray(ph.unitcell.cell)[0], np.asarray(ph.unitcell.cell)[1]
    n = np.cross(a1, a2); n /= np.linalg.norm(n)
    b1 = Bp[0]; ip = b1 - (b1 @ n) * n
    u_ip = np.linalg.solve(Bp.T, ip / np.linalg.norm(ip)); u_ip /= np.linalg.norm(u_ip)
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

    def fitv(qs, f):
        A = np.vstack([np.ones_like(qs), qs ** 2]).T
        (i0, sl), *_ = np.linalg.lstsq(A, f ** 2, rcond=None)
        return float(np.sqrt(max(sl, 0.0)) * 2 * np.pi * 100.0)

    qs, fs, _ = scan([0, 0, 1])            # q || c : TA pair and LA
    vc = np.array([fitv(qs, fs[:, b]) for b in range(3)])
    c44_qc = float(rho * np.mean(vc[:2]) ** 2 / 1e9)

    qs, fs, ws = scan(u_ip, pol=True)       # in-plane q : identify c-polarised branch
    wmean = ws.mean(axis=0)
    ib = int(np.argmax(wmean))
    v_pol = fitv(qs, fs[:, ib])
    c44_ip = float(rho * v_pol ** 2 / 1e9)
    v_all = [fitv(qs, fs[:, b]) for b in range(3)]
    detail = {"v_qc_m_s": [round(float(x), 1) for x in vc],
              "v_inplane_m_s": [round(float(x), 1) for x in v_all],
              "cpol_branch": ib, "cpol_z_weights": [round(float(x), 3) for x in wmean],
              "rho_kg_m3": round(float(rho), 1), "label": label}
    if verbose:
        print(f"  {label}: q||c v={np.round(vc,1)} C44={c44_qc:.3f} | in-plane v={np.round(v_all,1)} "
              f"c-pol branch={ib} z-w={np.round(wmean,3)} C44={c44_ip:.3f}")
    return c44_qc, c44_ip, detail
