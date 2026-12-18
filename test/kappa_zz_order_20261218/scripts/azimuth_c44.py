#!/usr/bin/env python3
"""Scan in-plane q azimuths: velocity and c-polarisation weight of the three
acoustic branches, from a supercell FC2.  Used to check the C44 route 2
(in-plane propagating c-polarised TA) without assuming the branch from proximity.
"""
import os, sys, json, argparse
import numpy as np
from phonopy import Phonopy
from phonopy.interface.vasp import read_vasp
from phonopy.units import VaspToTHz
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fc2_common import ROOT, POSCAR, load_fc2

SUPERCELL = [[4, 0, 0], [0, 4, 0], [0, 0, 2]]

def branch_velocities(ph, qdir, t0=0.001, t1=0.02, n=25):
    pc = ph.primitive
    Bp = 2 * np.pi * np.linalg.inv(np.asarray(pc.cell)).T
    dm = ph.dynamical_matrix
    qs, fs, ws = [], [], []
    for t in np.linspace(t0, t1, n):
        q = np.asarray(qdir, float) * t
        dm.run(q)
        D = np.array(dm.dynamical_matrix)
        w, V = np.linalg.eigh(D)
        f = np.sqrt(np.abs(w)) * np.sign(w) * VaspToTHz
        qs.append(np.linalg.norm(q @ Bp)); fs.append(f[:3])
        ww = []
        for b in range(3):
            e = V[:, b].reshape(-1, 3)
            ww.append(float((np.abs(e[:, 2]) ** 2).sum() / (np.abs(e) ** 2).sum()))
        ws.append(ww)
    qs = np.array(qs); fs = np.array(fs); ws = np.array(ws)
    v = []
    for b in range(3):
        A = np.vstack([np.ones_like(qs), qs ** 2]).T
        (i0, sl), *_ = np.linalg.lstsq(A, fs[:, b] ** 2, rcond=None)
        v.append(float(np.sqrt(max(sl, 0.0)) * 2 * np.pi * 100.0))
    return np.array(v), ws.mean(axis=0)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fc2", required=True)
    ap.add_argument("--json", default=None)
    ap.add_argument("--n-az", type=int, default=24)
    a = ap.parse_args()
    p = read_vasp(POSCAR)
    ph = Phonopy(p, supercell_matrix=np.asarray(SUPERCELL), primitive_matrix=np.eye(3), log_level=0)
    ph.force_constants = load_fc2(a.fc2)
    pc = ph.primitive
    Bp = 2 * np.pi * np.linalg.inv(np.asarray(pc.cell)).T
    rho = pc.masses.sum() / pc.volume * 1.66053906660e-27 / 1e-30
    a1, a2 = np.asarray(p.cell)[0], np.asarray(p.cell)[1]
    n = np.cross(a1, a2); n /= np.linalg.norm(n)
    # orthonormal in-plane basis
    e1 = a1 - (a1 @ n) * n; e1 /= np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    rows = []
    for phi in np.linspace(0, 180, a.n_az, endpoint=False):
        t = np.deg2rad(phi)
        d = np.cos(t) * e1 + np.sin(t) * e2
        qdir = np.linalg.solve(Bp.T, d)
        qdir /= np.linalg.norm(qdir)
        v, w = branch_velocities(ph, qdir)
        ib = int(np.argmax(w))
        rows.append({"phi_deg": round(float(phi), 1),
                     "v_m_s": [round(float(x), 1) for x in v],
                     "z_weight": [round(float(x), 3) for x in w],
                     "cpol_branch": ib,
                     "v_cpol": round(float(v[ib]), 1),
                     "C44_cpol_GPa": round(float(rho * v[ib] ** 2 / 1e9), 3)})
    # q || c
    qdir_c = np.linalg.solve(Bp.T, n); qdir_c /= np.linalg.norm(qdir_c)
    vc, wc = branch_velocities(ph, qdir_c)
    c44_qc = rho * np.mean(vc[:2]) ** 2 / 1e9
    out = {"fc2": a.fc2, "rho_kg_m3": round(float(rho), 1),
           "q_parallel_c": {"v_m_s": [round(float(x), 1) for x in vc],
                            "C44_GPa": round(float(c44_qc), 3)},
           "in_plane_azimuths": rows}
    print(f"q||c: v={np.round(vc,1)} m/s  C44={c44_qc:.3f} GPa")
    print(f"{'phi':>6} {'v_acoustic (m/s)':>34} {'z-weight':>22} {'C44(c-pol)':>10}")
    for r in rows:
        print(f"{r['phi_deg']:6.1f} {str(r['v_m_s']):>34} {str(r['z_weight']):>22} {r['C44_cpol_GPa']:10.3f}")
    if a.json:
        json.dump(out, open(a.json, "w"), indent=1)
        print("wrote", a.json)

if __name__ == "__main__":
    main()
