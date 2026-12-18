#!/usr/bin/env python3
"""Project a 224-atom supercell FC2 onto the rotational sum-rule subspace
(Huang + Born-Huang conditions, the same linear constraints that hiPhive's
enforce_rotational_sum_rules builds for a 2-body cluster space), keeping the
crystal symmetry.  This is the "refit with rotational-invariance constraints"
step for the 4x4x2 MnIn2Se4 FC2: the phonopy FC2 is the unconstrained
symmetry-determined fit of the 7 displacement frames; here the smallest change
(in Frobenius norm) satisfying the rotational sum rules is found.

The constraints (per primitive atom i, summed over all supercell atoms j, R_ij
minimum-image):
  Born-Huang:  sum_j [ Phi_ij^{ab} R^c - Phi_ij^{ac} R^b ] = 0
  Huang:       sum_j [ Phi_ij^{ab} R^c R^d - Phi_ij^{cd} R^a R^b ] = 0
(identical to hiPhive/core/rotational_constraints.py for 2-body clusters).
Alternating projection: rotation constraint <-> permutation+space-group symmetry.
"""
import argparse
import json
import os
import sys

import numpy as np
from scipy.sparse import lil_matrix
from phonopy import Phonopy
from phonopy.interface.vasp import read_vasp
from phonopy.harmonic.force_constants import set_permutation_symmetry, set_tensor_symmetry_PJ

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fc2_common import ROOT, POSCAR, load_fc2, save_fc2, c44_routes

DEFAULT_IN = os.path.join(ROOT, "test/MnIn2Se4/fc2_442_phonon/fc2.hdf5")
DEFAULT_OUT = os.path.join(HERE, "..", "fc2_refit", "fc2_phonopy_SRproj.hdf5")


def build_constraints(ph):
    sc = ph.supercell
    lat = np.array(sc.cell)
    N = len(sc)
    p2s = list(ph.primitive.p2s_map)
    frac = np.array(sc.scaled_positions)
    ri, rj = frac[p2s] @ lat, frac @ lat
    shifts = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)]) @ lat
    R = rj[None, :, None, :] - ri[:, None, None, :] + shifts[None, None, :, :]
    dist = np.linalg.norm(R, axis=-1)
    k = np.argmin(dist, axis=2)
    Rij = np.take_along_axis(R, k[:, :, None, None], axis=2)[:, :, 0, :]  # (7,N,3)
    nvar = len(p2s) * N * 9

    def idx(i, j, a, b):
        return ((i * N + j) * 3 + a) * 3 + b

    rows = []
    # Translational (acoustic) sum rule: sum_j Phi_ij^{ab} = 0, for each primitive atom i.
    # The rotational sum rules are only valid when this holds; include it so the
    # projection cannot trade the ASR for a rotational-rule improvement.
    for i in range(len(p2s)):
        for a in range(3):
            for b in range(3):
                rows.append([(idx(i, j, a, b), 1.0) for j in range(N)])
    # Born-Huang: per primitive atom i, sum_j [Phi_ij^{ab} R^g - Phi_ij^{ag} R^b] = 0
    # (R = position difference r_ij; equivalent to r_j under the translational sum rule)
    for i in range(len(p2s)):
        for a in range(3):
            for b in range(3):
                for c in range(3):
                    rows.append([(idx(i, j, a, b), Rij[i, j, c]) for j in range(N)] +
                                [(idx(i, j, a, c), -Rij[i, j, b]) for j in range(N)])
    # Huang invariance: DOUBLE sum over i (primitive atoms) and j (all images):
    #   sum_ij [Phi_ij^{ab} R^g R^d - Phi_ij^{gd} R^a R^b] = 0
    for a in range(3):
        for b in range(3):
            for c in range(3):
                for d in range(3):
                    terms = []
                    for i in range(len(p2s)):
                        for j in range(N):
                            terms.append((idx(i, j, a, b), Rij[i, j, c] * Rij[i, j, d]))
                            terms.append((idx(i, j, c, d), -Rij[i, j, a] * Rij[i, j, b]))
                    rows.append(terms)
    C = lil_matrix((len(rows), nvar))
    for r, terms in enumerate(rows):
        for col, val in terms:
            C[r, col] += val
    C = C.tocsr()
    # drop linearly dependent rows (some Huang components are redundant)
    CCt = (C @ C.T).toarray()
    return C, CCt, p2s


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default=DEFAULT_IN)
    ap.add_argument("--output", default=DEFAULT_OUT)
    ap.add_argument("--iters", type=int, default=20)
    ap.add_argument("--tol", type=float, default=1e-9)
    ap.add_argument("--json", default=None)
    ap.add_argument("--label", default="phonopy 4x4x2 FC2, rotational sum-rule projection")
    a = ap.parse_args()

    ph = Phonopy(read_vasp(POSCAR), supercell_matrix=[[4, 0, 0], [0, 4, 0], [0, 0, 2]],
                 primitive_matrix=np.eye(3), log_level=0)
    C, CCt, p2s = build_constraints(ph)
    print(f"constraints {C.shape}, nnz {C.nnz}, primitive atoms in supercell {p2s}")

    fc0 = load_fc2(a.input).copy()
    x = fc0.copy()
    c0 = np.linalg.norm(C @ x[p2s].reshape(-1))
    print(f"before: |C x| = {c0:.4e}")
    for it in range(a.iters):
        xsub = x[p2s].reshape(-1)
        y = C @ xsub
        corr = C.T @ np.linalg.lstsq(CCt, y, rcond=1e-10)[0]
        x[p2s] = (xsub - corr).reshape(len(p2s), -1, 3, 3)
        set_permutation_symmetry(x)
        set_tensor_symmetry_PJ(x, ph.supercell.cell.T, ph.supercell.scaled_positions, ph.symmetry)
        cn = np.linalg.norm(C @ x[p2s].reshape(-1))
        if it % 2 == 0 or it == a.iters - 1:
            print(f"  iter {it}: |C x| = {cn:.4e}")
        if cn < a.tol:
            break
    x = np.asarray(x)
    c44_old = c44_routes(fc0, "before")
    c44_new = c44_routes(x, "after")
    print(f"after:  |C x| = {np.linalg.norm(C @ x[p2s].reshape(-1)):.4e}")
    out = {"label": a.label, "input": a.input, "constraint_norm_before": float(c0),
           "constraint_norm_after": float(np.linalg.norm(C @ x[p2s].reshape(-1))),
           "iterations": it + 1,
           "c44_before": {"C44_qc_GPa": round(c44_old[0], 3), "C44_inplane_cpol_GPa": round(c44_old[1], 3), **c44_old[2]},
           "c44_after": {"C44_qc_GPa": round(c44_new[0], 3), "C44_inplane_cpol_GPa": round(c44_new[1], 3), **c44_new[2]}}
    print(f"C44 before: q||c {c44_old[0]:.3f}, in-plane c-pol {c44_old[1]:.3f} GPa")
    print(f"C44 after : q||c {c44_new[0]:.3f}, in-plane c-pol {c44_new[1]:.3f} GPa")
    save_fc2(a.output, x)
    print("wrote", os.path.abspath(a.output))
    if a.json:
        with open(a.json, "w") as f:
            json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
