#!/usr/bin/env python3
"""One-shot least-squares projection of a 224-atom supercell FC2 onto the
rotational sum-rule subspace (Huang + Born-Huang), plus symmetry diagnostics.
The full 756-row constraint matrix is used; compare with the iterative
project_sr.py.  For the phonopy 4x4x2 FC2 this answers: what is the smallest
change that makes C44(q||c) = C44(in-plane c-pol)?
"""
import os, sys, json, argparse
import numpy as np
from phonopy import Phonopy
from phonopy.interface.vasp import read_vasp
from phonopy.harmonic.force_constants import set_permutation_symmetry, set_tensor_symmetry_PJ
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fc2_common import ROOT, POSCAR, load_fc2, save_fc2, c44_routes
from project_sr import build_constraints

def sym_violation(x):
    return float(np.linalg.norm(x - x.transpose(1, 0, 3, 2)) / np.linalg.norm(x))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default=os.path.join(ROOT, "test/MnIn2Se4/fc2_442_phonon/fc2.hdf5"))
    ap.add_argument("--output", default=None)
    ap.add_argument("--json", default=None)
    a = ap.parse_args()
    ph = Phonopy(read_vasp(POSCAR), supercell_matrix=[[4,0,0],[0,4,0],[0,0,2]],
                 primitive_matrix=np.eye(3), log_level=0)
    C, CCt, p2s = build_constraints(ph)
    fc0 = load_fc2(a.input).copy()
    # scale rows of C to unit norm, drop redundant rows via eigendecomposition
    row = np.sqrt(np.asarray(C.multiply(C).sum(axis=1)).ravel())
    keep_row = row > 1e-12 * row.max()
    Cs = C[keep_row] / row[keep_row, None]
    CsCt = (Cs @ Cs.T).toarray()
    w, U = np.linalg.eigh(CsCt)
    keep = w > 1e-9 * w.max()
    print(f"constraints {C.shape}: kept {int(keep_row.sum())} rows, rank {int(keep.sum())} / {len(w)} "
          f"(eig range {w[keep].min():.2e}..{w.max():.2e})")
    Cr = (U[:, keep].T @ Cs) / np.sqrt(w[keep])[:, None]   # orthonormal rows
    x0 = fc0[p2s].reshape(-1)
    corr = Cr.T @ (Cr @ x0)
    x = fc0.copy(); x[p2s] = (x0 - corr).reshape(len(p2s), -1, 3, 3)
    print("one-shot: |C x| =", np.linalg.norm(C @ x[p2s].reshape(-1)),
          " scaled |Cs x| =", np.linalg.norm(Cs @ x[p2s].reshape(-1)),
          " sym-violation =", sym_violation(x))
    c44s = c44_routes(x, "one-shot")
    print(f"one-shot C44: q||c {c44s[0]:.3f}, in-plane c-pol {c44s[1]:.3f} GPa")
    # now enforce symmetry once, then report
    y = x.copy()
    set_permutation_symmetry(y)
    set_tensor_symmetry_PJ(y, ph.supercell.cell.T, ph.supercell.scaled_positions, ph.symmetry)
    print("after symmetry: |C y| =", np.linalg.norm(C @ y[p2s].reshape(-1)),
          " sym-violation =", sym_violation(y))
    c44y = c44_routes(y, "one-shot+sym")
    print(f"one-shot+sym C44: q||c {c44y[0]:.3f}, in-plane c-pol {c44y[1]:.3f} GPa")
    print("|dx|/|x| =", np.linalg.norm(x - fc0) / np.linalg.norm(fc0))
    out = {"constraints": int(C.shape[0]), "rows_kept": int(keep_row.sum()), "rank": int(keep.sum()),
           "one_shot": {"C_norm": float(np.linalg.norm(C @ x[p2s].reshape(-1))),
                        "sym_violation": sym_violation(x),
                        "C44_qc": round(c44s[0], 3), "C44_ip": round(c44s[1], 3)},
           "one_shot_sym": {"C_norm": float(np.linalg.norm(C @ y[p2s].reshape(-1))),
                            "sym_violation": sym_violation(y),
                            "C44_qc": round(c44y[0], 3), "C44_ip": round(c44y[1], 3)},
           "rel_change": float(np.linalg.norm(x - fc0) / np.linalg.norm(fc0))}
    if a.output:
        save_fc2(a.output, x)
        print("wrote", a.output)
    if a.json:
        json.dump(out, open(a.json, "w"), indent=1)
    print(json.dumps(out, indent=1))

if __name__ == "__main__":
    main()
