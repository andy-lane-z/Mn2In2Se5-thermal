#!/usr/bin/env python3
'''Minimum phonon frequency on a mesh for a fitted FC2 hdf5 (split_fc2 check).

Usage: python check_minfreq.py --poscar POSCAR --fc2 fc2.hdf5 [--supercell 4 4 1]
                               [--mesh 16 16 16]
Reads the unit cell, sets the 4x4x1 supercell force constants from the hdf5 file,
runs the mesh and prints the minimum frequency (THz), the number of imaginary
modes and the q-point of the minimum.  Exit code 0 if no imaginary mode
(min >= -0.001 THz), 1 otherwise.
'''
import argparse, sys
import numpy as np
import phonopy
from phonopy import Phonopy
from phonopy.file_IO import read_force_constants_hdf5
from phonopy.interface.vasp import read_vasp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--poscar", required=True)
    ap.add_argument("--fc2", required=True)
    ap.add_argument("--supercell", nargs=3, type=int, default=[4, 4, 1])
    ap.add_argument("--mesh", nargs=3, type=int, default=[16, 16, 16])
    a = ap.parse_args()
    cell = read_vasp(a.poscar)
    ph = Phonopy(cell, supercell_matrix=np.diag(a.supercell))
    fc = read_force_constants_hdf5(a.fc2)
    ph.force_constants = fc
    ph.run_mesh(a.mesh)
    d = ph.get_mesh_dict()
    f = d["frequencies"]
    q = d["qpoints"]
    imin = np.unravel_index(int(np.argmin(f)), f.shape)
    n_imag = int(np.sum(f < -0.001))
    print(f"fc2 {a.fc2}")
    print(f"  mesh {a.mesh}  nq={f.shape[0]}  nb={f.shape[1]}")
    print(f"  min frequency = {f[imin]:.4f} THz at q(frac) = {np.round(q[imin[0]], 4).tolist()}, band {imin[1]}")
    print(f"  modes below -0.001 THz: {n_imag}")
    ok = f[imin] >= -0.001
    print("  IMAGINARY MODE PRESENT -> STOP" if not ok else "  no imaginary mode (min >= -0.001 THz)")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
