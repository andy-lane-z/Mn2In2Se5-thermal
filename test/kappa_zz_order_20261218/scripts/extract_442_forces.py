#!/usr/bin/env python3
"""Extract the 7 symmetry-reduced 4x4x2 displacement frames (MnIn2Se4 FC2 dataset)
from the DFT OUTCARs into small .npy files.

The frames are the ones committed under test/MnIn2Se4/fc2_442_phonon/frames/disp-*;
only OUTCAR is needed (the raw OUTCARs are not committed). This script reads the
last TOTAL-FORCE block of each OUTCAR, checks it against the displaced POSCAR and
the reference supercell in phonopy_disp.yaml, and writes

    dataset_disps.npy  (7, 224, 3)  displacements in Angstrom (frame, atom, xyz)
    dataset_forces.npy (7, 224, 3)  forces in eV/Angstrom (frame, atom, xyz)

The frame -> displaced-atom map is the one in phonopy_disp.yaml:
  frame 1: atom 0 (Mn)  +0.02 A
  frame 2/3: atom 32 (In) +-0.02 A
  frame 4/5: atom 96 (Se1) +-0.02 A
  frame 6/7: atom 160 (Se2) +-0.02 A
(1-based atom indices in phonopy_disp.yaml = 0-based here + 1.)
"""
import argparse
import os

import numpy as np
import yaml
from phonopy.interface.vasp import read_vasp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
FC2DIR = os.path.join(ROOT, "test", "MnIn2Se4", "fc2_442_phonon")


def read_outcar_forces(path, n_atoms):
    txt = open(path, encoding="utf-8", errors="replace").read().splitlines()
    idx = [i for i, l in enumerate(txt) if "TOTAL-FORCE (eV/Angst)" in l]
    if not idx:
        raise RuntimeError(f"{path}: no TOTAL-FORCE block")
    i = idx[-1] + 2
    pos, frc = [], []
    for l in txt[i:i + n_atoms]:
        v = l.split()
        pos.append([float(x) for x in v[0:3]])
        frc.append([float(x) for x in v[3:6]])
    return np.array(pos), np.array(frc)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outcar-dir", default="/tmp/mn442_outcars",
                    help="directory holding OUTCAR-00001 .. OUTCAR-00007")
    ap.add_argument("--out", default=os.path.join(HERE, "..", "fc2_refit"))
    a = ap.parse_args()

    d = yaml.safe_load(open(os.path.join(FC2DIR, "phonopy_disp.yaml")))
    sc = d["supercell"]
    lat = np.array(sc["lattice"])
    sc_red = np.array([p["coordinates"] for p in sc["points"]])
    ref = sc_red @ lat
    n = len(ref)
    print("reference supercell:", n, "atoms")

    disps, forces = [], []
    for i in range(1, 8):
        tag = f"{i:05d}"
        pos_p = read_vasp(os.path.join(FC2DIR, "frames", f"disp-{tag}", "POSCAR"))
        pos_d = np.array(pos_p.positions)
        # minimum-image displacement with respect to the reference supercell
        diff = pos_d - ref
        inv = np.linalg.inv(lat)
        dcart = diff - np.round(diff @ inv) @ lat
        # displaced atoms
        nz = np.linalg.norm(dcart, axis=1)
        moved = np.where(nz > 1e-4)[0]
        # OUTCAR: positions+forces
        opos, ofrc = read_outcar_forces(os.path.join(a.outcar_dir, f"OUTCAR-{tag}"), n)
        # OUTCAR positions need same min-image comparison (they are unwrapped occasionally)
        odiff = opos - ref
        od = odiff - np.round(odiff @ inv) @ lat
        if not np.allclose(od, dcart, atol=2e-3):
            print(f"frame {i}: WARNING OUTCAR positions deviate from POSCAR "
                  f"(max {np.abs(od - dcart).max():.2e} A)")
        disps.append(dcart)
        forces.append(ofrc)
        print(f"frame {i}: moved atoms {moved.tolist()} "
              f"disp={dcart[moved].round(4).tolist()} "
              f"|F|max={np.linalg.norm(ofrc, axis=1).max():.4f} eV/A "
              f"F_on_moved={ofrc[moved[0]].round(4).tolist()} "
              f"|sum F|={np.linalg.norm(ofrc.sum(axis=0)):.3e}")

    disps = np.array(disps)
    forces = np.array(forces)
    # verify against phonopy_disp.yaml displacements
    w = d["displacements"]
    for k, x in enumerate(w):
        atom = x["atom"] - 1  # phonopy_disp.yaml is 1-based
        dv = np.array(x["displacement"], float)
        if not np.allclose(disps[k, atom], dv, atol=5e-4):
            print(f"WARNING frame {k+1}: yaml disp {dv} vs POSCAR {disps[k, atom]}")
    out = os.path.abspath(a.out)
    os.makedirs(out, exist_ok=True)
    np.save(os.path.join(out, "dataset_disps.npy"), disps)
    np.save(os.path.join(out, "dataset_forces.npy"), forces)
    print("wrote", os.path.join(out, "dataset_disps.npy"), disps.shape)
    print("wrote", os.path.join(out, "dataset_forces.npy"), forces.shape)


if __name__ == "__main__":
    main()
