#!/usr/bin/env python3
"""Check that the direct rotational-sum-rule constraint matrix C (project_sr.py,
operating on the full 224-atom FC2) reproduces hiPhive's own constraint matrix
for a 2-body cluster space: fit r2=7.5, enforce BHH via hiPhive, then compare
|C x| for phonopy vs hiPhive-BHH FC2."""
import os, sys
import numpy as np, yaml
from ase import Atoms
from phonopy import Phonopy
from phonopy.interface.vasp import read_vasp
from hiphive import ClusterSpace, StructureContainer, ForceConstantPotential, enforce_rotational_sum_rules
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fc2_common import ROOT, POSCAR, load_fc2
from project_sr import build_constraints

FC2DIR = os.path.join(ROOT, "test/MnIn2Se4/fc2_442_phonon")
SH = np.array([0.01, 0.02, 0.03])
ph = Phonopy(read_vasp(POSCAR), supercell_matrix=[[4,0,0],[0,4,0],[0,0,2]], primitive_matrix=np.eye(3), log_level=0)
C, CCt, p2s = build_constraints(ph)
print("C", C.shape, "rank", np.linalg.matrix_rank(CCt))

d = yaml.safe_load(open(os.path.join(FC2DIR, "phonopy_disp.yaml")))
sc = d["supercell"]; lat = np.array(sc["lattice"]); red = np.array([q["coordinates"] for q in sc["points"]])
syms = [q["symbol"] for q in sc["points"]]
disps = np.load(os.path.join(HERE, "..", "fc2_refit", "dataset_disps.npy"))
forces = np.load(os.path.join(HERE, "..", "fc2_refit", "dataset_forces.npy"))
p = read_vasp(POSCAR); cell = np.array(p.cell); sp = np.array(p.scaled_positions) % 1.0
proto = Atoms(symbols=p.symbols, cell=cell, scaled_positions=(sp + SH) % 1.0, pbc=True)
pos_sup = ((red + SH) % 1.0) @ lat
sup_shift = Atoms(symbols=syms, positions=pos_sup, cell=lat, pbc=True)
structs = []
for k in range(len(disps)):
    at = Atoms(symbols=syms, positions=pos_sup.copy(), cell=lat, pbc=True)
    at.new_array("displacements", disps[k].copy()); at.new_array("forces", forces[k].copy())
    structs.append(at)

def cnorm(arr):
    x = np.asarray(arr)[p2s].reshape(-1)
    return float(np.linalg.norm(C @ x))

fc_ph = load_fc2(os.path.join(FC2DIR, "fc2.hdf5"))
print("phonopy: |C x| =", cnorm(fc_ph))
for r2 in [6.5, 7.0, 7.5]:
    cs = ClusterSpace(proto, [r2]); scn = StructureContainer(cs)
    for at in structs: scn.add_structure(at)
    M, f = scn.get_fit_data(); params = np.linalg.lstsq(M, f, rcond=None)[0]
    for tag, rules in [("none", []), ("BHH", ["Huang", "Born-Huang"])]:
        pp = params if not rules else enforce_rotational_sum_rules(cs, params, sum_rules=rules)
        arr = ForceConstantPotential(cs, pp).get_force_constants(sup_shift).get_fc_array(order=2)
        print(f"hiPhive r2={r2} {tag}: |C x| = {cnorm(arr):.4e}   |x|={np.linalg.norm(arr):.2f}")
