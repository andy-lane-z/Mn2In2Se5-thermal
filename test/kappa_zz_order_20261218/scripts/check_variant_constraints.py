#!/usr/bin/env python3
"""Residual of the ASR / Born-Huang / Huang sum rules (direct constraint matrix
of project_sr.py) for several MnIn2Se4 FC2 files."""
import os, sys
import numpy as np
from phonopy import Phonopy
from phonopy.interface.vasp import read_vasp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fc2_common import ROOT, POSCAR, load_fc2
from project_sr import build_constraints
ph = Phonopy(read_vasp(POSCAR), supercell_matrix=[[4,0,0],[0,4,0],[0,0,2]], primitive_matrix=np.eye(3), log_level=0)
C, CCt, p2s = build_constraints(ph)
nASR = 7*9; nBH = 7*27
def parts(fc):
    x = fc[p2s].reshape(-1)
    v = C @ x
    return (np.linalg.norm(v[:nASR]), np.linalg.norm(v[nASR:nASR+nBH]), np.linalg.norm(v[nASR+nBH:]),
            np.linalg.norm(v))
files = sys.argv[1:]
print(f"{'file':46s} {'ASR':>10s} {'BH':>10s} {'Huang':>10s} {'all':>10s}")
for f in files:
    a = parts(load_fc2(f))
    print(f"{os.path.basename(f):46s} {a[0]:10.3e} {a[1]:10.3e} {a[2]:10.3e} {a[3]:10.3e}")
