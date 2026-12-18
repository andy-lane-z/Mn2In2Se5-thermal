import os, sys
import numpy as np
from ase import Atoms
from phonopy.interface.vasp import read_vasp
from hiphive.utilities import get_neighbor_shells
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fc2_common import ROOT, POSCAR
p = read_vasp(POSCAR)
a = Atoms(symbols=p.symbols, cell=np.array(p.cell), scaled_positions=np.array(p.scaled_positions)%1.0, pbc=True)
shells = get_neighbor_shells(a, 9.0)
for s in shells:
    print(f"{s.distance:7.4f} A  {s.types}  count {s.count}")
