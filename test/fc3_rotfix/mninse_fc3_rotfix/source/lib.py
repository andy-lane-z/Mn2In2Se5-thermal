import numpy as np, h5py, phonopy
from phonopy.interface.vasp import read_vasp
R='<repo>/'
MAT={'MnIn2Se4':dict(pos=R+'test/MnIn2Se4/fit/POSCAR',fc2=R+'test/MnIn2Se4/fc2_442_phonon/fc2.hdf5',s2=[4,4,2],fc3=R+'test/MnIn2Se4/fit_cut3_6p45/fc3.hdf5',s3=[4,4,1]),
     'Mn2In2Se5':dict(pos=R+'Mn2In2Se5/POSCAR_relaxed',fc2=R+'Mn2In2Se5/fc/fc2.hdf5',s2=[4,4,1],fc3=R+'Mn2In2Se5/fc/fc3.hdf5',s3=[4,4,1])}
def rd(p):
    with h5py.File(p) as f:
        for k in ('force_constants','fc2','fc3'):
            if k in f: return f[k][()]
def phon(pos,s,fc=None):
    ph=phonopy.Phonopy(read_vasp(pos),np.diag(s),primitive_matrix='P',log_level=0)
    if fc is not None: ph.force_constants=np.array(fc,order='C')
    return ph
def R0(ph,nu):   # cartesian vectors from primitive atom nu to all supercell atoms (min image, averaged)
    sv,mu=ph.primitive.get_smallest_vectors(); L=ph.primitive.cell
    return np.array([sv[mu[k,nu][1]:mu[k,nu][1]+mu[k,nu][0]].mean(0)@L for k in range(len(ph.supercell))])
