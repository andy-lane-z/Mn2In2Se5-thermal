# bond k2,k3 and Grueneisen from FC2/FC3 along the bond; compare production and corrected FC3
from gru import *
for m,s in (('MnIn2Se4','124'),('Mn2In2Se5','215')):
    d=MAT[m]; ph=phon(d['pos'],d['s3']); ph2=phon(d['pos'],d['s2'],rd(d['fc2'])); p3=ph.primitive.p2s_map; P=rd(d['fc3'])[p3]; T=h5py.File(f'rk/{s}_P_1e-08.hdf5')['fc3'][()]; r=R0(ph,0); r2=R0(ph2,0); l=np.linalg.norm(r,axis=1); sy=ph.supercell.symbols
    F=ph2.force_constants[ph2.primitive.p2s_map[0]]
    for j in [q for q in np.argsort(l) if sy[q]=='Se' and 2<l[q]<3]:
        e=r[j]/l[j]; j2=np.linalg.norm(r2-r[j],axis=1).argmin(); k2=-e@F[j2]@e; k=[np.einsum('abc,a,b,c',X[0,j,j],e,e,e) for X in (P,T)]; print(m,'%.3f k2 %.3f |k3| prod %.3f new %.3f  gamma prod %.2f new %.2f'%(l[j],k2,*map(abs,k),*(abs(x)*l[j]/(6*k2) for x in k)))
