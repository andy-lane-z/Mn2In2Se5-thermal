from lib import *; import glob
print(open('k5.txt').read()[-130:])
for m,s,ms,tags in (('MnIn2Se4','124','9x9x9',('prod','124_P_1e-08.hdf5')),('Mn2In2Se5','215','12x12x3',('prod','215_P_1e-08.hdf5'))):
    cell=phon(MAT[m]['pos'],MAT[m]['s3']).primitive.cell; rec=np.linalg.inv(cell).T; nz=np.cross(cell[0],cell[1]); nz/=np.linalg.norm(nz)
    for t in tags:
        z=np.load(f'rk/k_{s}_{t}_{ms}.npz'); q=z['q']; mk=z['mk'][1]; Nq=z['w'].sum(); K=z['K'][1]; G=np.array([[a,b,c] for a in(-1,0,1) for b in(-1,0,1) for c in(-1,0,1)])
        qc=(q[:,None]+G[None])@rec; i=np.linalg.norm(qc,axis=-1).argmin(1); qc=qc[np.arange(len(q)),i]; pz=qc@nz; ip=np.linalg.norm(qc-pz[:,None]*nz,axis=1); L=(ip<1e-6)&(abs(pz)>1e-6); f=np.where(L)[0]; f0=f[abs(pz[f]).argmin()] if len(f) else None
        tot=mk.sum((0,1))/Nq; sc=K[:3]/tot[:3]; first=mk[f0].sum(0)[2]/Nq*sc[2] if f0 is not None else 0
        print(s,t,ms,'kxx %.3f kzz %.3f'%(K[0],K[2]),'scale check',sc.round(3),'| first G-Z point %.3f'%first,'rest %.3f'%(K[2]-first))
