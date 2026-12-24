from gru import *; import scipy.sparse as sp
for m,s,cut in (('MnIn2Se4','124',6.45),('Mn2In2Se5','215',6.51)):
    d=MAT[m]; ph=phon(d['pos'],d['s3']); pr=ph.primitive; na=len(pr); N=len(ph.supercell); sc=ph.supercell; L=sc.cell; X=sc.positions; p3=pr.p2s_map
    g=np.array([[a,b,c] for a in(-1,0,1) for b in(-1,0,1) for c in(-1,0,1)]); 
    f=sc.scaled_positions; D=f[None]-f[:,None]; D-=np.round(D); V=(D[:,:,None]+np.array([[a,b,c] for a in range(-2,3) for b in range(-2,3) for c in range(-1,2)]))@L; r=np.linalg.norm(V,axis=-1); k=r.argmin(-1); dm=r.min(-1); mv=np.take_along_axis(V,k[...,None,None],2)[:,:,0]
    P=rd(d['fc3']); P=P[p3] if P.shape[0]!=na else P; J=h5py.File(f'rk/{s}_JR.hdf5')['fc3'][()]; T=h5py.File(f'rk/{s}_1e-08.hdf5')['fc3'][()]; tot=wr_=0; nP=nJ=nT=0
    for n in range(na):
        i=p3[n]; near=dm[i]<cut+.02; ok=near[:,None]&near[None]&(dm<cut+.02); cl=np.linalg.norm(mv[i][:,None]+mv-mv[i][None],axis=-1)>.1   # r_ij + r_jk - r_ik
        q=ok&cl; tot+=ok.sum(); wr_+=q.sum(); nP+=(P[n][q]**2).sum(); nJ+=(J[n][q]**2).sum(); nT+=(T[n][q]**2).sum()
    print(m,'triplets inside cutoff',tot,'wrap-around',wr_,'| FC3 norm on wrap-around triplets: production %.2e  prod+rot %.3f  dense joint %.3f'%(nP**.5,nT**.5,nJ**.5),'| shortest supercell vector %.2f'%np.sort(np.linalg.norm(np.array([[a,b,c] for a in range(-3,4) for b in range(-3,4) for c in range(-1,2)])@L,axis=1))[1])
    A=J if 1 else 0; print('   ASR: sum over k %.1e, sum over j %.1e'%(abs(J.sum(2)).max(),abs(J.sum(1)).max()))
