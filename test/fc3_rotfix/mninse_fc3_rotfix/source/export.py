# write corrected FC3 in exactly the layout of the production files (full 3-index arrays), after checking the expansion on the production file itself
from gru import *; import hashlib,os
OUT='../package/mninse_fc3_rotfix/'; os.makedirs(OUT,exist_ok=True); T={}
for m,s in (('MnIn2Se4','124'),('Mn2In2Se5','215')):
    d=MAT[m]; ph=phon(d['pos'],d['s3']); pr=ph.primitive; sc=ph.supercell; N=len(sc); p3=pr.p2s_map; at=np.array([pr.p2p_map[q] for q in pr.s2p_map]); fr=sc.scaled_positions
    with h5py.File(d['fc3']) as h: keys={k:(h[k].shape,str(h[k].dtype),h[k].compression) for k in h}; P=h['fc3'][()]
    perm=[]
    for t in np.where(at==0)[0]:
        q=fr+(fr[t]-fr[p3[0]]); D=q[:,None]-fr[None]; D-=np.round(D); perm.append((np.linalg.norm(D@sc.cell,axis=-1)<1e-2).argmax(1))
    def full(c):
        o=np.zeros((N,N,N,3,3,3))
        for pm in perm:
            for n in range(len(p3)): o[np.ix_([pm[p3[n]]],pm,pm)]=c[n]
        return o
    comp=h5py.File(f'rk/{s}_P_1e-08.hdf5')['fc3'][()]; print(m,keys)
    if P.shape[0]==N:
        E=full(P[p3]); print('   expansion check on production: max diff %.1e (max |fc3| %.1f)'%(abs(E-P).max(),abs(P).max())); del E; X=full(comp)
    else: print('   production is compact',P.shape); X=comp
    print('   |new-prod|/|prod| %.4f'%(np.linalg.norm(X-P)/np.linalg.norm(P)),'perm sym %.1e'%abs(X-X.transpose(0,2,1,3,5,4)).max(),'ASR %.1e'%abs(X.sum(2)).max())
    f=OUT+f'fc3_{m}_rotfix.hdf5'
    with h5py.File(f,'w') as h:
        h.create_dataset('fc3',data=X,compression='gzip',compression_opts=4,shuffle=True)
        for k in keys:
            if k!='fc3': h[k]=h5py.File(d['fc3'])[k][()]
    print('   ',f,os.path.getsize(f)//2**20,'MB md5',hashlib.md5(open(f,'rb').read()).hexdigest()); del X,P
