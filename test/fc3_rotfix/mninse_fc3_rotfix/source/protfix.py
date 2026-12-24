# nearest FC3 (in the symmetry/permutation/ASR basis) that satisfies the third-order rotational sum rule; metric = predicted forces
import sys,time,scipy.sparse as sp
from gru import *; from phys import physB
from symfc import Symfc
from symfc.utils.utils import SymfcAtoms
m=sys.argv[1]; t0=time.time(); cut={'MnIn2Se4':6.45,'Mn2In2Se5':6.51}[m]; d=dict(MAT[m]); tg=''
if len(sys.argv)>2: cut=float(sys.argv[2]); tg='c'+sys.argv[3]; d['fc3']=R+'test/MnIn2Se4/fc3_cutoff_variants/fc3_cut%s.hdf5'%sys.argv[3]
ph2=phon(d['pos'],d['s2'],rd(d['fc2'])); ph=phon(d['pos'],d['s3']); sc=ph.supercell; pr=ph.primitive; na=len(pr); N=len(sc); p3=pr.p2s_map
s=Symfc(SymfcAtoms(cell=sc.cell,scaled_positions=sc.scaled_positions,numbers=sc.numbers),cutoff={3:cut},use_mkl=False,log_level=0); s.compute_basis_set(3); b=s.basis_set[3]
C=sp.csr_matrix(b.compact_compression_matrix); B=np.asarray(b.basis_set.todense() if sp.issparse(b.basis_set) else b.basis_set); n00=B.shape[1]; B,nul=physB(ph,C,B,cut); npar=B.shape[1]; print('basis',n00,'-> physical',npar)
f3=rd(d['fc3']); f3=f3[p3] if f3.shape[0]!=na else f3; assert list(s._supercell.numbers)==list(sc.numbers) if hasattr(s,'_supercell') else True
# order of atoms i in the compact array: symfc uses its own primitive list -> check
idx=getattr(s,'p2s_map',None); print('symfc p2s',idx,'phonopy',p3)
G=C.T@C; Bn=B.T@(G@B); x0=np.linalg.solve(Bn,B.T@(C.T@f3.ravel())); res=f3.ravel()-C@(B@x0); print('npar',npar,'FC3 outside basis: rel %.2e'%(np.linalg.norm(res)/np.linalg.norm(f3)),'t',round(time.time()-t0),flush=True)
# rotational residual: sum_k Phi_ijk^abc W_cd r_kd - (W Phi + Phi W^T)
RR=np.array([R0(ph,n) for n in range(na)]); R2=np.array([R0(ph2,n) for n in range(na)]); F2=ph2.force_constants; p2=ph2.primitive.p2s_map
P2=np.zeros((na,N,3,3))
for n in range(na):
    D=np.linalg.norm(RR[n][:,None]-R2[n][None],axis=-1); sv,mu=pr.get_smallest_vectors(); ds=np.array([np.linalg.norm(sv[mu[q,n][1]]@pr.cell) for q in range(N)]); sv2,mu2=ph2.primitive.get_smallest_vectors(); one=np.array([mu2[q,n][0]==1 for q in range(len(ph2.supercell))]); D[:,~one]=9e9; j=D.argmin(1); ok=(D.min(1)<1e-3)&(ds<cut+.05); assert one[j[ok]].all() and all(mu[q,n][0]==1 for q in np.where(ok)[0]) and abs(ds[ok]-np.linalg.norm(RR[n][ok],axis=1)).max()<1e-6; print('pairs',ok.sum(),end=' '); P2[n][ok]=F2[p2[n]][j[ok]]; P2ok=ok if n==0 else np.vstack([P2ok,ok])
W=np.zeros((3,3,3)); W[0,1,2]=-1;W[0,2,1]=1; W[1,0,2]=1;W[1,2,0]=-1; W[2,0,1]=-1;W[2,1,0]=1
coo=C.tocoo(); i,j,k,a,bb,c=np.unravel_index(coo.row,(na,N,N,3,3,3)); A=0
for g in range(3):
    v=np.einsum('xd,xd->x',W[g][c],RR[i,k])*coo.data
    A=A+sp.csr_matrix((v,(np.ravel_multi_index((np.full_like(i,g),i,j,a,bb),(3,na,N,3,3)),coo.col)),shape=(3*na*N*9,C.shape[1]))
rhs=np.array([np.einsum('ac,ijcb->ijab',w,P2)+np.einsum('ijac,bc->ijab',P2,w) for w in W]).ravel()
AB=np.asarray(A@B); r0=AB@x0-rhs; print('rot residual norm %.4f vs rhs %.4f'%(np.linalg.norm(r0),np.linalg.norm(rhs)),flush=True)
# force design normal matrix from the original DFT frames
u=np.load(R+f'test/{m}/fit/dataset_disps.npy'); F=np.load(R+f'test/{m}/fit/dataset_forces.npy'); fr=sc.scaled_positions; inv=np.linalg.inv
at=np.array([pr.p2p_map[q] for q in pr.s2p_map]); tr=[t for t in range(N) if at[t]==0]; perm=[]
for t in tr:
    q=fr+(fr[t]-fr[p3[0]]); D=q[:,None]-fr[None]; D-=np.round(D); perm.append((np.linalg.norm(D@sc.cell,axis=-1)<1e-2).argmax(1))
perm=np.array(perm); U=u[:,perm].reshape(-1,3*N); Fo=F[:,perm][:,:,p3].reshape(-1,na*3)
F2f=np.zeros((na,N,3,3)); S2=ph2.supercell; q2=S2.scaled_positions@S2.cell@inv(sc.cell)
for n in range(na):
    o=q2-q2[p2[n]]+fr[p3[n]]; D=o[:,None]-fr[None]; D-=np.round(D); w=(np.linalg.norm(D@sc.cell,axis=-1)<2e-2).argmax(1); np.add.at(F2f[n],w,F2[p2[n]])
Fh=-np.einsum('ijab,sjb->sia',F2f,U.reshape(-1,N,3)).reshape(-1,na*3)
nb=N*N*9; col=np.ravel_multi_index((j,bb,k,c),(N,3,N,3)); XX=np.zeros((npar,npar)); Xy=np.zeros(npar); yy=0; ns=len(U); Xs=[]
for n in range(na):
    for aa in range(3):
        q=(i==n)&(a==aa); uq,iv=np.unique(col[q],return_inverse=True); M=sp.csr_matrix((coo.data[q],(iv,coo.col[q])),shape=(len(uq),C.shape[1])); uu=U[:,uq//(3*N)]*U[:,uq%(3*N)]
        X=-.5*np.asarray(M.T@uu.T).T@B; y=Fo[:,n*3+aa]-Fh[:,n*3+aa]; XX+=X.T@X; Xy+=X.T@y; yy+=y@y
nd=ns*na*3; rm=lambda x:((yy-2*x@Xy+x@XX@x)/nd)**.5
print('force rmse (eV/A): total %.5f  FC2 only %.5f  +FC3 production %.5f'%((Fo**2).mean()**.5,rm(0*x0),rm(x0)),'t',round(time.time()-t0),flush=True)
H=XX/nd; H+=np.eye(npar)*np.trace(H)/npar*1e-3; AA=AB.T@AB; out={}
for mu in (1e-12,1e-11,1e-10,1e-9,1e-8,1e-7,1e-6):
    dx=-np.linalg.solve(H+mu*AA,mu*AB.T@r0); x=x0+dx; print('mu %.0e rot %.4f rmse %.5f  |dFC3|/|FC3| %.3f'%(mu,np.linalg.norm(AB@x-rhs),rm(x),np.linalg.norm(C@(B@dx))/np.linalg.norm(f3)),flush=True); out[f'{mu:.0e}']=x
sid={'MnIn2Se4':'124','Mn2In2Se5':'215'}[m]
for t,x in out.items():
    if t in('1e-10','1e-08'):
        with h5py.File(f'rk/{sid}_P{tg}_{t}.hdf5','w') as h: h['fc3']=(C@(B@x)).reshape(na,N,N,3,3,3)
if not tg: np.savez(f'protfix_{m}.npz',x0=x0,**out); np.save(f'pB_{m}.npy',B); np.save(f'nul_{m}.npy',nul)
print('t',round(time.time()-t0))
