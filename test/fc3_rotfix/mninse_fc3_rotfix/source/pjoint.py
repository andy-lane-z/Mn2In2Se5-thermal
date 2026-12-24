# joint FC2(4x4x1)+FC3 least squares on the original frames, optional third-order rotational constraint, 5-fold CV, delete-1/4 jackknife
from gru import *; import scipy.sparse as sp,time
m=sys.argv[1]; s,nf,cut={'MnIn2Se4':('124',46,6.45),'Mn2In2Se5':('215',55,6.51)}[m]; t0=time.time(); d=MAT[m]
X2=np.load(f'X2_{m}.npy'); X3=np.load(f'X3_{m}.npy')@np.load(f'nul_{m}.npy'); F=np.load(f'dF_{m}.npy').ravel(); M2=np.load(f'M2_{m}.npy'); C=sp.load_npz(f'C_{m}.npz'); B=np.load(f'pB_{m}.npy'); na,N=M2.shape[:2]; n2,n3=X2.shape[1],X3.shape[1]
per=len(F)//nf; X=np.hstack([X2*1.0,X3*1.0]); G=np.array([X[i*per:(i+1)*per].T@F[i*per:(i+1)*per] for i in range(nf)]); P=n2+n3
folds=[list(range(k,nf,4)) for k in range(4)]; HH=[]
for f in folds: r=np.concatenate([np.arange(i*per,(i+1)*per) for i in f]); HH.append(X[r].T@X[r])
# constraint A3 x3 - A2 x2 = 0  (pairs inside the cutoff)
ph=phon(d['pos'],d['s3']); pr=ph.primitive; RR=np.array([R0(ph,n) for n in range(na)]); sv,mu=pr.get_smallest_vectors(); ds=np.array([[np.linalg.norm(sv[mu[q,n][1]]@pr.cell) for q in range(N)] for n in range(na)]); ok=ds<cut+.05
W=np.zeros((3,3,3)); W[0,1,2]=-1;W[0,2,1]=1; W[1,0,2]=1;W[1,2,0]=-1; W[2,0,1]=-1;W[2,1,0]=1
coo=C.tocoo(); i,j,k,a,bb,c=np.unravel_index(coo.row,(na,N,N,3,3,3)); A=0
for g in range(3): A=A+sp.csr_matrix((np.einsum('xd,xd->x',W[g][c],RR[i,k])*coo.data,(np.ravel_multi_index((np.full_like(i,g),i,j,a,bb),(3,na,N,3,3)),coo.col)),shape=(3*na*N*9,C.shape[1]))
A3=np.asarray(A@B); Mo=M2*ok[:,:,None,None,None]; A2=np.array([np.einsum('ac,ijcbp->ijabp',w,Mo)+np.einsum('ijacp,bc->ijabp',Mo,w) for w in W]).reshape(len(A3),-1)
# second-order rotational sum rule (Born-Huang): sum_j Phi_ij^ab r_j^c antisymmetric in b,c vanishes
Q=np.einsum('ijabp,ijc->iabcp',M2,RR); A20=(Q-Q.transpose(0,1,3,2,4)).reshape(-1,n2)
AA=np.zeros((P,P)); Z=np.hstack([-A2,A3]); AA=Z.T@Z; A0=np.zeros((P,P)); A0[:n2,:n2]=A20.T@A20
H=sum(HH); Xy=G.sum(0); yy=F@F; sc=np.trace(H)/P; mu=1e-3*sc/len(F)*len(F)
def solve(h,g,con): return np.linalg.solve(h+np.eye(P)*sc*1e-9+(con*mu*1.0)*(AA)+0*A0,g)
def cv(con):
    e=0
    for f,hh in zip(folds,HH):
        x=solve(H-hh,Xy-G[f].sum(0),con); r=np.concatenate([np.arange(q*per,(q+1)*per) for q in f]); e+=((F[r]-X[r]@x)**2).sum()
    return (e/len(F))**.5*1e3
x0=np.load(f'protfix_{m}.npz')['x0']; y=F-X3@x0; z2=np.linalg.lstsq(X2,y,rcond=None)[0]; xp=np.r_[z2,x0]
for nme,x,con in (('prod FC3 + best FC2',xp,None),('joint',solve(H,Xy,0),0),('joint+rot',solve(H,Xy,1),1)):
    print(m,nme,'train %.3f'%(((F-X@x)**2).mean()**.5*1e3),'CV %.3f meV/A'%(cv(con) if con is not None else np.nan),'rot res %.2f'%np.linalg.norm(Z@x),flush=True)
def wr(x,t):
    with h5py.File(f'rk/{s}_P{t}.hdf5','w') as h: h['fc3']=(C@(B@x[n2:])).reshape(na,N,N,3,3,3); None
wr(solve(H,Xy,0),'J'); wr(solve(H,Xy,1),'JR')
for q in range(4): wr(solve(H-HH[q],Xy-G[folds[q]].sum(0),1),f'JR{q}'); wr(solve(H-HH[q],Xy-G[folds[q]].sum(0),0),f'J{q}')
print('t',round(time.time()-t0))
