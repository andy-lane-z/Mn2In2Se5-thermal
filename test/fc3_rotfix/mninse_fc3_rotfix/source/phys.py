from gru import *; import scipy.sparse as sp
def physB(ph,C,B,cut):      # restrict the basis to FC3 that vanish on wrap-around triplets
    pr=ph.primitive; na=len(pr); N=len(ph.supercell); L=ph.supercell.cell; f=ph.supercell.scaled_positions; p3=pr.p2s_map
    D=f[None]-f[:,None]; D-=np.round(D); V=(D[:,:,None]+np.array([[a,b,c] for a in range(-2,3) for b in range(-2,3) for c in range(-1,2)]))@L; r=np.linalg.norm(V,axis=-1); k=r.argmin(-1); mv=np.take_along_axis(V,k[...,None,None],2)[:,:,0]
    bad=np.array([np.linalg.norm(mv[p3[n]][:,None]+mv-mv[p3[n]][None],axis=-1)>.1 for n in range(na)])
    Cs=sp.csr_matrix(C)[np.where(np.repeat(bad.ravel(),27))[0]]; K=B.T@((Cs.T@Cs)@B); w,v=np.linalg.eigh(K); G=np.trace(B.T@((sp.csr_matrix(C).T@sp.csr_matrix(C))@B))/B.shape[1]; nul=v[:,w<G*1e-9]; return B@nul,nul
