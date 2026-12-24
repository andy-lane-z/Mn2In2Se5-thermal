# mode Grueneisen tensors from FC3 (phono3py definition, internal relaxation included); FC2 and FC3 may live on different supercells
from lib import *; import sys,time
def dphi(m,fc3p=None,relax=True):
    d=MAT[m]; ph2=phon(d['pos'],d['s2'],rd(d['fc2'])); ph3=phon(d['pos'],d['s3']); pr=ph2.primitive; na=len(pr); ms=pr.masses
    F2=ph2.force_constants; p2=pr.p2s_map; f3=rd(fc3p or d['fc3']); pr3=ph3.primitive; p3=pr3.p2s_map; at=np.array([pr3.p2p_map[x] for x in pr3.s2p_map])
    f3=f3[p3] if f3.shape[0]!=na else f3
    X=np.zeros((na,3,3,3))
    if relax:
        ph2.run_qpoints([[0,0,0]],with_dynamical_matrices=True); D=np.array(ph2.qpoints.dynamical_matrices[0]).real; v,e=np.linalg.eigh(D)
        e=e.reshape(na,3,-1); G=np.einsum('pks,mis,s->pmki',e[:,:,3:],e[:,:,3:],1/v[3:])/np.sqrt(np.outer(ms,ms))[:,:,None,None]
        # G is in 1/(eV/A2) because D = Phi/sqrt(mm) in eV/A2/amu
        Lm=np.array([np.einsum('slj,sk->ljk',F2[p2[n]],R0(ph2,n)) for n in range(na)]); X=-np.einsum('mnil,nljk->mijk',G,Lm)
    S=np.zeros((na,len(at),3,3,3,3))
    for n in range(na):
        Y=np.einsum('im,sk->smik',np.eye(3),R0(ph3,n)).transpose(0,1,2,3)+X[at]    # Y[s,m,k,l]=delta_mk R_l + X[s,m,k,l]
        S[n]=np.einsum('psijm,smkl->pijkl',f3[n],Y,optimize=True)
    return ph2,ph3,at,S,ms
def gamma(ph2,ph3,at,S,ms,qs):
    pr=ph3.primitive; sv,mu=pr.get_smallest_vectors(); na=len(ms); ns=len(at)
    ph2.run_qpoints(qs,with_eigenvectors=True); f=np.array(ph2.qpoints.frequencies); e=np.array(ph2.qpoints.eigenvectors).reshape(len(qs),na,3,3*na)
    fac=phonopy.physical_units.get_physical_units().DefaultToTHz; w2=np.sign(f)*(f/fac)**2
    g=np.zeros((len(qs),3*na,3)); dd=S[...,[0,1,2],[0,1,2]]     # diagonal strain components
    for q0 in range(0,len(qs),64):
        Q=qs[q0:q0+64]; pw=np.exp(2j*np.pi*Q@sv.T)
        D=np.zeros((len(Q),na,na,3,3,3),complex)
        for n in range(na):
            for s in range(ns):
                a,b=mu[s,n][1],mu[s,n][0]; D[:,n,at[s]]+=np.einsum('q,ijc->qijc',pw[:,a:a+b].mean(1),dd[n,s])/np.sqrt(ms[n]*ms[at[s]])
        E=e[q0:q0+64]; g[q0:q0+64]=np.einsum('qnis,qnpijc,qpjs->qsc',E.conj(),D,E,optimize=True).real
    with np.errstate(all='ignore'): g/=-2*w2[...,None]
    return f,g,np.abs(e)**2
if __name__=='__main__':
    # check against phono3py's own class (Mn2In2Se5: same supercell for FC2 and FC3)
    from phono3py.phonon3.gruneisen import Gruneisen
    P=dphi('Mn2In2Se5'); Q=np.array([[.1,.2,.05],[0,0,.5],[.5,0,0]]); t=time.time(); f,g,_=gamma(*P,Q); print('mine',time.time()-t)
    G=Gruneisen(P[0].force_constants,rd(MAT['Mn2In2Se5']['fc3']),P[0].supercell,P[0].primitive); G.set_qpoints(Q); G.run(); r=G.get_gruneisen_parameters(); r=r[...,[0,1,2],[0,1,2]]
    print('max |diff| (sum over degenerate-safe trace of sorted):',abs(np.sort(g.sum(2),1)-np.sort(r.sum(2),1)).max(),'max |g|',abs(r).max())
