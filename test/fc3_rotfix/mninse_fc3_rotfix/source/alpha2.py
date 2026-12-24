import sys
from gru import *
from scipy.optimize import least_squares
def run(m,tag=None):
    if tag: MAT[m]=dict(MAT[m],fc2=R+f'dft/spin_disorder_fc2/results/fc2_{tag}.hdf5')
    ph2,ph3,at,S,ms=dphi(m,sys.argv[3] if len(sys.argv)>3 else None); L=ph2.primitive.cell; V=abs(np.linalg.det(L)); rho=ms.sum()*1.66053907e-27/(V*1e-30)
    rng=np.random.default_rng(1); D=rng.normal(size=(60,3)); D/=np.linalg.norm(D,axis=1)[:,None]; k=.004
    ph2.run_qpoints(k*D@L.T); w=np.array(ph2.qpoints.frequencies)[:,:3]; Y=rho*(w/k*100)**2*1e-9      # rho v^2 in GPa
    def C(p):
        c11,c12,c13,c14,c33,c44=p; c66=(c11-c12)/2; c=np.zeros((6,6)); c[:3,:3]=[[c11,c12,c13],[c12,c11,c13],[c13,c13,c33]]; c[3,3]=c[4,4]=c44; c[5,5]=c66
        c[0,3]=c[3,0]=c14; c[1,3]=c[3,1]=-c14; c[4,5]=c[5,4]=c14; return c
    vo=[[0,5,4],[5,1,3],[4,3,2]]
    def mod(p):
        c=C(p); T=np.array([[[[c[vo[i][j],vo[k][l]] for l in range(3)] for k in range(3)] for j in range(3)] for i in range(3)]); return np.linalg.eigvalsh(np.einsum('qj,ijkl,ql->qik',D,T,D))
    best=min((least_squares(lambda p:(mod(p)-Y).ravel(),x0) for x0 in ([80,30,15,s,60,15] for s in (-5,5))),key=lambda r:r.cost); c=C(best.x); Si=np.linalg.inv(c)
    n=10; q1=(np.arange(n)+.5)/n; q1-=np.round(q1); Q=np.array([[a,b,e] for a in q1 for b in q1 for e in q1]); Q=Q[Q[:,0]>0]; f,g,_=gamma(ph2,ph3,at,S,ms,Q)
    kB=1.380649e-23
    def al(T):
        x=6.62607015e-34*f*1e12/(kB*T); cv=kB*(x/2/np.sinh(x/2))**2; G=np.array([(g[...,i]*cv).sum()/len(Q) for i in range(3)])/(V*1e-30)
        return Si[:3,:3]@G*1e-9, cv.sum()/len(Q)
    a3,cv=al(300); Ts=np.linspace(298,1123,12); m_=np.mean([al(T)[0] for T in Ts],0); B=1/Si[:3,:3].sum()
    print(m,tag or 'prod','C11,C12,C13,C14,C33,C44 GPa',best.x.round(1),'fit rms %.2f'%np.sqrt(np.mean(best.fun**2)),'B %.1f'%B)
    print('   alpha 300K (1e-6/K): a %.1f c %.1f V %.1f | mean 298-1123K: a %.1f c %.1f V %.1f'%(a3[:2].mean()*1e6,a3[2]*1e6,a3.sum()*1e6,m_[:2].mean()*1e6,m_[2]*1e6,m_.sum()*1e6))
if len(sys.argv)>2: run(sys.argv[1],None if sys.argv[2]=='-' else sys.argv[2])
else: run(sys.argv[1])
