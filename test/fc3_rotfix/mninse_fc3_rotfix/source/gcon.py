from gru import *
m,p,tag=sys.argv[1:4]; n=10; ph2,ph3,at,S,ms=dphi(m,None if p=='prod' else p)
q1=(np.arange(n)+.5)/n; q1-=np.round(q1); Q=np.array([[a,b,c] for a in q1 for b in q1 for c in q1]); Q=Q[Q[:,0]>0]
f,g,_=gamma(ph2,ph3,at,S,ms,Q); gt=g.mean(-1); x=6.62607015e-34*f*1e12/(1.380649e-23*300); c=(x/2/np.sinh(x/2))**2; rms=lambda y,s:((y[s]**2*c[s]).sum()/c[s].sum())**.5; al=f>0
A=np.zeros_like(S)
for d,(k,l) in enumerate(((0,2),(1,2),(0,1))): A[...,d,d]=(S[...,k,l]-S[...,l,k])/2
_,r,_=gamma(ph2,ph3,at,A,ms,Q); print(m,tag,'mean %.2f rms %.2f'%((gt*c).sum()/c.sum(),rms(gt,al)),' '.join('%g-%g: %.2f(err %.2f)'%(a,b,rms(gt,(f>=a)&(f<b)),((rms(r[...,0],(f>=a)&(f<b))**2+rms(r[...,1],(f>=a)&(f<b))**2)/2)**.5) for a,b in ((0,1),(1,2),(2,3),(3,8))),flush=True)
