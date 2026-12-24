# synthetic test: truth = production FC3 + rotational fix; add Gaussian noise of the observed size; refit exactly like "JR" and "J"
import re; src=open('pjoint.py').read(); a=src.index("per=len(F)//nf"); pre=src[:a]; mid=src[a:src.index("x0=np.load(f'protfix_{m}.npz')['x0']")]
exec(pre); xt3=np.load(f'protfix_{m}.npz')['1e-08']; y=F-X3@xt3; z2=np.linalg.lstsq(X2,y,rcond=None)[0]; sig=((y-X2@z2)**2).mean()**.5; Ftrue=X2@z2+X3@xt3
nd=len(F)//nf; reps=16   # every force component appears once: rows are distinct (frame, transl, atom, comp)
rng=np.random.default_rng(int(sys.argv[2])); F=Ftrue+rng.normal(0,sig,len(F)); exec(mid)
def wr(x,t):
    with h5py.File(f'rk/{s}_P{t}.hdf5','w') as h: h['fc3']=(C@(B@x[n2:])).reshape(na,N,N,3,3,3)
xj,xr=solve(H,Xy,0),solve(H,Xy,1); print(m,'sigma %.3f meV/A'%(sig*1e3),'CV J %.3f JR %.3f'%(cv(0),cv(1)),'| FC3 error rel: J %.3f JR %.3f'%tuple(np.linalg.norm(C@(B@(q[n2:]-xt3)))/np.linalg.norm(C@(B@xt3)) for q in (xj,xr)),flush=True)
wr(xj,f'synJ{sys.argv[2]}'); wr(xr,f'synJR{sys.argv[2]}')
