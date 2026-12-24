import sys,os,time; os.environ['OMP_NUM_THREADS']=sys.argv[4]
from lib import *; import phono3py
s,tag,mesh=sys.argv[1],sys.argv[2],[int(x) for x in sys.argv[3].split('x')]; m={'124':'MnIn2Se4','215':'Mn2In2Se5'}[s]; d=MAT[m]; t=time.time()
p=phono3py.Phono3py(read_vasp(d['pos']),supercell_matrix=np.diag(d['s3']),phonon_supercell_matrix=np.diag(d['s2']),primitive_matrix='P',log_level=0)
p.fc2=np.array(rd(d['fc2']),order='C'); f3=h5py.File(d['fc3'] if tag=='prod' else (tag if '/' in tag else f'rk/{s}_{tag}.hdf5'))['fc3'][()]; assert f3.ndim==6; p.fc3=np.array(f3,order='C')
p.mesh_numbers=mesh; p.init_phph_interaction(); T=[100.,300.,600.]; p.run_thermal_conductivity(temperatures=T,is_isotope=True,write_kappa=False)
k=p.thermal_conductivity; K=np.array(k.kappa).reshape(3,-1); f=np.array(k.frequencies); mk=np.array(k.mode_kappa).reshape(3,*f.shape,-1); g=np.array(k.gamma).reshape(3,*f.shape); w=np.array(k.grid_weights)
np.savez(f'rk/k_{s}_{os.path.basename(tag)}_{sys.argv[3]}.npz',K=K,f=f,mk=mk,g=g,w=w,q=np.array(k.qpoints))
q=(f>=1)&(f<=2); W=np.repeat(w[:,None],f.shape[1],1)
print(s,tag,mesh,'kxx300 %.4f kzz300 %.4f'%(K[1,0],K[1,2]),'g(1-2THz) mean %.5f'%((g[1]*W)[q].sum()/W[q].sum()),'t %.0f'%(time.time()-t),flush=True)
