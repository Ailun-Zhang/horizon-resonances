import sys
sys.dont_write_bytecode=True
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from general_n_core import *
from scipy.optimize._numdiff import approx_derivative

rng=np.random.default_rng(20261103);records=[]
for n in [2,3,4]:
    for i in range(10):
        e=active_example(n,u=np.sqrt(3),v=3/np.sqrt(2),spectator=-5/np.sqrt(2));d=e['d']
        z=np.r_[np.zeros(n),1.,np.zeros(n-1)]+rng.normal(scale=.015,size=2*n)
        ch=rng.normal(size=2*n+2)
        V,g,H,D,G=potential_derivatives(d,z,ch)
        gs,Hs=special_geometry_hessian(d,z,ch)
        gn=approx_derivative(lambda u:potential_derivatives(d,u,ch)[0],z,method='3-point').ravel()
        Hn=approx_derivative(lambda u:potential_derivatives(d,u,ch)[1],z,method='3-point')
        records.append(dict(n=n,test=i,gradient_special_error=np.max(abs(g-gs))/max(1,np.max(abs(g))),hessian_special_error=np.max(abs(H-Hs))/max(1,np.max(abs(H))),gradient_fd_error=np.max(abs(g-gn))/max(1,np.max(abs(g))),hessian_fd_error=np.max(abs(H-Hn))/max(1,np.max(abs(H)))))
dump('derivative_validation.json',records)
print({k:max(a[k] for a in records) for k in records[0] if k.endswith('error')})
