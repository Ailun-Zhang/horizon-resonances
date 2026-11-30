# Part F: dyonic attractors -- projection of the radius-mode forcing on the top scalar mode, near c_top = 1.
import os,sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from stu import *
from d_dyonic_scan import attractor_charges
rng=np.random.default_rng(5); out=[]
for t in range(500):
    x=np.concatenate([rng.normal(size=3)*0.7, rng.normal(size=3)*0.5]); eps=10**rng.uniform(-1,1.5)
    sols,data=attractor_charges(x,eps,rng,tries=2)
    M0,dM,ddM,P0,dP,ddP=data
    for Q in sols:
        H=np.einsum('a,ijab,b->ij',Q,ddM,Q)+ddP
        e=np.diag(1/np.sqrt(np.diag(Gmetric(x)))); L2=1/(1-2*P0)
        lam,U=np.linalg.eigh(L2/2*e.T@H@e)
        mix=2*L2*(U.T@(e.T@dP))          # orthonormal components; (2-H) kappa = beta*mix
        pq=np.abs(Q[:4]@Q[4:])
        out.append((eps,lam[-1],lam[-2],mix[-1],np.linalg.norm(mix),np.linalg.norm(x[3:]),pq))
out=np.array(out); m=np.abs(out[:,1]-2)<0.15
print('samples:',len(out),' with |H_top-2|<0.15:',m.sum())
print(' eps      H_top    H_2nd    mix_top   |mix|    |chi*|')
for r in out[m][:25]: print(' %-8.3f %.4f  %.4f  % .4f  %.4f  %.3f'%tuple(r[:6]))
print('median |mix_top|/|mix| for those:',np.median(np.abs(out[m,3])/out[m,4]))
