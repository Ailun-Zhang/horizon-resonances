import os,sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from stu import *
from b_spectrum import electric_charges, derivs, Phi
aI=np.array([(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)])
np.set_printoptions(precision=6,suppress=True,linewidth=160)
phi=np.array([0.4,-0.3,0.7]); eps=0.5
for signs in [(1,1,1,1),(-1,1,1,1),(1,-1,1,1),(1,1,-1,-1)]:
    q,ell=electric_charges(phi,eps); Qv=np.concatenate([np.zeros(4),q*np.array(signs)]); x=np.concatenate([phi,np.zeros(3)])
    g,H,T=derivs(lambda y:Phi(y,Qv,1.0,ell),x)
    e=np.diag(1/np.sqrt(np.diag(Gmetric(x)))); Ho=e.T@H@e/4
    w=np.array([0.25*(1+eps*np.exp(aI[I]*phi).sum()) for I in range(4)])
    print(signs); print(' numeric axion block:\n',Ho[3:,3:])
    for (i,j) in [(0,1),(0,2),(1,2)]:
        k=3-i-j
        print('  (%d,%d): sqrt(w0 wk)=%.6f sqrt(wi wj)=%.6f'%(i,j,2*np.sqrt(w[0]*w[k+1]),2*np.sqrt(w[i+1]*w[j+1])))
    print(' diag formula:',[1+eps*(np.cosh(phi).sum()-np.cosh(phi[i])) for i in range(3)])
