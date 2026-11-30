# Part D: dyonic attractors of gauged STU (8 charges, axions on). Random scan of the near-horizon spectrum,
# then targeted optimisation towards integer spectra.
import os,sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, itertools
from scipy.optimize import least_squares
from stu import *
c1={-2:1/12,-1:-2/3,1:2/3,2:-1/12}; c2={-2:-1/12,-1:4/3,0:-5/2,1:4/3,2:-1/12}
def Mderivs(x,h=1e-2):
    n=6; M0=Mcal(x); dM=np.zeros((n,8,8)); ddM=np.zeros((n,n,8,8))
    def F(off):
        y=x.copy()
        for k,v in off: y[k]+=v*h
        return Mcal(y)
    for i in range(n):
        for s,c in c1.items(): dM[i]+=c*F([(i,s)])/h
        for s,c in c2.items(): ddM[i,i]+=c*(F([(i,s)]) if s else M0)/h**2
    for i in range(n):
        for j in range(i+1,n):
            for (s,c),(t,d) in itertools.product(c1.items(),c1.items()):
                ddM[i,j]+=c*d*F([(i,s),(j,t)])/h**2
            ddM[j,i]=ddM[i,j]
    return M0,dM,ddM
def Pderivs(x,ell,h=1e-3):
    n=6; f=lambda y:Pclosed(y,ell); P0=f(x); dP=np.zeros(n); ddP=np.zeros((n,n)); E=np.eye(n)*h
    for i in range(n):
        dP[i]=sum(c*f(x+s*E[i]) for s,c in c1.items())/h
        ddP[i,i]=sum(c*f(x+s*E[i]) for s,c in c2.items())/h**2
        for j in range(i+1,n):
            ddP[i,j]=ddP[j,i]=sum(c*d*f(x+s*E[i]+t*E[j]) for (s,c),(t,d) in itertools.product(c1.items(),c1.items()))/h**2
    return P0,dP,ddP
def attractor_charges(x,eps,rng,tries=6):
    """R=1. Find Q (8) with grad Phi=0 and constraint; returns list of distinct solutions."""
    ell=1/np.sqrt(eps); M0,dM,ddM=Mderivs(x); P0,dP,ddP=Pderivs(x,ell)
    def res(Q): return np.concatenate([[Q@dM[i]@Q+dP[i] for i in range(6)],[Q@M0@Q-(1-P0)]])
    sols=[]
    for t in range(tries):
        r=least_squares(res,rng.normal(size=8),xtol=1e-14,ftol=1e-14,gtol=1e-14)
        if np.abs(r.fun).max()<1e-9: sols.append(r.x)
    return sols,(M0,dM,ddM,P0,dP,ddP)
def spectrum(x,Q,data):
    M0,dM,ddM,P0,dP,ddP=data
    H=np.einsum('a,ijab,b->ij',Q,ddM,Q)+ddP
    Ch=christoffel(x); g=np.einsum('a,iab,b->i',Q,dM,Q)+dP   # ~0
    e=np.diag(1/np.sqrt(np.diag(Gmetric(x)))); L2=1/(1-2*P0)
    return np.linalg.eigvalsh(L2/2*e.T@H@e)
if __name__=='__main__':
    rng=np.random.default_rng(11); rows=[]
    for t in range(1500):
        x=np.concatenate([rng.normal(size=3)*rng.choice([0.3,1.0,2.0]), rng.normal(size=3)*rng.choice([0.0,0.3,1.0])])
        eps=10**rng.uniform(-3,2)
        sols,data=attractor_charges(x,eps,rng,tries=3)
        for Q in sols: rows.append((eps,)+tuple(spectrum(x,Q,data)))
    rows=np.array(rows); print('number of dyonic attractors sampled:',len(rows))
    lam=rows[:,1:]
    print('H range overall: [%.4f, %.4f]'%(lam.min(),lam.max()))
    print('fraction with max H >= 2 (some c>=1): %.3f ;  with max H >= 6 (c>=2): %.4f'%((lam[:,-1]>=2).mean(),(lam[:,-1]>=6).mean()))
    print('fraction with second-largest H >= 2: %.4f'%((lam[:,-2]>=2).mean()))
    print('fraction with min H < 0: %.3f ; fraction with ALL six H >= 2: %.4f'%((lam[:,0]<0).mean(),(lam[:,0]>=2).mean()))
    for lo,hi in [(1e-3,1e-2),(1e-2,1e-1),(1e-1,1),(1,10),(10,100)]:
        m=(rows[:,0]>=lo)&(rows[:,0]<hi)
        if m.sum(): print(' eps in [%g,%g): n=%d  max H=%.4f  max 2nd H=%.4f  max of min H=%.4f  max of 3rd-smallest H=%.4f'%(lo,hi,m.sum(),lam[m,-1].max(),lam[m,-2].max(),lam[m,0].max(),lam[m,2].max()))
    np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)),'d_scan_rows.npy'),rows)
