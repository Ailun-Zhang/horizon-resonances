# Part B: full six-scalar near-horizon spectrum and cubic couplings at purely electric attractors (axions zero).
import numpy as np, itertools, sys
import os,sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stu import *
aI=np.array([(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)])
np.set_printoptions(precision=6,suppress=True,linewidth=160)
def electric_charges(phi,eps,R=1.0):
    # tau-convention: V_BH = sum q_I^2 exp(+a_I.phi).  w_I = q_I^2 exp(a_I.phi)
    ell2=R**2/eps
    w=np.array([0.25*(R**2+R**4/ell2*sum(np.exp(aI[I][i]*phi[i]) for i in range(3))) for I in range(4)])
    return np.sqrt(w*np.exp(-aI@phi)), np.sqrt(ell2)
def Phi(x,Qv,R,ell): return Qv@Mcal(x)@Qv/R**2+R**2*Pclosed(x,ell)
def derivs(f,x,h=2e-3):
    n=len(x); g=np.zeros(n); H=np.zeros((n,n)); T=np.zeros((n,n,n))
    # 4th-order central stencils on a tensor grid, built from 1D stencil products
    c1={-2:1/12,-1:-2/3,1:2/3,2:-1/12}
    cache={}
    def F(off):
        off=tuple(off)
        if off not in cache:
            y=x.copy()
            for k,v in enumerate(off): y[k]+=v*h
            cache[off]=f(y)
        return cache[off]
    def D(idx):
        # mixed first derivatives in distinct directions idx; repeated handled separately
        from collections import Counter
        cnt=Counter(idx); terms=[((),1.0)]
        st1=c1; st2={-2:-1/12,-1:4/3,0:-5/2,1:4/3,2:-1/12}; st3={-3:1/8,-2:-1,-1:13/8,1:-13/8,2:1,3:-1/8}
        res=0.0
        dirs=list(cnt.items())
        sts=[{1:st1,2:st2,3:st3}[m] for _,m in dirs]
        for combo in itertools.product(*[s.items() for s in sts]):
            off=[0]*n; coef=1.0
            for (d,_),(s,c) in zip(dirs,combo): off[d]=s; coef*=c
            res+=coef*F(off)
        return res/h**len(idx)
    for i in range(n): g[i]=D((i,))
    for i in range(n):
        for j in range(i,n): H[i,j]=H[j,i]=D((i,j))
    for i in range(n):
        for j in range(i,n):
            for k in range(j,n):
                v=D((i,j,k))
                for p in set(itertools.permutations((i,j,k))): T[p]=v
    return g,H,T
def analyse(x,Qv,R,ell,verbose=True):
    f=lambda y: Phi(y,Qv,R,ell)
    g,H,T=derivs(f,x)
    G=Gmetric(x); Ch=christoffel(x)
    P0=Pclosed(x,ell); L2=R**2/(1-2*R**2*P0)
    # covariant third derivative at a critical point
    T3=T-np.einsum('mij,mk->ijk',Ch,H)-np.einsum('mik,mj->ijk',Ch,H)-np.einsum('mjk,mi->ijk',Ch,H)
    # orthonormal frame
    e=np.diag(1/np.sqrt(np.diag(G)))
    Hh=L2/(2*R**2)*e.T@H@e
    lam,U=np.linalg.eigh(Hh)
    c=(-1+np.sqrt(1+4*lam+0j))/2
    Eb=e@U    # columns: unit-norm eigenvectors in coordinate basis
    Gam=L2/(20*R**2)*np.einsum('ijk,ia,jb,kc->abc',T3,Eb,Eb,Eb)   # cubic tensor in eigenbasis (paper normalisation)
    dP=np.array([(Pclosed(x+h_,ell)-Pclosed(x-h_,ell))/2e-6 for h_ in 1e-6*np.eye(6)])
    mix=(2*L2/R)*(Eb.T@dP)       # radius-mode forcing: (2-H) kappa = beta * mix (orthonormal components)
    if verbose:
        print(' |grad Phi| =%.2e  constraint=%.2e   L^2/R^2=%.6f'%(np.abs(g).max(), R**4*P0-R**2+Qv@Mcal(x)@Qv, L2/R**2))
        print(' H eigenvalues:',lam); print(' exponents c  :',c.real if np.all(lam>-0.25) else c)
        par=[('dil' if np.abs(Eb[3:,a]).max()<1e-6 else 'ax ') for a in range(6)]
        print(' parity       :',par)
        print(' radius-mode mixing (L^2 dP-projection, beta=1):',mix)
    return lam,c,Eb,Gam,mix
if __name__=='__main__':
    phi=np.array([0.4,-0.3,0.7]); eps=0.5
    q,ell=electric_charges(phi,eps)
    x=np.concatenate([phi,np.zeros(3)])
    for signs in [(1,1,1,1),(-1,1,1,1)]:
        Qv=np.concatenate([np.zeros(4),q*np.array(signs)])
        print('\nelectric charges q =',q*np.array(signs),' ell =',ell,' phi* =',phi)
        lam,c,Eb,Gam,mix=analyse(x,Qv,1.0,ell)
        print(' cubic tensor Gam_abc = L^2 nabla^3 Phi/(20 R^2) in eigenbasis; nonzero independent entries:')
        for a in range(6):
            for b in range(a,6):
                for d in range(b,6):
                    if abs(Gam[a,b,d])>1e-7: print('   (%d,%d,%d): % .6f'%(a,b,d,Gam[a,b,d]))
    # flat limit checks eps->0
    for signs in [(1,1,1,1),(-1,1,1,1)]:
        q,ell=electric_charges(phi,1e-8); Qv=np.concatenate([np.zeros(4),q*np.array(signs)])
        print('\nflat limit, signs',signs); analyse(x,Qv,1.0,ell)
