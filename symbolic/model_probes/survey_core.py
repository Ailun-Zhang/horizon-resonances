"""Independent cubic special-geometry computation using derivative jets.
No import or reuse of the supplied quick probes. Real coordinates (x,y).
All arrays hold actual derivatives, not Taylor coefficients. Python 3.12.
"""
import itertools, math, json
import numpy as np
import scipy.linalg as sla
from scipy.optimize import minimize
import mpmath as mp

class Jet:
    dim=2
    order=2
    dtype=float
    def __init__(self,v,g=None,h=None,t=None):
        m=self.dim; dt=self.dtype
        self.v=v
        self.g=np.zeros(m,dtype=dt) if g is None else g
        self.h=np.zeros((m,m),dtype=dt) if h is None else h
        self.t=(np.zeros((m,m,m),dtype=dt) if t is None else t) if self.order==3 else None
    @classmethod
    def variable(cls,v,i):
        a=cls(v); a.g[i]=1; return a
    def __add__(a,b):
        if not isinstance(b,Jet): return Jet(a.v+b,a.g.copy(),a.h.copy(),None if a.t is None else a.t.copy())
        return Jet(a.v+b.v,a.g+b.g,a.h+b.h,None if a.t is None else a.t+b.t)
    __radd__=__add__
    def __neg__(a): return a*(-1)
    def __sub__(a,b): return a+(-b)
    def __rsub__(a,b): return -a+b
    def __mul__(a,b):
        if not isinstance(b,Jet): return Jet(a.v*b,a.g*b,a.h*b,None if a.t is None else a.t*b)
        h=a.h*b.v+a.v*b.h+np.outer(a.g,b.g)+np.outer(b.g,a.g)
        t=None
        if a.t is not None:
            t=a.t*b.v+a.v*b.t
            for H,g in [(a.h,b.g),(b.h,a.g)]:
                t=t+H[:,:,None]*g[None,None,:]+H[:,None,:]*g[None,:,None]+H[None,:,:]*g[:,None,None]
        return Jet(a.v*b.v,a.g*b.v+a.v*b.g,h,t)
    __rmul__=__mul__
    def __pow__(a,k):
        if k==0:return Jet(a.v*0+1)
        if k==1:return a
        v=a.v**k; d1=k*a.v**(k-1); d2=k*(k-1)*a.v**(k-2)
        h=d1*a.h+d2*np.outer(a.g,a.g)
        t=None
        if a.t is not None:
            d3=0 if k==2 else k*(k-1)*(k-2)*a.v**(k-3)
            t=d1*a.t+d2*(a.h[:,:,None]*a.g[None,None,:]+a.h[:,None,:]*a.g[None,:,None]+a.h[None,:,:]*a.g[:,None,None])+d3*a.g[:,None,None]*a.g[None,:,None]*a.g[None,None,:]
        return Jet(v,d1*a.g,h,t)
    def __truediv__(a,b):return a*(b**-1 if isinstance(b,Jet) else (mp.mpf(1)/b if a.dtype==object else 1/b))
    def __rtruediv__(a,b):return b*a**-1

def det(a):
    n=len(a)
    if n==0:return 1
    if n==1:return a[0][0]
    return sum((-1)**j*a[0][j]*det([row[:j]+row[j+1:] for row in a[1:]]) for j in range(n))
def inv(a):
    den=det(a); n=len(a)
    return [[((-1)**(i+j))*det([row[:i]+row[i+1:] for k,row in enumerate(a) if k!=j])/den for j in range(n)] for i in range(n)]

def tensor(n, entries):
    d=np.zeros((n,n,n))
    for inds,val in entries.items():
        for p in set(itertools.permutations(inds)):d[p]=val
    return d

class Cubic:
    def __init__(self,name,d): self.name=name; self.d=d; self.n=len(d)
    def geometry(self,y,mpmath=False):
        n=self.n; d=np.array([mp.mpf(str(v)) for v in self.d.flat],dtype=object).reshape(self.d.shape) if mpmath else self.d; dt=object if mpmath else float
        D=sum(d[i,j,k]*y[i]*y[j]*y[k] for i,j,k in itertools.product(range(n),repeat=3))/6
        Da=np.array([sum(d[a,j,k]*y[j]*y[k] for j,k in itertools.product(range(n),repeat=2))/2 for a in range(n)],dtype=dt)
        Dab=np.array([[sum(d[a,b,k]*y[k] for k in range(n)) for b in range(n)] for a in range(n)],dtype=dt)
        g=(np.outer(Da,Da)/D**2-Dab/D)/4
        dg=np.array([[[-d[a,b,c]/D+(Dab[a,b]*Da[c]+Dab[a,c]*Da[b]+Da[a]*Dab[b,c])/D**2-2*Da[a]*Da[b]*Da[c]/D**3 for c in range(n)] for b in range(n)] for a in range(n)],dtype=dt)/4
        return D,g,dg
    def jet(self,point,ch,order=2,mpmath=False):
        n=self.n; d=np.array([mp.mpf(str(v)) for v in self.d.flat],dtype=object).reshape(self.d.shape) if mpmath else self.d; Jet.dim=2*n; Jet.order=order; Jet.dtype=object if mpmath else float
        z=[Jet.variable(v,i) for i,v in enumerate(point)]; x=z[:n]; y=z[n:]
        q0=ch[0]; q=ch[1:n+1]; p0=ch[n+1]; p=ch[n+2:]
        D=sum(d[i,j,k]*y[i]*y[j]*y[k] for i,j,k in itertools.product(range(n),repeat=3))/6
        Da=[sum(d[a,j,k]*y[j]*y[k] for j,k in itertools.product(range(n),repeat=2))/2 for a in range(n)]
        Dab=[[sum(d[a,b,k]*y[k] for k in range(n)) for b in range(n)] for a in range(n)]
        di=inv(Dab)
        pd=[p[a]-p0*x[a] for a in range(n)]
        qd=[q[a]+sum(d[a,b,c]*(p[b]*x[c]-p0*x[b]*x[c]/2) for b,c in itertools.product(range(n),repeat=2)) for a in range(n)]
        qd0=q0+sum(q[a]*x[a] for a in range(n))+sum(d[a,b,c]*(p[a]*x[b]*x[c]/2-p0*x[a]*x[b]*x[c]/6) for a,b,c in itertools.product(range(n),repeat=3))
        qy=sum(qd[a]*y[a] for a in range(n)); pD=sum(pd[a]*Da[a] for a in range(n))
        return (qd0**2/2+qy**2/4+pD**2/2)/D-sum(qd[a]*di[a][b]*qd[b]+pd[a]*Dab[a][b]*pd[b] for a,b in itertools.product(range(n),repeat=2))/2+D*p0**2/2
    def valid(self,point):
        try:
            D,g,_=self.geometry(np.asarray(point)[self.n:]); return np.isfinite(D) and D>1e-10 and np.linalg.eigvalsh(g)[0]>1e-9
        except (ValueError,ZeroDivisionError,np.linalg.LinAlgError):return False
    def central(self,point,ch):
        n=self.n; d=self.d; t=np.array(point[:n])+1j*np.array(point[n:]); D,g,_=self.geometry(np.array(point[n:])); q0=ch[0];q=ch[1:n+1];p0=ch[n+1];p=ch[n+2:]
        W=q0+np.dot(q,t)+sum(d[a,b,c]*(p[a]*t[b]*t[c]/2-p0*t[a]*t[b]*t[c]/6) for a,b,c in itertools.product(range(n),repeat=3))
        val=self.jet(point,ch).v
        return abs(W)**2/(8*D*val)
    def newton(self,point,ch,tol=2e-11,maxit=100):
        x=np.array(point,dtype=float)
        if not self.valid(x):return None
        for it in range(maxit):
            j=self.jet(x,ch); scale=max(1,abs(j.v)); err=np.linalg.norm(j.g)/scale
            if err<tol:return x
            ev,U=np.linalg.eigh(j.h); lim=1e-11*max(1,np.max(abs(ev)))
            step=U@((U.T@j.g)*np.array([1/e if abs(e)>lim else 0 for e in ev]))
            if np.linalg.norm(step)>2*np.linalg.norm(x):step*=2*np.linalg.norm(x)/np.linalg.norm(step)
            accepted=False
            for ls in range(22):
                xp=x-step*2**(-ls)
                if not self.valid(xp):continue
                jp=self.jet(xp,ch)
                if np.linalg.norm(jp.g)/max(1,abs(jp.v))<err:
                    x=xp;accepted=True;break
            if not accepted:return None
        return None
    def analyze(self,point,ch):
        n=self.n; z=np.array(point); D,g,dg=self.geometry(z[n:]); G=sla.block_diag(g,g); j=self.jet(z,ch,3)
        h,U=sla.eigh(j.h,G);h=h/(2*j.v)
        cs=[float((np.sqrt(1+4*e)-1)/2) if e>=-.25 else None for e in h]
        Dg=np.zeros((2*n,2*n,2*n));Dg[:n,:n,n:]=dg;Dg[n:,n:,n:]=dg
        Gi=np.linalg.inv(G); C=np.zeros((2*n,2*n,2*n))
        for l,i,k in itertools.product(range(2*n),repeat=3):
            C[l,i,k]=sum(Gi[l,a]*(Dg[a,k,i]+Dg[a,i,k]-Dg[i,k,a]) for a in range(2*n))/2
        T=j.t.copy()
        for i,k,l in itertools.product(range(2*n),repeat=3):
            T[i,k,l]-=sum(C[a,k,l]*j.h[i,a]+C[a,i,k]*j.h[a,l]+C[a,i,l]*j.h[k,a] for a in range(2*n))
        slow=U[:,np.abs(h-2)<1e-7];fast=U[:,np.abs(h-6)<1e-7]
        norms=[]
        for ten in [T,j.t]:
            proj=np.einsum('ijk,ia,jb,kc->abc',ten,fast,slow,slow)/(20*j.v)
            norms.append(float(np.linalg.norm(proj)))
        zr=self.central(z,ch)
        branch='BPS' if abs(zr-1)<1e-7 else ('nonBPS_Z0' if zr<1e-12 else 'nonBPS_Zneq0')
        return dict(model=self.name,charges=list(map(float,ch)),point=z.tolist(),V=float(j.v),volume=float(D),metric_min=float(np.linalg.eigvalsh(g)[0]),gradient_residual=float(np.linalg.norm(j.g)/j.v),h=h.tolist(),c=cs,Z2_over_V=float(zr),branch=branch,Gamma_cov=norms[0],Gamma_ord=norms[1],E1dim=slow.shape[1],E2dim=fast.shape[1],minimum='strict' if min(h)>1e-7 else ('saddle' if min(h)<-1e-7 else 'quadratic_PSD_only'))

MODELS={
 'binary_1231':tensor(2,{(0,0,0):1,(0,0,1):2,(0,1,1):3,(1,1,1):1}),
 'binary_8100':tensor(2,{(0,0,0):8,(0,0,1):4}),
 'binary_st2plus':tensor(2,{(0,1,1):2,(0,0,0):-.3}),
 'ternary_stuplus':tensor(3,{(0,1,2):1,(0,0,0):-.3,(1,1,1):-.12,(2,2,2):-.18}),
 'ternary_stuplus2':tensor(3,{(0,1,2):1,(0,0,0):-.6,(1,1,1):-.3,(2,2,2):-.12,(0,0,1):.12})
}
