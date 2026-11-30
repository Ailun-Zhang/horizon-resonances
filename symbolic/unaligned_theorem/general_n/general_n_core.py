"""Canonical cubic geometry and charge reconstruction; no external writes."""
import sys
sys.dont_write_bytecode=True
import itertools,json
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag,eigh

ROOT=Path(__file__).resolve().parent

def tensor(n,transverse):
    """D=y0^3-y0*sum(yA^2)+A_ABC*yA*yB*yC/6."""
    d=np.zeros((n,n,n));d[0,0,0]=6
    for a in range(1,n):
        for p in set(itertools.permutations((0,a,a))): d[p]=-2
    d[1:,1:,1:]=transverse
    return d

def canonical_yukawa(d):
    n=len(d);g=np.diag([.75]+[.5]*(n-1));s=1/np.sqrt(np.diag(g))
    C=d*np.einsum('i,j,k->ijk',s,s,s)/8
    T=C[1:,1:,1:];I=np.eye(n-1)
    E=np.zeros((n,n,n,n))
    E[1:,1:,1:,1:]=(2/3)*(np.einsum('ab,cd->abcd',I,I)+np.einsum('ac,bd->abcd',I,I)+np.einsum('ad,bc->abcd',I,I))-(np.einsum('abe,cde->abcd',T,T)+np.einsum('ace,bde->abcd',T,T)+np.einsum('ade,bce->abcd',T,T))
    return C,E,g

def canonical_hessian(d,F,Z):
    C,E,g=canonical_yukawa(d); n=len(F)
    V=abs(Z)**2+np.vdot(F,F).real
    cf=np.einsum('ijk,k->ij',C,F.conj())
    N=2*np.eye(n)*abs(Z)**2+2*np.outer(F,F.conj())+2*cf@cf.conj().T
    M=-4j*Z.conjugate()*cf+np.einsum('ijkl,k,l->ij',E,F.conj(),F.conj())
    # Real order x,y, with g whitened.  Hessian/(2V).
    H=np.block([[np.real(N+M),-np.imag(M)+np.imag(N)],[-np.imag(M)-np.imag(N),np.real(N-M)]])/V
    residual=2*Z.conjugate()*F-1j*np.einsum('ijk,j,k->i',C,F.conj(),F.conj())
    return np.linalg.eigvalsh(H),H,residual

def geometry(d,y):
    D=np.einsum('ijk,i,j,k',d,y,y,y)/6
    Da=np.einsum('ijk,j,k->i',d,y,y)/2
    B=np.einsum('ijk,k->ij',d,y)
    g=np.outer(Da,Da)/(4*D**2)-B/(4*D)
    return D,Da,B,g

def central(d,z,ch):
    n=len(d); x,y=np.split(np.asarray(z),2);t=x+1j*y
    q0=ch[0];q=ch[1:n+1];p0=ch[n+1];p=ch[n+2:]
    D,Da,B,g=geometry(d,y)
    Dt=np.einsum('ijk,i,j,k',d,t,t,t)/6
    Dat=np.einsum('ijk,j,k->i',d,t,t)/2
    Bt=np.einsum('ijk,k->ij',d,t)
    W=q0+q@t+p@Dat-p0*Dt
    f=(q+Bt@p-p0*Dat+1j*Da/(2*D)*W)/np.sqrt(8*D)
    return W/np.sqrt(8*D),f,g

def charges_at_base(d,F,Z):
    n=len(d);z=np.r_[np.zeros(n),1.,np.zeros(n-1)]
    g=np.diag([.75]+[.5]*(n-1));f=np.sqrt(np.diag(g))*F
    target=np.r_[Z.real,f.real,Z.imag,f.imag]
    cols=[]
    for j in range(2*n+2):
        ch=np.eye(2*n+2)[j];zz,ff,_=central(d,z,ch)
        cols.append(np.r_[zz.real,ff.real,zz.imag,ff.imag])
    return np.linalg.solve(np.array(cols).T,target)

def potential_derivatives(d,z,ch):
    """Exact first/second derivatives of the dressed-charge potential.

    The differentiation is analytic, including derivatives of B(y)^-1.
    All input coordinates and charges are real; B must be invertible.
    """
    n=len(d);m=2*n;x,y=np.split(np.asarray(z),2)
    q0=ch[0];q=np.asarray(ch[1:n+1]);p0=ch[n+1];p=np.asarray(ch[n+2:])
    D,Da,B,g=geometry(d,y)
    Dx=np.einsum('ijk,i,j,k',d,x,x,x)/6;Dax=np.einsum('ijk,j,k->i',d,x,x)/2;Bx=np.einsum('ijk,k->ij',d,x)
    Bi=np.linalg.inv(B);pd=p-p0*x;qd=q+Bx@p-p0*Dax
    qd0=q0+q@x+p@Dax-p0*Dx
    J=np.einsum('ijk,k->ij',d,pd)
    dv=np.r_[np.zeros(n),Da];dh=np.zeros((m,m));dh[n:,n:]=B
    a=qd@y;ag=np.r_[J@y,qd];ah=np.zeros((m,m));ah[:n,:n]=-p0*B;ah[:n,n:]=J;ah[n:,:n]=J
    b=pd@Da;bg=np.r_[-p0*Da,B@pd];bh=np.zeros((m,m));bh[:n,n:]=-p0*B;bh[n:,:n]=-p0*B;bh[n:,n:]=J
    cg=np.r_[qd,np.zeros(n)];chess=np.zeros((m,m));chess[:n,:n]=J
    U=qd0**2/2+a*a/4+b*b/2
    Ug=qd0*cg+a*ag/2+b*bg
    Uh=np.outer(cg,cg)+qd0*chess+(np.outer(ag,ag)+a*ah)/2+np.outer(bg,bg)+b*bh
    v=Bi@qd;Cq=qd@v
    qg=np.r_[2*J@v,-np.einsum('i,ijk,j->k',v,d,v)]
    qh=np.zeros((m,m));qh[:n,:n]=2*J@Bi@J-2*p0*np.einsum('ijk,k->ij',d,v)
    dvb=np.einsum('ijk,j->ik',d,v)
    qh[:n,n:]=-2*J@Bi@dvb;qh[n:,:n]=qh[:n,n:].T;qh[n:,n:]=2*dvb.T@Bi@dvb
    Cp=pd@B@pd;pg=np.r_[-2*p0*B@pd,np.einsum('i,ijk,j->k',pd,d,pd)]
    ph=np.zeros((m,m));ph[:n,:n]=2*p0*p0*B;ph[:n,n:]=-2*p0*J;ph[n:,:n]=-2*p0*J
    V=U/D-Cq/2-Cp/2+D*p0*p0/2
    grad=Ug/D-U*dv/D**2-qg/2-pg/2+dv*p0*p0/2
    hess=Uh/D-(np.outer(Ug,dv)+np.outer(dv,Ug))/D**2-U*dh/D**2+2*U*np.outer(dv,dv)/D**3-qh/2-ph/2+dh*p0*p0/2
    return V,grad,hess,D,g

def valid_point(d,z):
    if not np.all(np.isfinite(z)) or np.max(abs(z))>1e5:return False
    try:
        D,_,_,g=geometry(d,z[len(d):])
        ev=np.linalg.eigvalsh(g)
        if not(D>1e-10 and ev[0]>max(1e-10,ev[-1]*1e-10)):return False
        np.linalg.cholesky(g)
        return True
    except (ValueError,ZeroDivisionError,np.linalg.LinAlgError,FloatingPointError):return False

def newton(d,ch,z,maxit=70,tol=2e-11):
    z=np.array(z,dtype=float);n=len(d)
    if not valid_point(d,z):return None,{'reason':'invalid_start','iterations':0}
    for it in range(maxit):
        V,grad,H,D,g=potential_derivatives(d,z,ch);G=block_diag(g,g)
        try:res=np.linalg.norm(np.linalg.solve(np.linalg.cholesky(G),grad))/V
        except np.linalg.LinAlgError:return None,{'reason':'ill_conditioned_metric','iterations':it}
        if res<tol:return z,{'reason':'converged','iterations':it,'residual':res}
        ev,U=np.linalg.eigh(H);cut=max(np.max(abs(ev))*1e-12,1e-15)
        step=U@((U.T@grad)*np.where(abs(ev)>cut,1/np.where(abs(ev)>cut,ev,1),0))
        norm=np.sqrt(max(0.,step@G@step))
        if norm>1.:step/=norm
        for k in range(18):
            trial=z-step*2.**(-k)
            if not valid_point(d,trial):continue
            try:
                v2,g2,_,_,gg=potential_derivatives(d,trial,ch)
                r2=np.linalg.norm(np.linalg.solve(np.linalg.cholesky(block_diag(gg,gg)),g2))/v2
            except (ValueError,ZeroDivisionError,np.linalg.LinAlgError,FloatingPointError):continue
            if r2<res*(1-1e-5*2.**(-k)):
                z=trial;break
        else:return None,{'reason':'line_search_stalled','iterations':it+1,'residual':res}
    return None,{'reason':'iteration_limit','iterations':maxit,'residual':res}

def analyze(d,z,ch):
    n=len(d);V,grad,H,D,g=potential_derivatives(d,z,ch);G=block_diag(g,g)
    h=eigh(H/(2*V),G,eigvals_only=True);Z,f,_=central(d,z,ch)
    L=geometry(d,z[n:])[1]/(2*D);gi=np.linalg.inv(g)
    align=np.real(f.conj()@gi@f-abs(L@gi@f)**2/(L@gi@L))/V
    return dict(point=z,charges=ch,V=V,D=D,metric_min=np.linalg.eigvalsh(g)[0],h=h,c=(np.sqrt(np.maximum(0,1+4*h))-1)/2,Z2_over_V=abs(Z)**2/V,unalignment=align,residual=np.sqrt(max(0,grad@np.linalg.solve(G,grad)))/V)

def special_geometry_hessian(d,z,ch):
    """Independent complex derivative formula, in original real coordinates.

    Returns the ordinary Hessian by adding Gamma*partial V to its holomorphic
    block.  At criticality this correction vanishes.
    """
    n=len(d);D,Da,B,g=geometry(d,z[n:]);gi=np.linalg.inv(g);Z,f,_=central(d,z,ch)
    dg=(np.einsum('ik,j->ijk',B,Da)+np.einsum('i,jk->ijk',Da,B))/(4*D**2)-np.einsum('i,j,k->ijk',Da,Da,Da)/(2*D**3)-d/(4*D)+np.einsum('ij,k->ijk',B,Da)/(4*D**2)
    Gamma=-.5j*np.einsum('kl,jli->kij',gi,dg)
    C=d/(8*D);Ki=1j*Da/(2*D)
    DC=2*np.einsum('i,jkl->ijkl',Ki,C)-np.einsum('aij,akl->ijkl',Gamma,C)-np.einsum('aik,jal->ijkl',Gamma,C)-np.einsum('ail,jka->ijkl',Gamma,C)
    fu=gi@f.conj();cf=np.einsum('ijk,k->ij',C,fu)
    dv=2*Z.conjugate()*f-1j*cf@fu
    N=2*g*abs(Z)**2+2*np.outer(f,f.conj())+2*cf@gi@cf.conj().T
    M=-4j*Z.conjugate()*cf-1j*np.einsum('ijkl,k,l->ij',DC,fu,fu)
    M+=np.einsum('kij,k->ij',Gamma,dv)
    H=2*np.block([[np.real(N+M),-np.imag(M)+np.imag(N)],[-np.imag(M)-np.imag(N),np.real(N-M)]])
    return np.r_[2*dv.real,-2*dv.imag],H

def active_example(n=3,u=1.,v=1.,phase=0.,spectator=-5.):
    k=(2*u*u-v*v)/(2*np.sqrt(3)*u);a=(2*k+2*u/np.sqrt(3))/v
    T=np.zeros((n-1,)*3);T[0,0,0]=a
    for i in range(1,n-1):
        for p in set(itertools.permutations((0,i,i))):T[p]=spectator
    d=tensor(n,2*np.sqrt(2)*T)
    F=np.r_[u,v,np.zeros(n-2)].astype(complex)*np.exp(1j*phase)
    Z=-1j*k*np.exp(3j*phase)
    h,H,res=canonical_hessian(d,F,Z)
    return dict(d=d,F=F,Z=Z,charges=charges_at_base(d,F,Z),h=h,H=H,res=res)

def serial(obj):
    if isinstance(obj,dict):return {k:serial(v) for k,v in obj.items()}
    if isinstance(obj,np.ndarray):return serial(obj.tolist())
    if isinstance(obj,(tuple,list)):return [serial(v) for v in obj]
    if isinstance(obj,complex):return [obj.real,obj.imag]
    if isinstance(obj,np.generic):return serial(obj.item())
    return obj

def dump(name,obj):
    (ROOT/name).write_text(json.dumps(serial(obj),indent=2),encoding='utf-8')

if __name__=='__main__':
    for th in np.linspace(0,np.pi,9):
        e=active_example(3,phase=th)
        print(th,e['h'],np.max(abs(e['res'])),flush=True)
