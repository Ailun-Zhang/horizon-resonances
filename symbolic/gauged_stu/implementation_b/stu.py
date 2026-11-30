# Gauged STU model (U(1)^4 truncation of SO(8) sugra) from special geometry, numpy version.
# coordinates x=(phi1,phi2,phi3,chi1,chi2,chi3), tau_i = chi_i + i exp(-phi_i)
# sections (X;F) = (1,-t2 t3,-t1 t3,-t1 t2 ; t1 t2 t3,-t1,-t2,-t3)   [F=-2i sqrt(X0X1X2X3) frame]
import numpy as np
def taus(x): return np.array([x[3+i]+1j*np.exp(-x[i]) for i in range(3)])
def sections(t):
    t1,t2,t3=t
    X=np.array([1,-t2*t3,-t1*t3,-t1*t2]); F=np.array([t1*t2*t3,-t1,-t2,-t3])
    dX=np.array([[0,0,-t3,-t2],[0,-t3,0,-t1],[0,-t2,-t1,0]])
    dF=np.array([[t2*t3,-1,0,0],[t1*t3,0,-1,0],[t1*t2,0,0,-1]])
    return X,F,dX,dF
def Nmat(t):
    X,F,dX,dF=sections(t)
    Ki=-1/(t-np.conj(t))
    DX=dX+Ki[:,None]*X; DF=dF+Ki[:,None]*F
    A=np.column_stack([X]+[np.conj(DX[i]) for i in range(3)])
    B=np.column_stack([F]+[np.conj(DF[i]) for i in range(3)])
    return B@np.linalg.inv(A)
def Mcal(x):
    """8x8 matrix with V_BH = Qv^T Mcal Qv, Qv=(p^0..p^3,q_0..q_3); normalised so V_BH=sum q_I^2 at x=0 (electric)."""
    N=Nmat(taus(x)); R=N.real; I=N.imag; Ii=np.linalg.inv(I)
    M=np.block([[I+R@Ii@R, -R@Ii],[-Ii@R, Ii]])
    return -M
def expK(t): 
    X,F,_,_=sections(t); return 1/(1j*(np.conj(X)@F-X@np.conj(F))).real
def Pgauge(x, ell=1.0):
    t=taus(x); X,F,dX,dF=sections(t); eK=expK(t)
    Ki=-1/(t-np.conj(t)); W=X.sum(); DW=dX.sum(axis=1)+Ki*W
    ginv=4*t.imag**2
    V=eK*((ginv*np.abs(DW)**2).sum()-3*abs(W)**2)
    return V/(2*ell**2)      # normalised: P(0)=-3/ell^2
def Pclosed(x, ell=1.0):
    return -(1/ell**2)*sum(np.cosh(x[i])+0.5*x[3+i]**2*np.exp(x[i]) for i in range(3))
def Gmetric(x): return 0.25*np.diag([1,1,1,np.exp(2*x[0]),np.exp(2*x[1]),np.exp(2*x[2])])
def christoffel(x):
    G=np.zeros((6,6,6))  # G[m,i,j]
    for i in range(3):
        G[i,3+i,3+i]=-np.exp(2*x[i]); G[3+i,i,3+i]=G[3+i,3+i,i]=1.0
    return G
if __name__=='__main__':
    rng=np.random.default_rng(1)
    x=rng.normal(size=6)*0.5
    print('P special-geometry vs closed form:',Pgauge(x),Pclosed(x))
    print('expK*8*prod Im tau =',expK(taus(x))*8*np.prod(taus(x).imag))
    x0=np.array([0.3,-0.2,0.5,0,0,0.]); M=Mcal(x0)
    aI=np.array([(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)])
    print('electric block diag:',np.diag(M)[4:],' expected exp(-a_I.phi):',np.exp(-aI@x0[:3]))
    print('magnetic block diag:',np.diag(M)[:4],' expected exp(+a_I.phi):',np.exp(aI@x0[:3]))
    print('offdiag max at chi=0:',np.abs(M-np.diag(np.diag(M))).max())
    N=Nmat(taus(x)); print('N symmetric:',np.abs(N-N.T).max(),' ImN eig:',np.linalg.eigvalsh(N.imag))
