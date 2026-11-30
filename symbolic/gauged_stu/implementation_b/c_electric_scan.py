# Part C: closed-form electric spectrum (dilatons + axions) vs special-geometry numerics; scan of the electric sector.
import os,sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from stu import *
from b_spectrum import electric_charges, analyse
aI=np.array([(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)])
def closed_form(phi,eps,signs):
    C=np.cosh(phi); S=np.sinh(phi); s=np.array(signs)
    w=np.array([0.25*(1+eps*np.exp(aI[I]*phi).sum()) for I in range(4)])      # w_I/R^2
    x=1+2*eps*C.sum()                                                        # R^2/L^2
    M=np.zeros((3,3)); A=np.zeros((3,3))
    for i in range(3):
        M[i,i]=A[i,i]=1+eps*(C.sum()-C[i])
        for j in range(3):
            if i!=j:
                k=3-i-j; M[i,j]=eps*S[k]          # tau-convention sign (phi -> -phi relative to Duff-Liu convention)
                # pairs of charges: {0,k+1} and {i+1,j+1}
                A[i,j]=-2*(s[0]*s[k+1]*np.sqrt(w[0]*w[k+1])-s[i+1]*s[j+1]*np.sqrt(w[i+1]*w[j+1]))
    return np.sort(np.linalg.eigvalsh(2*M/x)), np.sort(np.linalg.eigvalsh(2*A/x))
rng=np.random.default_rng(7)
dev=0
for t in range(20):
    phi=rng.normal(size=3); eps=10**rng.uniform(-2,1); signs=rng.choice([-1,1],size=4)
    q,ell=electric_charges(phi,eps); Qv=np.concatenate([np.zeros(4),q*signs]); x=np.concatenate([phi,np.zeros(3)])
    lam,c,Eb,Gam,mix=analyse(x,Qv,1.0,ell,verbose=False)
    d,a=closed_form(phi,eps,signs)
    dev=max(dev,np.abs(np.sort(np.concatenate([d,a]))-np.sort(lam)).max())
print('max |closed form - numerics| over 20 random electric attractors: %.2e'%dev)
# big scan with the closed form
N=400000; stats={1:[9,-9,9,-9],-1:[9,-9,9,-9]}; nbf=0; ntot=0; c1cross=0
for t in range(N):
    phi=rng.normal(size=3)*rng.choice([0.3,1,2.5]); eps=10**rng.uniform(-4,3)
    for sg in (1,-1):
        d,a=closed_form(phi,eps,(sg,1,1,1)); st=stats[sg]
        st[0]=min(st[0],d[0]); st[1]=max(st[1],d[-1]); st[2]=min(st[2],a[0]); st[3]=max(st[3],a[-1])
        if sg==-1:
            ntot+=1; nbf+= a[0]<-0.25
for sg in (1,-1):
    st=stats[sg]; print('sign(prod q)=%+d : dilaton H in [%.5f, %.5f]  axion H in [%.5f, %.5f]'%(sg,*st))
print('fraction of prod q<0 samples with an axion below the AdS2 BF bound H<-1/4: %.3f'%(nbf/ntot))
# where does the fast axion cross c=1 (H=2) on the equal-phi=0 line (prod q<0)?
for eps in [0.01,0.05,0.1,0.2,0.3,0.5,1,3,10,100]:
    d,a=closed_form(np.zeros(3),eps,(-1,1,1,1)); print(' phi=0 eps=%-6g dil H=%s  axion H=%s'%(eps,np.round(d,4),np.round(a,4)))
