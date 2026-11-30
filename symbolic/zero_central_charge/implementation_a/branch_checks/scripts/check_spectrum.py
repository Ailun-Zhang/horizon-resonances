"""Cross-check charge inversion and the compact all-phase Hessian on saved cases."""
import json
import numpy as np
from scipy.linalg import block_diag, eigh
from census import ROOT, core, symmetric

def charge_inverse(d,z,w):
    n=len(d); x,y=np.split(z,2)
    D,Da,B,g=core.geometry(d,y)
    a=np.sqrt(8*D)*(g@w.conjugate())
    p0=a.real@y/(2*D)
    phat=np.linalg.solve(B,a.imag)
    qhat=a.real-p0*Da
    Dx=np.einsum("ijk,i,j,k",d,x,x,x)/6
    Bx=np.einsum("ijk,k->ij",d,x);Dax=Bx@x/2
    p=phat+p0*x
    q=qhat-Bx@p+p0*Dax
    return np.r_[phat@Da-q@x-p@Dax+p0*Dx,q,p0,p]

def compact(d,z,ch):
    n=len(d);y=z[n:];D,Da,_,g=core.geometry(d,y)
    Z,f,_=core.central(d,z,ch);gi=np.linalg.inv(g)
    w=gi@f.conjugate();L=Da/(2*D);a=L@w
    B=np.einsum("ijk,k->ij",d,w)/(8*D)
    v=g@w-L*a
    N=2*(np.outer(f,f.conjugate())+B@gi@B.conj().T)
    M=2*(np.outer(v,v)-a*B-B@gi@B)
    V=np.vdot(f,gi@f).real
    H=np.block([[np.real(N+M),np.imag(N-M)],[-np.imag(N+M),np.real(N-M)]])/V
    return eigh(H,block_diag(g,g),eigvals_only=True),w

def run():
    errors=[]; cases=[]
    rng=np.random.default_rng(24112029)
    for row in (ROOT/"data"/"conditional.jsonl").read_text().splitlines():
        a=json.loads(row);cases.append((np.array(a["d"]),np.array(a["point"]),np.array(a["charges"])))
    for n in (2,3):
        d=np.zeros((n,)*3)
        symmetric(d,(0,1,1) if n==2 else (0,1,2),2 if n==2 else 1)
        for axis in range(1 if n==2 else 3):
            z=np.r_[np.arange(n)*.23,np.linspace(.8,1.3,n)]
            w=np.zeros(n,dtype=complex);w[axis]=1+.71j
            ch=charge_inverse(d,z,w)
            h,_=compact(d,z,ch)
            assert np.max(abs(h-2))<1e-12
            cases.append((d,z,ch))
    basis_errors=[]
    for d,z,ch in cases:
        h,w=compact(d,z,ch)
        orig=core.analyze(d,z,ch)
        errors.append([np.max(abs(h-orig["h"])),np.max(abs(charge_inverse(d,z,w)-ch))])
        n=len(d)
        A=np.eye(n)+rng.uniform(-.14,.14,(n,n))
        d2=np.einsum("abc,ai,bj,ck->ijk",d,A,A,A)
        z2=np.r_[np.linalg.solve(A,z[:n]),np.linalg.solve(A,z[n:])]
        ch2=np.r_[ch[0],A.T@ch[1:n+1],ch[n+1],np.linalg.solve(A,ch[n+2:])]
        h2,w2=compact(d2,z2,ch2)
        basis_errors.append([np.max(abs(h2-orig["h"])),np.max(abs(charge_inverse(d2,z2,w2)-ch2)),
                             np.max(abs(A@w2-w))])
    assert max(np.max(errors),np.max(basis_errors))<1e-10
    out=dict(cases=len(cases),max_h_error=np.max(errors,axis=0)[0],
             max_charge_error=np.max(errors,axis=0)[1],max_nonorthogonal_errors=np.max(basis_errors,axis=0).tolist(),
             symmetric_h={"st2":[2]*4,"STU":[2]*6})
    (ROOT/"data"/"spectrum_check.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf8")
    print(out)

if __name__=="__main__":run()
