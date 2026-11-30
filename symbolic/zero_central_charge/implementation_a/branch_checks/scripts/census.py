"""Seeded random-charge searches, exact smoothness certificates, and conditional controls."""
import itertools
import json
from pathlib import Path
import sys
from collections import Counter

sys.dont_write_bytecode = True
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
REPOSITORY = ROOT.parents[3]
sys.path.insert(0, str(REPOSITORY / "symbolic" / "unaligned_theorem" / "general_n"))
import general_n_core as core

SEED = 24112026
prime = 1009

def symmetric(d, indices, value):
    for p in set(itertools.permutations(indices)):
        d[p] = value

def monomials(n, degree):
    if n == 1:
        return [(degree,)]
    return [(a,)+m for a in range(degree+1) for m in monomials(n-1,degree-a)]

def certificate(d):
    """Surjectivity of the polar ideal in degree n+1, certified modulo 1009."""
    n = len(d)
    targets = monomials(n,n+1)
    lookup = {a:i for i,a in enumerate(targets)}
    columns = []
    for i in range(n):
        for m in monomials(n,n-1):
            col = np.zeros(len(targets),dtype=np.int64)
            for j,k in itertools.product(range(n),repeat=2):
                w = list(m); w[j] += 1; w[k] += 1
                col[lookup[tuple(w)]] += int(d[i,j,k])
            columns.append(col)
    mat = np.array(columns,dtype=np.int64).T % prime
    rank = 0
    for col in range(mat.shape[1]):
        pivots = np.flatnonzero(mat[rank:,col])
        if not len(pivots):
            continue
        p = rank+pivots[0]
        mat[[p,rank]] = mat[[rank,p]]
        row = mat[rank]*pow(int(mat[rank,col]),-1,prime) % prime
        mat[rank+1:] = (mat[rank+1:]-mat[rank+1:,col,None]*row) % prime
        rank += 1
        if rank == len(targets):
            break
    return dict(prime=prime,rank=rank,target_dimension=len(targets))

def diagnose(d,z,ch):
    a = core.analyze(d,z,ch)
    direct = core.potential_derivatives(d,z,ch)[2]
    _,other = core.special_geometry_hessian(d,z,ch)
    a["relative_hessian_error"] = np.max(abs(direct-other))/max(1,np.max(abs(direct)))
    # Negative h has no positive attractor exponent. Store h itself in every case.
    a["c"] = [float((np.sqrt(1+4*h)-1)/2) if h>=-1e-11 else None for h in a["h"]]
    return core.serial(a)

def inverse(d,z,f):
    n=len(d)
    def parts(ch):
        zz,ff,_=core.central(d,z,ch)
        return np.r_[zz.real,ff.real,zz.imag,ff.imag]
    matrix=np.column_stack([parts(ch) for ch in np.eye(2*n+2)])
    return np.linalg.solve(matrix,np.r_[0,f.real,0,f.imag])

def conditional(rng,n,branch,j):
    T=np.zeros((n-1,)*3)
    for ids in itertools.combinations_with_replacement(range(n-1),3):
        symmetric(T,ids,rng.normal(0,1.5))
    expected=None
    if branch=="real":
        F=np.r_[1,np.sqrt(2),np.zeros(n-2)].astype(complex)
        for k in range(n-1):
            symmetric(T,(0,0,k),np.sqrt(2/3) if k==0 else 0)
        ts=np.linalg.eigvalsh(T[0,1:,1:])
        k=2/3-np.sqrt(8/3)*ts
        expected=np.sort(np.r_[[2]*4,k,k*(k-1)])
    else:
        u=rng.uniform(0,.69) if j%4 else 0.
        b=np.sqrt(1-2*u*u)
        F=np.r_[u,1,1j*b,np.zeros(n-3)]
        symmetric(T,(0,0,0),u*(2+b*b)/np.sqrt(3))
        symmetric(T,(0,0,1),0); symmetric(T,(0,1,1),u/np.sqrt(3))
        symmetric(T,(1,1,1),0)
        for k in range(2,n-1):
            symmetric(T,(0,0,k),b*b*T[1,1,k])
            symmetric(T,(0,1,k),0)
    F *= rng.uniform(.5,2)*np.exp(1j*rng.uniform(-np.pi,np.pi))
    d=core.tensor(n,2*np.sqrt(2)*T)
    scale=rng.uniform(.65,1.75)
    z=np.r_[rng.uniform(-.75,.75,n),scale,np.zeros(n-1)]
    g=core.geometry(d,z[n:])[3]
    ch=inverse(d,z,np.sqrt(np.diag(g))*F)
    a=diagnose(d,z,ch)
    hcanon,_,res=core.canonical_hessian(d,F,0)
    a.update(branch=branch,n=n,d=d.tolist(),F=core.serial(F),expected=core.serial(expected),
             canonical_h_error=float(np.max(abs(hcanon-a["h"]))),
             polar_residual=float(np.max(abs(res))/np.vdot(F,F).real))
    assert a["Z2_over_V"]<1e-25 and a["residual"]<1e-10
    assert a["canonical_h_error"]<2e-10 and a["relative_hessian_error"]<2e-10
    if expected is not None:
        assert np.max(abs(expected-a["h"]))<2e-10
    else:
        assert min(a["h"])<2
    return a

def run():
    rng=np.random.default_rng(SEED)
    out=ROOT/"data";out.mkdir(exist_ok=True)
    models=[]
    for name,entries in [("bicubic",[0,3,3,0]),("degree18",[9,3,1,0]),
                         ("st2",[0,0,2,0])]:
        d=np.zeros((2,)*3,dtype=int)
        for ids,val in zip(itertools.combinations_with_replacement(range(2),3),entries):
            symmetric(d,ids,val)
        models.append((name,0,d,32))
    for n in (3,4):
        for i in range(12):
            T=np.zeros((n-1,)*3)
            for ids in itertools.combinations_with_replacement(range(n-1),3):
                symmetric(T,ids,rng.integers(-6,7))
            models.append((f"random{n}",i,core.tensor(n,T).astype(int),6))
    stats={}; bounds={}
    with (out/"random_charges.jsonl").open("w",encoding="utf8") as file:
        for name,mid,d,count in models:
            n=len(d)
            cert=certificate(d)
            summary=stats.setdefault(name,Counter())
            summary["cubics"]+=1
            summary["smooth_certificates"]+=int(cert["rank"]==cert["target_dimension"])
            for j in range(count):
                ch=rng.integers(-6,7,size=2*n+2)
                if not ch.any(): ch[0]=1
                if name=="st2":
                    q0,qs,qt,p0,ps,pt=map(int,ch)
                    A=2*ps*pt+p0*qt;B=ps*qs+p0*q0;C=qt*qs-2*pt*q0
                    I=A*C-B*B
                    analytic=False
                    if I>0:
                        t=(-B+1j*np.sign(A)*np.sqrt(I))/A
                        s=-(q0+qt*t+ps*t*t)/(qs+2*pt*t-p0*t*t)
                        analytic=s.imag>0
                    summary["analytic_orbit_charges"]+=int(analytic)
                summary["charges"]+=1
                hits=set()
                for k in range(3):
                    x=rng.uniform(-1.5,1.5,n)
                    y=np.exp(rng.uniform(-.6,.8,n)) if n==2 else np.r_[rng.uniform(.8,1.4),rng.normal(0,.10,n-1)]
                    start=np.r_[x,y];z,log=core.newton(d,ch,start,maxit=35,tol=2e-10)
                    obs=dict(model=name,model_id=mid,charge_id=j,start_id=k,d=d.tolist(),
                             certificate=cert,charges=ch.tolist(),start=start.tolist(),solver=log)
                    summary["starts"]+=1
                    if name=="st2":obs["analytic_orbit"]=bool(analytic)
                    if z is not None and (n>2 or np.all(z[n:]>0)):
                        a=diagnose(d,z,ch)
                        if a["residual"]<1e-8:
                            summary["converged_in_domain"]+=1
                            obs["point_data"]=a
                            if a["Z2_over_V"]<1e-16:
                                summary["z0_starts"]+=1;hits.add("z0")
                                if name=="st2":
                                    assert analytic and np.max(abs(np.array(a["h"])-2))<1e-7
                    file.write(json.dumps(obs)+"\n")
                summary["z0_charges"]+=int("z0" in hits)
            print(name,mid,dict(summary),flush=True)
    controls=[conditional(rng,n,b,j) for n in (3,4) for b in ("real","complex") for j in range(32)]
    with (out/"conditional.jsonl").open("w",encoding="utf8") as f:
        for a in controls:f.write(json.dumps(a)+"\n")
    for a in controls:
        key=f'{a["branch"]}{a["n"]}';c=bounds.setdefault(key,Counter())
        h=min(a["h"]);c["total"]+=1
        c["saddle" if h < -1e-8 else "pd" if h>1e-8 else "semidefinite"]+=1
        c["hmin_below_two"]+=int(h<2-1e-8)
    results=dict(seed=SEED,random_charges=stats,conditional=bounds,
                 max_conditional_h_error=max(a["canonical_h_error"] for a in controls),
                 max_conditional_gradient=max(a["residual"] for a in controls),
                 max_conditional_Z2_over_V=max(a["Z2_over_V"] for a in controls))
    (out/"census_summary.json").write_text(json.dumps(results,indent=2)+"\n",encoding="utf8")

if __name__=="__main__":
    run()
