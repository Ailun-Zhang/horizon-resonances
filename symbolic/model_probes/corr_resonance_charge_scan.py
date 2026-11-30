"""Keep the nonsymmetric attractor fixed and continue its quadratic charge constraints."""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import root
from survey_core import Cubic,tensor
ROOT=Path(__file__).resolve().parent
rows=json.loads((ROOT/'survey_other.json').read_text())
seed=[r for r in rows if r['model']=='binary_Z0_deform'][-1]
mod=Cubic('binary_fixedpoint_charge_tune',tensor(2,{(0,1,1):1,(0,0,0):-.3}))
point=np.array(seed['point']);ch=np.array(seed['charges']);V0=seed['V']
m=len(ch);fixed=3;free=[i for i in range(m) if i!=fixed]
A=np.zeros((5,m,m))
basis=np.eye(m)
def vals(q):
    j=mod.jet(point,q)
    return np.r_[j.g,j.v]
diag=[vals(v) for v in basis]
for a in range(m):
    A[:,a,a]=diag[a]
    for b in range(a):
        A[:,a,b]=A[:,b,a]=(vals(basis[a]+basis[b])-diag[a]-diag[b])/2
target=np.r_[np.zeros(4),V0]
out=[]
for sign in [1,-1]:
    prev=ch.copy()
    for tt in np.linspace(0,4,401):
        fp=ch[fixed]+sign*tt
        def residual(unknown):
            q=prev.copy();q[free]=unknown;q[fixed]=fp
            return np.einsum('kij,i,j->k',A,q,q)-target
        def jac(unknown):
            q=prev.copy();q[free]=unknown;q[fixed]=fp
            return (2*np.einsum('kij,j->ki',A,q))[:,free]
        sol=root(residual,prev[free],jac=jac,tol=1e-11)
        if np.linalg.norm(residual(sol.x))>1e-9:break
        prev[free]=sol.x;prev[fixed]=fp
        z=mod.analyze(point,prev);z['charge_parameter']=fp;z['scan_sign']=sign
        out.append(z)
        if len(out)%10==0:print('scan',sign,tt,z['c'],flush=True)
        if z['h'][-1]>6.01:
            print('CROSS',z,flush=True);break
(ROOT/'corr_resonance_charge_scan.json').write_text(json.dumps(out,indent=2))
