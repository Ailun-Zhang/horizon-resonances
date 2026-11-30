"""Independent 80-digit differentiation of original |Z|^2+g^-1 f fbar."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from high_precision import *

records=[]
for n,ensemble in [(3,'targeted'),(4,'targeted'),(3,'broad'),(4,'broad')]:
    source=f'newton_n{n}_{ensemble}_minima.json';raw=json.loads((ROOT/source).read_text())
    refined=[json.loads(line) for line in (ROOT/f'newton_n{n}_{ensemble}_70digit.jsonl').read_text().splitlines()]
    inds={0,min(range(len(refined)),key=lambda i:float(refined[i]['h'][0])),max(range(len(refined)),key=lambda i:float(refined[i]['phase_defect']))}
    for idx in sorted(inds):
        rec=raw[idx];r=refined[idx];mp.mp.dps=80;model=Model(rec['d']);z=vv(r['point']);ch=vv(rec['charges']);m=2*n
        def original(*co):
            pos=mp.matrix(co);Z,f,_=model.central(pos,ch);y=pos[n:,0];B=model.contract(y);Da=B*y/2;D=(y.T*Da)[0]/3;g=ob(Da,Da)/(4*D**2)-B/(4*D)
            return abs(Z)**2+mp.re((f.conjugate().T*(g**-1)*f)[0])
        V,grad,H,D,g=model.evaluate(z,ch)
        grad_original=mp.matrix([mp.diff(original,tuple(z),tuple(int(k==i) for k in range(m))) for i in range(m)])
        hess_original=mp.matrix([[mp.diff(original,tuple(z),tuple(int(k==i)+int(k==j) for k in range(m))) for j in range(m)] for i in range(m)])
        r90=refine(rec,source,idx,dps=90)
        error=max(abs(mp.mpf(r['h'][k])-r90['h'][k]) for k in range(m))
        record=dict(n=n,ensemble=ensemble,index=idx,attempt=rec['attempt'],value_relative_error=abs(V-original(*z))/V,gradient_relative_error=mp.norm(grad-grad_original)/V,hessian_relative_error=mp.norm(H-hess_original)/mp.norm(H),eigenvalue_70_vs_90_max_error=error,residual90=r90['residual'])
        records.append(record);print(json.dumps(st(record)),flush=True)
(ROOT/'original_potential_validation.json').write_text(json.dumps(st(records),indent=2))
