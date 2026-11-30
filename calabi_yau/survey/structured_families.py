"""Structured aligned phases and charge continuation; all endpoints retained."""
from cy_core import *
from fractions import Fraction
mp.mp.dps=70
out=[];failed=[];continuations=[]
for name in ['bicubic','degree18']:
    m=Model(name);da=sp.lambdify(m.coords[2:],[sp.diff(m.Dexpr,t) for t in m.coords[2:]],'mpmath')
    for ratio in ['1/3','1/2','1','2','3']:
        frac=Fraction(ratio);y=[mp.mpf(1),mp.mpf(frac.numerator)/frac.denominator]
        D=m.geometry([0,0,*y],high=True)[0];Da=da(*y)
        for phase in [mp.mpf(0),mp.mpf(1)/4,mp.mpf(2)]:
            e=(1+3*phase**2)/(1-phase**2);p0=phase*(3+phase**2)/(1-phase**2)
            ch=[e*D,phase*Da[0],phase*Da[1],p0,*y]
            r=m.refine([0,0,*y],ch,dps=70,tol='1e-58',maxit=5)
            r.update(kind='aligned',ratio=ratio,phase=phase)
            u,v=y
            k0=9*u*u*v*v*(u+v)**2/(4*(u*u+u*v+v*v)**3) if name=='bicubic' else -27*u*u*(3*u*u+3*u*v+v*v)**2/(4*v**3*(3*u+v)**3)
            r['kappa_over_V_exact_formula']=k0*((1-phase**2)/(1+phase**2))**3
            out.append(r)
    rows=json.loads((ROOT/'data'/f'{name}_certified.json').read_text())['accepted'];index=0 if name=='bicubic' else 20
    base=next(r for r in rows if r['charge_index']==index and r['branch']=='unaligned' and r['minimum']=='strict')
    baseq=list(map(mp.mpf,base['charges']))
    for direction in [-1,1]:
        point=list(map(mp.mpf,base['point']))
        for k in range(21):
            cc=baseq.copy();cc[0]+=direction*mp.mpf(k)/10
            try:
                r=m.refine(point,cc,dps=65,maxit=80);point=r['point'];r.update(model=name,q0_offset=str(direction*mp.mpf(k)/10),branch_start='unaligned',minimum='strict' if min(r['h'])>0 else 'saddle');continuations.append(r)
            except Exception as exc:
                failed.append(dict(model=name,q0_offset=str(direction*mp.mpf(k)/10),seed=point,error=repr(exc)));break
dump(ROOT/'data'/'structured_families.json',dict(dps=70,aligned=out,unaligned_continuation=continuations,failed=failed))
print('aligned',len(out),'continuation',len(continuations),'failures',len(failed))
