"""Independent cubic special-geometry checks, exact rational inputs.
Run: python base_pipeline.py. All output remains beside this script.
Real coordinates are (x1,...,xn,y1,...,yn); G=g direct-sum g.
"""
from pathlib import Path
import itertools, json, time
import sympy as s
import mpmath as mp
ROOT=Path(__file__).resolve().parent
mp.mp.dps=70

def build(weights, prefactor, charges):
    n=len(weights)
    x=s.symbols('x1:'+str(n+1),real=True);y=s.symbols('y1:'+str(n+1),positive=True)
    t=s.symbols('t1:'+str(n+1));txy=[x[i]+s.I*y[i] for i in range(n)]
    D=prefactor*s.prod(t[i]**weights[i] for i in range(n))
    q0,q,p0,p=charges
    W=q0+sum(q[i]*t[i] for i in range(n))-p0*D+sum(p[i]*s.diff(D,t[i]) for i in range(n))
    Wxy=s.expand(W.subs(dict(zip(t,txy)))); Wbar=s.conjugate(Wxy)
    V=Wxy*Wbar
    for i in range(n):
        Di=s.expand(s.diff(W,t[i]).subs(dict(zip(t,txy)))+s.I*weights[i]*Wxy/(2*y[i]))
        V+=4*y[i]**2/s.Integer(weights[i])*Di*s.conjugate(Di)
    V=s.expand(V/(8*prefactor*s.prod(y[i]**weights[i] for i in range(n))))
    G=s.diag(*([s.Rational(weights[i],4)/y[i]**2 for i in range(n)]*2))
    return dict(n=n,x=x,y=y,t=t,z=x+y,W=W, Wxy=Wxy,V=V,G=G,weights=weights,prefactor=prefactor,charges=charges)

def transform_charges(weights,prefactor,charges,b,c):
    model=build(weights,prefactor,charges);t=model['t'];n=len(t)
    # f(t)=(t+b)/(c*t+1+b*c), det=1. Wnew=den^weight Wseed(f(t)).
    den=[c[i]*t[i]+1+b[i]*c[i] for i in range(n)]
    trans={t[i]:(t[i]+b[i])/den[i] for i in range(n)}
    Wnew=s.cancel(s.prod(den[i]**weights[i] for i in range(n))*model['W'].subs(trans,simultaneous=True))
    Wnew=s.Poly(s.expand(Wnew),*t)
    zero=(0,)*n; q0=Wnew.coeff_monomial(zero)
    q=[Wnew.coeff_monomial(tuple(int(i==j) for i in range(n))) for j in range(n)]
    p0=-Wnew.coeff_monomial(tuple(weights))/prefactor
    p=[]
    for j in range(n):
        powers=list(weights);powers[j]-=1
        p.append(Wnew.coeff_monomial(tuple(powers))/(prefactor*weights[j]))
    newcharges=(q0,q,p0,p)
    assert s.expand(build(weights,prefactor,newcharges)['W']-Wnew.as_expr())==0
    newt=[s.simplify(((1+b[i]*c[i])*s.I-b[i])/(1-c[i]*s.I)) for i in range(n)]
    point=[s.re(v).simplify() for v in newt]+[s.im(v).simplify() for v in newt]
    return newcharges,point

def mpnum(expr):
    return mp.mpf(str(s.N(expr,mp.mp.dps)))

def calc(model, point, label, do_exact=True):
    started=time.time();z=model['z'];n=model['n'];m=2*n;V=model['V'];G=model['G']
    sub=dict(zip(z,point));val=lambda a:s.factor(a.subs(sub))
    Q2=val(V);gp=G.subs(sub)
    gradient=s.Matrix([val(s.diff(V,zi)) for zi in z])
    if any(v!=0 for v in gradient): raise ValueError((label,gradient))
    hess=s.Matrix(m,m,lambda i,j:val(s.diff(V,z[i],z[j])))
    H=s.simplify(gp.inv()*hess/(2*Q2))
    third={idx:val(s.diff(V,*[z[i] for i in idx])) for idx in itertools.combinations_with_replacement(range(m),3)}
    def T(i,j,k):return third[tuple(sorted((i,j,k)))]
    gi=G.inv()
    Christ=[[[val(sum(gi[l,a]*(s.diff(G[a,j],z[k])+s.diff(G[a,k],z[j])-s.diff(G[j,k],z[a]))/2 for a in range(m))) for k in range(m)] for j in range(m)] for l in range(m)]
    cov={}
    for i,j,k in third:
        cov[i,j,k]=s.simplify(T(i,j,k)-sum(Christ[l][j][k]*hess[i,l]+Christ[l][i][j]*hess[l,k]+Christ[l][i][k]*hess[j,l] for l in range(m)))
    def TC(i,j,k):return cov[tuple(sorted((i,j,k)))]
    slow=(H-2*s.eye(m)).nullspace();fast=(H-6*s.eye(m)).nullspace()
    def orthonormal(vectors):
        ans=[]
        for v in vectors:
            for u in ans:v=s.simplify(v-u*(u.T*gp*v)[0])
            ans.append(s.simplify(v/s.sqrt((v.T*gp*v)[0])))
        return ans
    slow=orthonormal(slow);fast=orthonormal(fast)
    covproj=[];ordproj=[]
    for w in fast:
      for u in slow:
       for v in slow:
        covproj.append(s.simplify(sum(w[i]*u[j]*v[k]*TC(i,j,k) for i in range(m) for j in range(m) for k in range(m))/(20*Q2)))
        ordproj.append(s.simplify(sum(w[i]*u[j]*v[k]*T(i,j,k) for i in range(m) for j in range(m) for k in range(m))/(20*Q2)))
    covnorm=s.sqrt(sum(v*v for v in covproj));ordnorm=s.simplify(s.sqrt(sum(v*v for v in ordproj)))
    eigs=H.eigenvals();ceigs={s.simplify((s.sqrt(1+4*h)-1)/2):mult for h,mult in eigs.items()}
    W0=val(model['Wxy']); DW=[]
    for i in range(n):DW.append(val(s.diff(model['Wxy'],model['x'][i])+s.I*model['weights'][i]*model['Wxy']/(2*model['y'][i])))
    branch='BPS' if all(v==0 for v in DW) else ('non-BPS Z=0' if W0==0 else 'non-BPS Z!=0')
    result=dict(label=label,charges=str(model['charges']),point=list(map(str,point)),Q2=str(Q2),branch=branch,H=str(H),h={str(k):v for k,v in eigs.items()},c={str(k):v for k,v in ceigs.items()},W_attractor=str(W0),DW_attractor=list(map(str,DW)),covnorm=str(covnorm),ordnorm=str(ordnorm),ordnorm_decimal=str(s.N(ordnorm,18)),covproj=list(map(str,covproj)),ordproj=list(map(str,ordproj)),metric_eigenvalues=[str(v) for v in gp.eigenvals()],positive_semidefinite=all(h>=0 for h in eigs),elapsed_seconds=time.time()-started)
    print(json.dumps(result),flush=True)
    return result

def run():
    out=[]
    models=[('t3',[3],s.Integer(1)),('st2',[1,2],s.Rational(1,2)),('STU',[1,1,1],s.Integer(1))]
    for name,weights,pref in models:
        n=len(weights); p=[s.Integer(1)]*n
        seeds=[('BPS',(-pref,[0]*n,0,p)),('nonBPS',(pref,[0]*n,0,p))]
        if n>1:
            seeds.append(('Z0',(pref,[0]*n,0,[-1]+[1]*(n-1))))
        for label,charges in seeds:
            out.append(calc(build(weights,pref,charges),[0]*n+[1]*n,name+'_'+label+'_seed'))
            b=[s.Rational(i+1,3) for i in range(n)];c=[s.Rational(i+1,4) for i in range(n)]
            ch,pt=transform_charges(weights,pref,charges,b,c)
            out.append(calc(build(weights,pref,ch),pt,name+'_'+label+'_generic'))
        if n==1:
            for q0 in [s.Integer(1),s.Integer(-1)]:
                out.append(calc(build(weights,pref,(q0,[0],1,[0])),[0,1],'t3_D0D6_q'+str(q0)))
    (ROOT/'base_exact_results.json').write_text(json.dumps(out,indent=2),encoding='utf8')

if __name__=='__main__':run()
