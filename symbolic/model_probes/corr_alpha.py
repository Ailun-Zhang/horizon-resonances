"""Independent SymPy/mpmath check of i*epsilon prepotential corrections.
Run: python corr_alpha.py
All outputs are written beside this file. Exact derivatives; 70 decimal digits.
"""
from pathlib import Path
import json
import sympy as s
import mpmath as mp

mp.mp.dps = 70
ROOT = Path(__file__).resolve().parent


def make_model(name, charges, d111=0):
    n = 1 if name == 't3' else 2
    xx = s.symbols('x:'+str(n), real=True)
    yy = s.symbols('y:'+str(n), positive=True)
    ep = s.Symbol('ep', real=True)
    tt = [xx[i] + s.I*yy[i] for i in range(n)]
    if n == 1:
        d = yy[0]**3
        dt = tt[0]**3
    else:
        d = yy[0]*yy[1]**2/2 + d111*yy[0]**3/6
        dt = tt[0]*tt[1]**2/2 + d111*tt[0]**3/6
    q0, qa, p0, pa = charges
    w = q0 + sum(qa[i]*tt[i]+pa[i]*s.diff(dt,xx[i]) for i in range(n)) - p0*dt - 2*s.I*ep*p0
    k = -s.log(8*d-4*ep)
    gm = s.hessian(k, yy)/4
    gmi = gm.inv().applyfunc(s.factor)
    dw = s.Matrix([s.diff(w,xx[i])-s.I*s.diff(k,yy[i])*w/2 for i in range(n)])
    val = s.factor(s.expand_complex(w*s.conjugate(w)+(dw.T*gmi*s.conjugate(dw))[0])/(8*d-4*ep))
    coords = xx+yy
    metric = s.diag(gm,gm)
    hess = s.hessian(val,coords)
    args=coords+(ep,)
    lf=lambda obj:s.lambdify(args,obj,'mpmath',cse=True)
    third = [[[s.diff(val,coords[i],coords[j],coords[k]) for k in range(2*n)] for j in range(2*n)] for i in range(2*n)]
    dmetric = [[[s.diff(metric[i,j],coords[k]) for k in range(2*n)] for j in range(2*n)] for i in range(2*n)]
    return dict(n=n,val=lf(val), grad=lf(s.Matrix([s.diff(val,z) for z in coords])),hess=lf(hess), metric=lf(metric),third=lf(third), dmetric=lf(dmetric),w=lf(w))


def evaluate(model, epsilon, guess):
    n=model['n'];m=2*n
    grad=lambda *z:tuple(model['grad'](*z,epsilon))
    jac=lambda *z:model['hess'](*z,epsilon)
    point=mp.findroot(grad,guess,J=jac,tol=mp.mpf('1e-60'),maxsteps=100,solver='mdnewton')
    aa=tuple(point)+(epsilon,)
    V=model['val'](*aa);G=model['metric'](*aa);V2=model['hess'](*aa)
    L=mp.cholesky(G);Li=L**-1
    h,U=mp.eigsy(Li*V2*Li.T/(2*V));E=Li.T*U
    c=[(mp.sqrt(1+4*h[i])-1)/2 for i in range(m)]
    T0=model['third'](*aa);DG=model['dmetric'](*aa);Gi=G**-1
    C=[[[sum(Gi[l,a]*(DG[a][j][i]+DG[a][i][j]-DG[i][j][a])/2 for a in range(m)) for j in range(m)] for i in range(m)] for l in range(m)]
    T=[[[T0[i][j][k]-sum(C[l][j][k]*V2[i,l]+C[l][i][j]*V2[l,k]+C[l][i][k]*V2[j,l] for l in range(m)) for k in range(m)] for j in range(m)] for i in range(m)]
    slow=[j for j in range(m) if abs(h[j]-2)<mp.mpf('.05')]
    fast=[j for j in range(m) if abs(h[j]-6)<mp.mpf('.05')]
    def norm(ten):
        acc=0
        for a in fast:
            for b in slow:
                for d in slow:
                    coeff=sum(E[i,a]*E[j,b]*E[k,d]*ten[i][j][k] for i in range(m) for j in range(m) for k in range(m))/(20*V)
                    acc+=coeff**2
        return mp.sqrt(acc)
    uni=min(range(m),key=lambda j:abs(h[j]-2))
    continued_from_universal=[sum(E[i,a]*E[j,uni]*E[k,uni]*T[i][j][k] for i in range(m) for j in range(m) for k in range(m))/(20*V) for a in range(m)]
    return dict(point=list(point),V=V,h=list(h),c=c,gamma_continued=norm(T),ordinary_continued=norm(T0),universal_mode_cubic_to_all=continued_from_universal,gradient_max=max(abs(t) for t in grad(*point)),W=model['w'](*aa))


def serial(obj):
    if isinstance(obj,dict):return {k:serial(v) for k,v in obj.items()}
    if isinstance(obj,(list,tuple)):return [serial(v) for v in obj]
    return mp.nstr(obj,60)


def main():
    cases=[
        ('t3_BPS_D0D4','t3',(-1,[0],0,[1]),[0,1]),
        ('t3_nonBPS_D0D4','t3',(1,[0],0,[1]),[0,1]),
        ('t3_nonBPS_D0D6','t3',(1,[0],1,[0]),[0,1]),
        ('t3_nonBPS_generic','t3',(1,[s.Rational(7,10)],s.Rational(3,10),[1]),[s.Rational(-1,10),1]),
        ('st2_BPS','st2',(-1,[0,0],0,[2,1]),[0,0,2,1]),
        ('st2_nonBPS_Zneq0','st2',(1,[0,0],0,[2,1]),[0,0,2,1]),
        ('st2_nonBPS_Z0','st2',(1,[0,0],0,[-2,1]),[0,0,2,1]),
    ]
    outputs={}
    for label,name,charges,guess in cases:
        print('BUILD',label,flush=True)
        mod=make_model(name,charges)
        baseguess=[mp.mpf(str(z)) if not isinstance(z,s.Rational) else mp.mpf(int(z.p))/int(z.q) for z in guess]
        rows=[]
        for eps in [mp.mpf(0),mp.mpf('1e-5'),mp.mpf('-1e-5')]:
            data=evaluate(mod,eps,baseguess)
            if eps==0:baseguess=data['point']
            rows.append(dict(epsilon=eps,**data))
            print(label,mp.nstr(eps,8),'c',*[mp.nstr(z,18) for z in data['c']],'GammaCont',mp.nstr(data['gamma_continued'],18),flush=True)
        outputs[label]=serial(rows)
        (ROOT/'corr_numeric.json').write_text(json.dumps(outputs,indent=2),encoding='utf-8')
    print('Saved corr_numeric.json',flush=True)

if __name__=='__main__':main()
