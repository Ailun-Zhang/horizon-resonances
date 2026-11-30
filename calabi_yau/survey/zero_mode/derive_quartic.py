"""Exact massive-relaxed D0-D4 quartic; independently checked in Wolfram.

Convention: q0=D(p)>0, p0=q_a=0, t=i*p, G=diag(g,g), u^T G u=1.
V_eff=Vstar+kappa*amplitude**4+O(amplitude**6).
"""
from pathlib import Path
import sympy as s
import json
ROOT=Path(__file__).resolve().parent
y1,y2,r=s.symbols('y1 y2 r',positive=True)
y=s.Matrix([y1,y2]); p={y1:1,y2:r}
MODELS={'bicubic':s.Rational(3,2)*y1*y2*(y1+y2),
        'degree18':y1*(3*y1**2+3*y1*y2+y2**2)/2,
        'st2':y1*y2**2/2,
        'binary_1231':(y1**3+6*y1**2*y2+9*y1*y2**2+y2**3)/6}

def calc(D):
    Da=s.Matrix([s.diff(D,z) for z in y]); A=s.hessian(D,y)
    g=(Da*Da.T/D**2-A/D)/4
    uu=s.Matrix([Da[1],-Da[0]])
    N2=s.factor((uu.T*g*uu)[0]); B=s.factor((uu.T*A*uu)[0])
    C=s.Matrix([(uu.T*s.diff(A,z)*uu)[0] for z in y])
    T=C-B*Da/D
    disp=-(8*D*g).inv()*T/2
    bare=s.factor(B**2/(8*D)); relax=s.factor((T.T*(8*D*g).inv()*T)[0]/8)
    kap=s.factor((bare-relax)/N2**2)
    return {'D':D,'N2':N2,'raw_u':uu,'bare':bare,'relax':relax,
            'kappa':kap,'kappa_over_V':s.factor(kap/(2*D)),
            'massive_displacement':disp.applyfunc(s.factor)/N2,
            'det_g':s.factor(g.det()),'g':g}

out={}
for name,D in MODELS.items():
    result=calc(D)
    out[name]={k:str(v) for k,v in result.items()}
    print('\n'+name,flush=True)
    for k,v in result.items():
        if k!='g':print(k, v,flush=True)
    print('ratio_p=(1,r)',s.factor(result['kappa_over_V'].subs(p)),flush=True)
    print('p=(1,1)',{k:str(v.subs({y1:1,y2:1})) for k,v in result.items() if k in ['D','N2','raw_u','kappa','kappa_over_V','massive_displacement']},flush=True)
(ROOT/'quartic_exact.json').write_text(json.dumps(out,indent=2),encoding='utf8')
