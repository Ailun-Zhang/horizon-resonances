"""Exact aligned-charge map ranks and phase-dependent quartic reduction."""
from pathlib import Path
import json
import sympy as s
ROOT=Path(__file__).resolve().parent
x1,x2,y1,y2,a,v=s.symbols('x1 x2 y1 y2 a v',real=True)
xs=s.Matrix([x1,x2]);ys=s.Matrix([y1,y2]);coords=s.Matrix([x1,x2,y1,y2])
q0,q1,q2,p0,p1,p2=s.symbols('q0 q1 q2 p0 p1 p2',real=True)
charges=s.Matrix([q0,q1,q2,p0,p1,p2]); pp=s.Matrix([p1,p2]);qq=s.Matrix([q1,q2])
MODELS={'bicubic':s.Rational(3,2)*y1*y2*(y1+y2),'degree18':y1*(3*y1**2+3*y1*y2+y2**2)/2}

def build(D):
    Da=s.Matrix([s.diff(D,z) for z in ys]);A=s.hessian(D,ys)
    g=(Da*Da.T/D**2-A/D)/4; G=s.diag(g,g)
    Dx=D.subs(dict(zip(ys,xs)), simultaneous=True)
    Dax=Da.subs(dict(zip(ys,xs)), simultaneous=True)
    Apx=s.Matrix([[(s.diff(A[i,j],y1)*p1+s.diff(A[i,j],y2)*p2) for j in range(2)]for i in range(2)])
    qd0=q0+(qq.T*xs)[0]+(xs.T*Apx*xs)[0]/2-p0*Dx
    qd=qq+Apx*xs-p0*Dax; pd=pp-p0*xs
    pot=(qd0**2/2+(qd.T*ys)[0]**2/4+(pd.T*Da)[0]**2/2)/D-((qd.T*A.inv()*qd)[0]+(pd.T*A*pd)[0])/2+D*p0**2/2
    return Da,A,G,s.factor(pot)

out={}
for name,D in MODELS.items():
    Da,A,G,V=build(D)
    e=a*(1+3*v*v)/(1-v*v);c=a*v*(3+v*v)/(1-v*v);b=a*v
    px=a*ys+c*xs; qx=b*Da-a*A*xs-c*Da.subs(dict(zip(ys,xs)), simultaneous=True)
    # Correct x-dependent q0 uses cubic contraction (a/2)d y x x = a/2 x.A(y).x.
    q0x=e*D-b*(Da.T*xs)[0]+a*(xs.T*A*xs)[0]/2+c*D.subs(dict(zip(ys,xs)), simultaneous=True)
    cmap=s.Matrix([q0x,*qx,c,*px]);J=cmap.jacobian([x1,x2,y1,y2,a,v])
    ranks=[]; results=[]
    for vv in [s.Rational(0),s.Rational(1,4),s.Rational(1,2),s.Rational(3,4),s.Rational(99,100)]:
        ppnt={x1:0,x2:0,y1:1,y2:1,a:1,v:vv}
        cp=cmap.subs(ppnt);z0={x1:0,x2:0,y1:1,y2:1}
        vp=s.factor(V.subs(dict(zip(charges,cp)))); V0=vp.subs(z0)
        H=s.hessian(vp,coords).subs(z0);G0=G.subs(z0)
        null=H.nullspace();assert len(null)==1
        ur=null[0];nr=s.factor((ur.T*G0*ur)[0]);un=ur/s.sqrt(nr)
        # Effective quartic in an arbitrary linear complement; use Moore-Penrose inverse.
        d0=s.Symbol('d0',real=True)
        vline=vp.subs({coords[i]:coords[i]+d0*un[i] for i in range(4)}, simultaneous=True)
        bare=s.simplify(s.diff(vline,d0,4).subs({**z0,d0:0})/24)
        tr=s.Matrix([s.diff(vline,d0,d0,coords[i]).subs({**z0,d0:0}) for i in range(4)])
        relaxed=s.simplify(bare-(tr.T*H.pinv()*tr)[0]/8)
        B=s.Matrix([s.diff(V,z) for z in coords]).jacobian(charges).subs(dict(zip(charges,cp))).subs(z0)
        J0=J.subs(ppnt)
        row={'v':str(vv),'charges':str(cp),'V':str(V0),'null':str(un),'bare_over_V':str(s.simplify(bare/V0)),'kappa_over_V':str(s.factor(relaxed/V0)),'Jrank':J0.rank(),'Jdet':str(J0.det()),'critical_q_rank':B.rank(),'null_B':str(s.simplify(un.T*B))}
        print(name,row,flush=True);results.append(row)
    out[name]=results
    (ROOT/'phase_exact.json').write_text(json.dumps(out,indent=2),encoding='utf8')
