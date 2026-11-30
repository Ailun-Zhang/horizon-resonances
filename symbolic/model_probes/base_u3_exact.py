"""Independent exact Z=0 check for D=stu+alpha*u^3.
Uses direct SymPy differentiation of the unexpanded special-geometry potential.
"""
from pathlib import Path
import sympy as s, itertools, json, time
ROOT=Path(__file__).resolve().parent

def construct(alpha,vr=s.Integer(1),vi=s.Rational(2,5)):
    x=s.symbols('x1:4',real=True);y=s.symbols('y1:4',positive=True);t=s.symbols('t1:4');z=x+y
    D=y[0]*y[1]*y[2]+alpha*y[2]**3
    Dt=t[0]*t[1]*t[2]+alpha*t[2]**3
    g=s.simplify(-s.hessian(s.log(D),y)/4);gp=g.subs(dict(zip(y,[1,1,1])))
    charge=s.symbols('q0 q1 q2 q3 p0 p1 p2 p3',real=True)
    q0,*_=charge;q=charge[1:4];p0=charge[4];p=charge[5:]
    W=q0+sum(q[a]*t[a]+p[a]*s.diff(Dt,t[a]) for a in range(3))-p0*Dt
    target=gp*s.Matrix([vr-s.I*vi,0,0])
    eq=[s.expand(W.subs(dict(zip(t,[s.I]*3))))]+[s.expand(s.diff(W,t[a]).subs(dict(zip(t,[s.I]*3)))-target[a]) for a in range(3)]
    eq=[s.simplify(part) for v in eq for part in s.expand_complex(v).as_real_imag()]
    sol=s.solve(eq,charge,dict=True)[0]
    W=s.expand(W.subs(sol));Wxy=s.expand(W.subs(dict(zip(t,[x[a]+s.I*y[a] for a in range(3)]))))
    dw=[s.diff(Wxy,x[a])+s.I*s.diff(D,y[a])*Wxy/(2*D) for a in range(3)]
    gi=s.simplify(g.inv())
    V=s.factor((Wxy*s.conjugate(Wxy)+sum(gi[a,b]*dw[a]*s.conjugate(dw[b]) for a in range(3) for b in range(3)))/(8*D))
    G=s.diag(g,g);point=dict(zip(z,[0,0,0,1,1,1]));GP=G.subs(point)
    return z,V,G,point,sol,Wxy

def analyze(alpha,vr=1,vi=s.Rational(2,5),cubic=True):
    start=time.time();z,V,G,pt,charges,W=construct(alpha,s.sympify(vr),s.sympify(vi));m=6
    ev=lambda expr:s.factor(expr.subs(pt))
    vp=ev(V);gp=G.subs(pt);hh=s.Matrix(m,m,lambda i,j:ev(s.diff(V,z[i],z[j])));H=s.simplify(gp.inv()*hh/(2*vp))
    result=dict(alpha=str(alpha),phase=str(vr)+'+i*'+str(vi),charges={str(k):str(v) for k,v in charges.items()},V=str(vp),gradient=[str(ev(s.diff(V,v))) for v in z],H=str(H),h={str(k):v for k,v in H.eigenvals().items()},charpoly=str(s.factor(H.charpoly().as_expr())))
    print('HESSIAN '+json.dumps(result),flush=True)
    if cubic:
        slow=(H-2*s.eye(m)).nullspace();fast=(H-6*s.eye(m)).nullspace()
        gi=G.inv()
        C=[[[ev(sum(gi[l,a]*(s.diff(G[a,j],z[k])+s.diff(G[a,k],z[j])-s.diff(G[j,k],z[a]))/2 for a in range(m))) for k in range(m)] for j in range(m)] for l in range(m)]
        T={q:ev(s.diff(V,*[z[i] for i in q])) for q in itertools.combinations_with_replacement(range(m),3)}
        TC={}
        for i,j,k in T:TC[i,j,k]=s.factor(T[i,j,k]-sum(C[l][j][k]*hh[i,l]+C[l][i][j]*hh[l,k]+C[l][i][k]*hh[j,l] for l in range(m)))
        # Exact tensor zero is basis-independent: unnormalized nullspace bases suffice.
        cp=[];op=[]
        for w,u,v in itertools.product(fast,slow,slow):
            cp.append(s.factor(sum(w[i]*u[j]*v[k]*TC[tuple(sorted((i,j,k)))] for i,j,k in itertools.product(range(m),repeat=3))/(20*vp)))
            op.append(s.factor(sum(w[i]*u[j]*v[k]*T[tuple(sorted((i,j,k)))] for i,j,k in itertools.product(range(m),repeat=3))/(20*vp)))
        result.update(E1dim=len(slow),E2dim=len(fast),covariant_projection_unnormalized=list(map(str,cp)),ordinary_projection_unnormalized=list(map(str,op)),all_covariant_zero=all(v==0 for v in cp))
    result['elapsed_seconds']=time.time()-start
    return result

if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--general',action='store_true');args=ap.parse_args()
    if args.general:
        a=s.symbols('a',real=True);out=[analyze(a,1,s.Rational(2,5),False)]
        suffix='general'
    else:
        out=[analyze(a,vr,vi) for a in [s.Rational(1,11),s.Rational(1,5)] for vr,vi in [(1,0),(1,s.Rational(2,5))]]
        suffix='resonances'
    (ROOT/('base_u3_'+suffix+'.json')).write_text(json.dumps(out,indent=2),encoding='utf8')
    print(json.dumps(out,indent=2),flush=True)
