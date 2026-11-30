"""Exact counterexample to literal alignment of every symmetric-model attractor."""
from pathlib import Path
import sympy as s

OUT=Path(__file__).resolve().parent
x1,x2,y1,y2=s.symbols('x1 x2 y1 y2',real=True)
z1,z2=s.symbols('z1 z2')
coords=(x1,x2,y1,y2)

def check(D,charges,point):
    yy=(y1,y2)
    subp=dict(zip(coords,point))
    dc=D.subs({y1:z1,y2:z2})
    q0,q1,q2,p0,p1,p2=charges
    W0=q0+q1*z1+q2*z2-p0*dc+p1*s.diff(dc,z1)+p2*s.diff(dc,z2)
    subsz={z1:x1+s.I*y1,z2:x2+s.I*y2}
    W=s.expand(W0.subs(subsz))
    K=-s.log(8*D)
    g=s.Matrix(2,2,lambda i,j:s.diff(K,yy[i],yy[j])/4)
    DW=s.Matrix([s.expand(s.diff(W0,z).subs(subsz)-s.I*s.diff(K,y)*W/2) for z,y in zip((z1,z2),yy)])
    V=s.cancel((s.re(W)**2+s.im(W)**2+(s.re(DW).T*g.inv()*s.re(DW))[0]+(s.im(DW).T*g.inv()*s.im(DW))[0])/(8*D))
    G=s.diag(g,g).subs(subp)
    H=s.hessian(V,coords).subs(subp).applyfunc(s.simplify)
    f=(DW/s.sqrt(8*D)).subs(subp).applyfunc(s.simplify)
    L=s.Matrix([s.diff(D,y)/(2*D) for y in yy]).subs(subp)
    values={
        'charges':charges,'point':point,'D':D.subs(subp),'g':g.subs(subp),'W':W.subs(subp),'Z':s.simplify((W/s.sqrt(8*D)).subs(subp)),
        'f':f,'L':L,'alignment_wedge':s.simplify(f[0]*L[1]-f[1]*L[0]),
        'V':V.subs(subp),'gradient':[s.simplify(s.diff(V,c).subs(subp)) for c in coords],
        'mass_eigenvalues':(G.inv()*H/(2*V.subs(subp))).eigenvals(),
    }
    return '\n'.join(str(k)+' = '+str(v) for k,v in values.items())

out='st2 counterexample:\n'+check(y1*y2**2,(1,1,0,1,1,0),(0,0,1,1))
out+='\n\nDegree-12 control in paper basis (integer charges):\n'+check(s.Rational(2,3)*y1**3+y1**2*y2,(3,2,3,3,0,3),(0,0,1,s.Rational(1,3)))
print(out)
(OUT/'alignment_counterexample.txt').write_text(out,encoding='utf-8')
