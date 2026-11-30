"""Independent SymPy checks: all-phase i-epsilon correction and fifth-jet example."""
import json
from pathlib import Path
import sympy as s
ROOT=Path(__file__).resolve().parent
x,y,e,u,v=s.symbols('x y e u v', real=True)
q0,q1,p0,p1=s.symbols('q0 q1 p0 p1', real=True)
t=x+s.I*y
E=8*y**3-4*e
g=s.diff(-s.log(E),y,2)/4
W=q0+q1*t+3*p1*t*t-p0*t**3-2*s.I*e*p0
f=s.diff(W,x)+s.I*s.diff(E,y)*W/(2*E)
V=(s.expand_complex(W*s.conjugate(W))+s.expand_complex(f*s.conjugate(f))/g)/E
origin={x:0,y:1,e:0}
R=u*u+v*v
charges={q0:v*(3*u*u+v*v)/(2*R),q1:3*u*(v*v-u*u)/(2*R),p0:u*(u*u+3*v*v)/(2*R),p1:v*(v*v-u*u)/(2*R)}
def at(z):return s.factor(z.subs(origin).subs(charges))
variables=[x,y]
hs=s.hessian(V,variables)
H=s.Matrix([[hs[i,j]/(2*g*V)for j in range(2)]for i in range(2)])
hs0=hs.applyfunc(at)
gradient=s.Matrix([at(s.diff(V,z)) for z in variables])
assert gradient==s.zeros(2,1)
disp=(-hs0.inv()*s.Matrix([at(s.diff(V,z,e))for z in variables])).applyfunc(s.factor)
H0=H.applyfunc(at)
Hp=s.Matrix([[s.factor(at(s.diff(H[i,j],e))+sum(at(s.diff(H[i,j],variables[k]))*disp[k]for k in range(2)))for j in range(2)]for i in range(2)])
slow=s.factor(s.trace((6*s.eye(2)-H0)*Hp)/4)
fast=s.factor(s.trace((H0-2*s.eye(2))*Hp)/4)
assert s.factor(slow-15*(u*u-v*v)/(2*R))==0
assert s.factor(fast+15*(3*u*u+v*v)/(2*R))==0
alpha={'H0':[[str(z)for z in row]for row in H0.tolist()],
       'point_derivative':[str(z)for z in disp],
       'hslow_derivative':str(slow),'hfast_derivative':str(fast),
       'assumptions':'u,v real, u^2+v^2>0, epsilon small; charges fixed; attractor displacement included',
       'no_first_order_fast_resonance':True,'exact_assertions_passed':True}
print('alpha exact checks passed',flush=True)

# General local holomorphic prepotential, using the symplectic K potential.
beta=s.symbols('beta',real=True)
z=s.symbols('z')
pre=-z**3+s.I*beta*(z-s.I)**5/120
F1=s.diff(pre,z); F0=2*pre-z*F1
section=(F0+s.conjugate(z)*F1).subs(z,t)
Ej=s.expand_complex(s.I*(section-s.conjugate(section))).expand()
kj=-s.log(Ej)
Wj=1-F1.subs(z,t)
aa,bb,book=s.symbols('aa bb book',real=True)
class Jet:
    def __init__(self,a):self.a=a if isinstance(a,list)else [s.sympify(a),s.S.Zero,s.S.Zero,s.S.Zero]
    def __add__(self,b):
        b=b if isinstance(b,Jet)else Jet(b)
        return Jet([s.expand(x+y)for x,y in zip(self.a,b.a)])
    __radd__=__add__
    def __neg__(self):return Jet([-v for v in self.a])
    def __sub__(self,b):return self+-(b if isinstance(b,Jet)else Jet(b))
    def __mul__(self,b):
        b=b if isinstance(b,Jet)else Jet(b)
        return Jet([s.expand(sum(self.a[j]*b.a[k-j]for j in range(k+1)))for k in range(4)])
    __rmul__=__mul__
    def inv(self):
        out=[1/self.a[0]]
        for k in range(1,4):out.append(s.expand(-sum(self.a[j]*out[k-j]for j in range(1,k+1))/self.a[0]))
        return Jet(out)
    def __truediv__(self,b):return self*(b if isinstance(b,Jet)else Jet(b)).inv()
    def __pow__(self,k):
        out=Jet(1)
        for _ in range(k):out=out*self
        return out
def jpoly(poly):
    pp=s.Poly(s.expand(poly.subs({x:book*aa,y:1+book*bb})),book)
    return Jet([pp.nth(k)for k in range(4)])
ej=jpoly(Ej);ex=jpoly(s.diff(Ej,x));ey=jpoly(s.diff(Ej,y))
gjet=(ex**2+ey**2)/(4*ej**2)-jpoly(s.diff(Ej,x,2)+s.diff(Ej,y,2))/(4*ej)
wr=jpoly(s.re(s.expand_complex(Wj)));wi=jpoly(s.im(s.expand_complex(Wj)))
wpr=jpoly(s.re(s.expand_complex(s.diff(Wj,x))));wpi=jpoly(s.im(s.expand_complex(s.diff(Wj,x))))
kx=-ex/ej;ky=-ey/ej
fr=wpr+(kx*wr+ky*wi)/2;fi=wpi+(kx*wi-ky*wr)/2
vjet=(wr**2+wi**2+(fr**2+fi**2)/gjet)/ej
gj0=s.simplify(gjet.a[0]);val=s.simplify(vjet.a[0])
grad=s.Matrix([s.diff(vjet.a[1],a)for a in [aa,bb]])
hj=s.hessian(vjet.a[2],[aa,bb])
dg=[s.diff(gjet.a[1],a)for a in [aa,bb]]
conn=[[[((1 if l==k else 0)*dg[j]+(1 if l==j else 0)*dg[k]-(1 if j==k else 0)*dg[l])/(2*gj0)for k in range(2)]for j in range(2)]for l in range(2)]
directions=[aa,bb]
T=[[[s.simplify(s.diff(vjet.a[3],directions[i],directions[j],directions[k])-sum(conn[l][j][k]*hj[i,l]+conn[l][i][j]*hj[l,k]+conn[l][i][k]*hj[l,j]for l in range(2)))for k in range(2)]for j in range(2)]for i in range(2)]
dt=[s.Rational(1,2),-s.I/2];dtbar=[s.Rational(1,2),s.I/2]
def contract(a,b,c):return s.simplify(sum(T[i][j][k]*a[i]*b[j]*c[k]for i in range(2)for j in range(2)for k in range(2)))
Tttt=contract(dt,dt,dt);Tttbar=contract(dt,dt,dtbar)
Gamma=s.simplify(T[0][1][1]/(20*val*gj0**s.Rational(3,2)))
assert val==2 and gj0==s.Rational(3,4) and grad==s.zeros(2,1)
assert hj==s.diag(18,6) and dg==[0,-s.Rational(3,2)]
assert s.simplify(Gamma+beta/(30*s.sqrt(3)))==0
assert Tttt==beta/4-3*s.I/2 and Tttbar==3*s.I/2
jet={'f':'-t^3+i*beta*(t-i)^5/120','charges':{'q0':1,'p1':1},'point':'t=i',
     'Q2':str(val),'g':str(gj0),'gradient':[str(z)for z in grad],
     'Hessian':[[str(z)for z in row]for row in hj.tolist()],
     'metric_first_derivatives':[str(z)for z in dg],
     'Txyy':str(T[0][1][1]),'Gamma':str(Gamma),
     'Tttt':str(Tttt),'Tttbar':str(Tttbar),
     'C':'3/4','DC':'0','D2C':'-i*beta/8',
     'exact_assertions_passed':True}
print('fifth-jet exact checks passed',flush=True)
out={'alpha_constant':alpha,'general_prepotential_fifth_jet':jet}
(ROOT/'beyond_alpha_and_jet.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print(json.dumps(out,indent=2))
