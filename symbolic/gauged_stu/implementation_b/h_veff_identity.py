# Part H: check  d2 V_eff = L^2 d2 Phi  and  d3 V_eff = L^2 d3 Phi + 2 L^4 (dP (x) d2Phi, symmetrised)  at an attractor.
# V_eff(phi)=x solves x^2 P - x + V_BH = 0;  Phi = V_BH/R^2 + R^2 P at fixed R^2 = x(p);  L^2 = x/(1-2xP).
import sympy as sp
a,b=sp.symbols('a b'); x0=sp.Rational(7,5)
P=-(1+sp.Rational(1,3)*a+sp.Rational(1,5)*b+a**2/2+a*b/7+b**2/3+a**3/4+a**2*b/5+b**3/9+a*b**2/11)
Pa,Pb=[sp.diff(P,v).subs({a:0,b:0}) for v in (a,b)]
V0=x0-x0**2*P.subs({a:0,b:0})
V=V0-x0**2*(Pa*a+Pb*b)+sp.Rational(9,4)*a**2+sp.Rational(1,2)*a*b+3*b**2+a**3/3-a**2*b/2+a*b**2/7+b**3/5
x=(1-sp.sqrt(1-4*V*P))/(2*P)
at={a:0,b:0}; vs=(a,b)
assert sp.simplify(x.subs(at)-x0)==0
Phi=V/x0+x0*P; L2=x0/(1-2*x0*P.subs(at))
print('grad Phi:',[sp.diff(Phi,v).subs(at) for v in vs],' grad V_eff:',[sp.nsimplify(sp.diff(x,v).subs(at)) for v in vs])
d=lambda f,*i: sp.diff(f,*[vs[k] for k in i]).subs(at)
ok2=all(sp.simplify(d(x,i,j)-L2*d(Phi,i,j))==0 for i in range(2) for j in range(2))
ok3=all(sp.simplify(d(x,i,j,k)-(L2*d(Phi,i,j,k)+2*L2**2*(d(P,i)*d(Phi,j,k)+d(P,j)*d(Phi,i,k)+d(P,k)*d(Phi,i,j))))==0 for i in range(2) for j in range(2) for k in range(2))
print('second-derivative identity:',ok2,'  third-derivative identity:',ok3)
