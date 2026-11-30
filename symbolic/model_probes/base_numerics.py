"""70-digit independent numerical t3 generic-charge attractor check."""
from pathlib import Path
import itertools,json
import sympy as s
import mpmath as mp
from base_pipeline import build
mp.mp.dps=70
ROOT=Path(__file__).resolve().parent
model=build([3],s.Integer(1),(1,[s.Rational(7,10)],s.Rational(3,10),[1]))
z=model['z'];V=model['V'];G=model['G']
v=s.lambdify(z,V,'mpmath');grad=[s.lambdify(z,s.diff(V,zi),'mpmath') for zi in z]
pt=mp.findroot(lambda x,y:(grad[0](x,y),grad[1](x,y)),(0,1),tol=mp.mpf('1e-65'),maxsteps=100)
q=v(*pt);g=mp.matrix([[s.lambdify(z,G[i,j],'mpmath')(*pt) for j in range(2)] for i in range(2)])
B=mp.diag([1/mp.sqrt(g[i,i]) for i in range(2)])
hess=mp.matrix([[s.lambdify(z,s.diff(V,z[i],z[j]),'mpmath')(*pt) for j in range(2)] for i in range(2)])
ev,evec=mp.eigsy(B*hess*B/(2*q));U=B*evec
gi=G.inv();ch=[[[s.lambdify(z,sum(gi[l,a]*(s.diff(G[a,j],z[k])+s.diff(G[a,k],z[j])-s.diff(G[j,k],z[a]))/2 for a in range(2)),'mpmath')(*pt) for k in range(2)] for j in range(2)] for l in range(2)]
t=[[[s.lambdify(z,s.diff(V,z[i],z[j],z[k]),'mpmath')(*pt) for k in range(2)] for j in range(2)] for i in range(2)]
tc=[[[t[i][j][k]-sum(ch[l][j][k]*hess[i,l]+ch[l][i][j]*hess[l,k]+ch[l][i][k]*hess[j,l] for l in range(2)) for k in range(2)] for j in range(2)] for i in range(2)]
slow=[a for a in range(2) if abs(ev[a]-2)<mp.mpf('1e-50')];fast=[a for a in range(2) if abs(ev[a]-6)<mp.mpf('1e-50')]
proj=lambda T:[sum(U[i,f]*U[j,a]*U[k,b]*T[i][j][k] for i,j,k in itertools.product(range(2),repeat=3))/(20*q) for f,a,b in itertools.product(fast,slow,slow)]
fmt=lambda val:mp.nstr(val,65)
out=dict(precision=70,charges='(q0,q1,p0,p1)=(1,7/10,3/10,1)',point=[fmt(a) for a in pt],Q2=fmt(q),gradient=[fmt(a(*pt)) for a in grad],h=[fmt(a) for a in ev],c=[fmt((mp.sqrt(1+4*a)-1)/2) for a in ev],covnorm=fmt(mp.sqrt(sum(a*a for a in proj(tc)))),ordnorm=fmt(mp.sqrt(sum(a*a for a in proj(t)))),metric_eigenvalues=[fmt(g[i,i]) for i in range(2)],covproj=[fmt(a) for a in proj(tc)],ordproj=[fmt(a) for a in proj(t)])
print(json.dumps(out,indent=2));(ROOT/'base_numeric_results.json').write_text(json.dumps(out,indent=2),encoding='utf8')
