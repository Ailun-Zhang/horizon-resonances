"""Verify supplied special-geometry Hessians against direct real differentiation."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import json, importlib.util
import sympy as s
ROOT=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('core',ROOT.parents[1]/'calabi_yau'/'survey'/'cy_core.py')
core=importlib.util.module_from_spec(spec); spec.loader.exec_module(core)
b=s.symbols('b',real=True)
core.MODEL_DATA['normal']=(6,0,-2,6*b)
m=core.Model('normal')
x=m.coords[:2]; y=m.coords[2:]; pt=dict(zip(m.coords,[0,0,1,0])); I=s.I
g=m.gexpr.subs(pt); gi=g.inv(); D=m.Dexpr
K=[I*s.diff(D,v)/(2*D) for v in y]
C=[[[s.diff(D,y[i],y[j],y[k])/(8*D) for k in range(2)] for j in range(2)] for i in range(2)]
gam=[[[sum(gi[a,l]*(-I/2)*s.diff(m.gexpr[j,l],y[i]).subs(pt) for l in range(2)) for j in range(2)] for i in range(2)] for a in range(2)]
dc=[[[[s.simplify(2*K[i].subs(pt)*C[j][k][l].subs(pt)-sum(gam[a][i][j]*C[a][k][l].subs(pt)+gam[a][i][k]*C[j][a][l].subs(pt)+gam[a][i][l]*C[j][k][a].subs(pt) for a in range(2))) for l in range(2)] for k in range(2)] for j in range(2)] for i in range(2)]
q0,q1,q2,p0,p1,p2=m.charges
Z=(q0-3*p1+I*(q1+p0))/s.sqrt(8)
f=s.Matrix([(-q1+3*p0+3*I*(q0+p1))/(2*s.sqrt(8)),(q2-2*I*p2)/s.sqrt(8)])
w=gi*s.conjugate(f)
M=s.Matrix(2,2,lambda i,j: -4*I*s.conjugate(Z)*sum(C[i][j][k].subs(pt)*w[k] for k in range(2))-I*sum(dc[i][j][k][l]*w[k]*w[l] for k in range(2) for l in range(2)))
N=s.Matrix(2,2,lambda i,j: 2*g[i,j]*Z*s.conjugate(Z)+2*f[i]*s.conjugate(f[j])+2*sum(C[i][k][l].subs(pt)*C[j][a][c].subs(pt)*gi[k,a]*w[l]*s.conjugate(w[c]) for k in range(2) for l in range(2) for a in range(2) for c in range(2)))
H=m.hessexpr.subs(pt); grad=m.gradexpr.subs(pt)
dz=s.Matrix([(grad[i]-I*grad[i+2])/2 for i in range(2)])
directM=s.Matrix(2,2,lambda i,j:(H[i,j]-H[i+2,j+2]-I*(H[i,j+2]+H[i+2,j]))/4-sum(gam[a][i][j]*dz[a] for a in range(2)))
directN=s.Matrix(2,2,lambda i,j:(H[i,j]+H[i+2,j+2]+I*(H[i,j+2]-H[i+2,j]))/4)
resM=(directM-M).applyfunc(s.simplify);resN=(directN-N).applyfunc(s.simplify)
gradidentity=s.Matrix([2*s.conjugate(Z)*f[i]-I*sum(C[i][j][k].subs(pt)*w[j]*w[k] for j in range(2) for k in range(2)) for i in range(2)])
resgrad=(dz-gradidentity).applyfunc(s.simplify)
out={'assumptions':'b and all six charges real; x=0,y=(1,0),D=1,g positive; identities hold even off stationarity','gradient_residual':str(resgrad),'M_residual':str(resM),'N_residual':str(resN),'DC2222':str(dc[1][1][1][1])}
(ROOT/'hessian_verification.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
print(json.dumps(out,indent=2))
assert resM==s.zeros(2) and resN==s.zeros(2) and resgrad==s.zeros(2,1)
