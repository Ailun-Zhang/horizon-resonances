"""Exact n=3 center quartic, all shape coefficients and all phases.
Only the necessary degree-four null line and degree-three massive forces
are expanded, avoiding the much larger full degree-four jet.
"""
import sympy as s,json
from pathlib import Path
from zero_exact import potential_jet
OUT=Path(__file__).resolve().parent
v=s.symbols('v',real=True)
k0,k1,k2,k3=s.symbols('k0 k1 k2 k3',real=True)
x,a,b,r,y,z=s.symbols('x a b r y z',real=True)
f,g,mu=s.symbols('f g mu',real=True)
cc=1-v*v; ss=2*v; ll=1+v*v
C=k0*y**3+3*k1*y*y*z+3*k2*y*z*z+k3*z**3
ch=(v*(v*v+3),[1-v*v,0,0],1+3*v*v,[3*v*(1-v*v),0,0])
zero=[0,cc*f,cc*g,0,-ss*f,-ss*g]
massive=[[cc,0,0,-ss,0,0],[ss,0,0,cc,0,0],[0,ss,0,0,cc,0],[0,0,ss,0,0,cc]]
print('n3 null line',flush=True)
raw=s.factor(potential_jet(C,[r,y,z],[x,a,b],ch,zero,4)[4]/ll**4)
print('n3 raw quartic complete',flush=True)
forces=[]
for i,mm in enumerate(massive):
    direction=[u+mu*w for u,w in zip(zero,mm)]
    jet3=potential_jet(C,[r,y,z],[x,a,b],ch,direction,3)[3]
    forces.append(s.factor(s.diff(jet3,mu).subs(mu,0)/ll**3))
    print('n3 massive force',i,'complete',flush=True)
hh=s.diag(18*ll**3,6*ll**3,4*ll**3,4*ll**3)
ex=s.factor((s.Matrix(forces).T*hh.inv()*s.Matrix(forces))[0]/2)
kap=s.factor(raw-ex)
Cs=C.subs({y:f,z:g}); grad=s.Matrix([s.diff(Cs,f),s.diff(Cs,g)])
pred=(1-v*v)**3*((f*f+g*g)**2/s.Integer(6)-grad.dot(grad)/8)
res=s.factor(kap-pred)
print('massive forces:',forces,flush=True)
print('quartic residual:',res,flush=True)
(OUT/'zero_n3_results.json').write_text(json.dumps({'raw_quartic':str(raw),'forces':[str(a) for a in forces],'exchange':str(ex),'effective_quartic':str(kap),'predicted_quartic':str(pred),'residual':str(res),'method':'necessary null-direction quartic and all massive quadratic couplings, all coefficients symbolic'},indent=2))
