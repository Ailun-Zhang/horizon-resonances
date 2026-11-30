import json
import sympy as s
from pathlib import Path
OUT=Path(__file__).resolve().parent
v,k=s.symbols('v k', real=True)
x,a,r,b=s.symbols('x a r b', real=True)
X,U,Y,B=s.symbols('X U Y B', real=True)
h,z,t,w=s.symbols('h z t w',real=True)
vs=[x,a,r,b]; ds=[X,U,Y,B]; point={x:0,a:0,r:1,b:0}
loc={str(q):q for q in [v,k,X,U,Y,B]}
jets=[s.sympify(z,locals=loc) for z in json.loads((OUT/'zero_n2_jets.json').read_text()).values()]
D=r**3-r*b*b+k*b**3
g=s.hessian(-s.log(D),[r,b])/4
G=s.diag(g,g); G0=G.subs(point); Gi0=G0.inv()
Christ=[[[s.factor(sum(Gi0[i,l]*(s.diff(G[l,j],vs[kk])+s.diff(G[l,kk],vs[j])-s.diff(G[j,kk],vs[l])).subs(point)/2 for l in range(4))) for kk in range(4)] for j in range(4)] for i in range(4)]
conn=s.Matrix([s.expand(sum(Christ[i][j][kk]*ds[j]*ds[kk] for j in range(4) for kk in range(4))) for i in range(4)])
H=s.hessian(jets[2],ds)
cov3=s.factor(6*jets[3]-3*(s.Matrix(ds).T*H*conn)[0])
ll=1+v*v; cc=(1-v*v)/ll; ss=2*v/ll
rotate={X:cc*h+ss*t,U:cc*z+ss*w,Y:-ss*h+cc*t,B:-ss*z+cc*w}
rot3=s.factor(cov3.subs(rotate,simultaneous=True))
rot2=s.factor(jets[2].subs(rotate,simultaneous=True))
print('G0=',G0,flush=True)
print('conn=',conn,flush=True)
print('rotated quadratic=',rot2,flush=True)
print('rotated covariant cubic=',rot3,flush=True)
rotP3=s.Poly(s.expand(rot3),h,z,t,w)
selected={str(mon):s.factor(coef) for mon,coef in rotP3.terms() if mon[1]>0}
print('terms with zero mode',selected,flush=True)
zero_dir={X:0,U:cc*z,Y:0,B:-ss*z}
raw4=s.factor(jets[4].subs(zero_dir,simultaneous=True))
j3=s.Matrix([s.diff(jets[3],q).subs(zero_dir,simultaneous=True) for q in ds])
massbasis=s.Matrix([[cc,ss,0],[0,0,ss],[-ss,cc,0],[0,0,cc]])
restricted=s.simplify(massbasis.T*H*massbasis)
force=s.simplify(massbasis.T*j3)
exchange=s.factor((force.T*restricted.inv()*force)[0]/2)
kappa=s.factor(raw4-exchange)
print('raw4=',raw4,flush=True)
print('massive force=',force,flush=True)
print('exchange=',exchange,flush=True)
print('kappa=',kappa,flush=True)
ans={'G0':str(G0),'connection_direction':str(conn),'quadratic_rotated':str(rot2),'covariant_cubic_rotated':str(rot3),'raw_quartic':str(raw4),'massive_force':str(force),'exchange':str(exchange),'effective_quartic':str(kappa),'zero_mode_terms':{q:str(a) for q,a in selected.items()}}
(OUT/'zero_n2_results.json').write_text(json.dumps(ans,indent=2))
