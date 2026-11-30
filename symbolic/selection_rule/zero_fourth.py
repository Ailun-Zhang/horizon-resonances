"""Symmetrized covariant fourth derivative via geodesic Taylor series."""
import sympy as s, json
from pathlib import Path
OUT=Path(__file__).resolve().parent
v,k=s.symbols('v k',real=True)
x,a,r,b=s.symbols('x a r b',real=True)
X,U,Y,B=s.symbols('X U Y B',real=True)
h,z=s.symbols('h z',real=True)
coords=[x,a,r,b]; ds=s.Matrix([X,U,Y,B]); p={x:0,a:0,r:1,b:0}
jets=[s.sympify(q,locals={str(t):t for t in [v,k,X,U,Y,B]}) for q in json.loads((OUT/'zero_n2_jets.json').read_text()).values()]
dd=r**3-r*b*b+k*b**3
gg=s.hessian(-s.log(dd),[r,b])/4; met=s.diag(gg,gg)
iv=met.subs(p).inv()
gm=[[[s.diff(met[i,j],coords[k]).subs(p) for k in range(4)] for j in range(4)] for i in range(4)]
gmm=[[[[s.diff(met[i,j],coords[k],coords[l]).subs(p) for l in range(4)] for k in range(4)] for j in range(4)] for i in range(4)]
Ch=[[[s.factor(sum(iv[i,ll]*(gm[ll][j][kk]+gm[ll][kk][j]-gm[j][kk][ll])/2 for ll in range(4))) for kk in range(4)] for j in range(4)] for i in range(4)]
def chder(i,j,kk,m):
    return s.factor(sum((-sum(iv[i,p1]*gm[p1][p2][m]*iv[p2,ll] for p1 in range(4) for p2 in range(4))*(gm[ll][j][kk]+gm[ll][kk][j]-gm[j][kk][ll])+iv[i,ll]*(gmm[ll][j][kk][m]+gmm[ll][kk][j][m]-gmm[j][kk][ll][m]))/2 for ll in range(4)))
conn=s.Matrix([s.expand(sum(Ch[i][j][kk]*ds[j]*ds[kk] for j in range(4) for kk in range(4))) for i in range(4)])
acc=-conn
jerk=s.Matrix([s.expand(-sum(chder(i,j,kk,m)*ds[j]*ds[kk]*ds[m] for j in range(4) for kk in range(4) for m in range(4))+2*sum(Ch[i][j][kk]*ds[j]*conn[kk] for j in range(4) for kk in range(4))) for i in range(4)])
hh=s.hessian(jets[2],ds)
cov4=s.expand(24*jets[4]+12*sum(s.diff(jets[3],ds[i])*acc[i] for i in range(4))+3*(acc.T*hh*acc)[0]+4*sum(s.diff(jets[2],ds[i])*jerk[i] for i in range(4)))
cc=(1-v*v)/(1+v*v); ss=2*v/(1+v*v)
ans=s.factor(cov4.subs({X:cc*h,U:cc*z,Y:-ss*h,B:-ss*z},simultaneous=True))
poly=s.Poly(ans,h,z)
cross=s.factor(poly.coeff_monomial(h*h*z*z)/6)
pure=s.factor(poly.coeff_monomial(z**4)/24)
print('sym_cov4 on E2+E0 =',ans,flush=True)
print('sym_cov4(E2,E2,E0,E0) =',cross,flush=True)
print('pure_zero/24 =',pure,flush=True)
(OUT/'zero_fourth_results.json').write_text(json.dumps({'cov4_restricted':str(ans),'T4_E2_E2_E0_E0_coordinate_basis':str(cross),'quartic_pure_zero':str(pure),'jerk':str(jerk)},indent=2))

# Ordered covariant fourth derivatives need not equal their symmetrization.
def ch(u,w):
    return s.Matrix([sum(Ch[i][j][kk]*u[j]*w[kk] for j in range(4) for kk in range(4)) for i in range(4)])
def dch(l,u,w):
    return s.Matrix([sum(chder(i,j,kk,m)*u[j]*w[kk]*l[m] for j in range(4) for kk in range(4) for m in range(4)) for i in range(4)])
def p2(u,w): return (u.T*hh*w)[0]
P3=[[[s.diff(jets[3],ds[i],ds[j],ds[kk]) for kk in range(4)] for j in range(4)] for i in range(4)]
def p3(u,w,z): return sum(P3[i][j][kk]*u[i]*w[j]*z[kk] for i in range(4) for j in range(4) for kk in range(4))
def deriv(poly,direction): return s.expand(sum(s.diff(poly,ds[i])*direction[i] for i in range(4)))
ee=s.Matrix([cc,0,-ss,0]); zz=s.Matrix([0,cc,0,-ss])
def ordered(l,i,j,kk):
    p4=deriv(deriv(deriv(deriv(jets[4],l),i),j),kk)
    val=p4-p2(dch(l,i,j),kk)-p2(dch(l,i,kk),j)-p2(dch(l,j,kk),i)
    val-=p3(ch(i,j),l,kk)+p3(ch(i,kk),l,j)+p3(ch(j,kk),l,i)
    val+=p2(l,-dch(i,j,kk)+ch(ch(i,j),kk)+ch(ch(i,kk),j))
    return s.factor(val)
orderedval=ordered(ee,zz,zz,ee)
print('ordered nabla_e nabla_z nabla_z dV_e=',orderedval,flush=True)
rec=json.loads((OUT/'zero_fourth_results.json').read_text())
rec['ordered_nabla_e_nabla_z_nabla_z_dV_e']=str(orderedval)
(tt,ww)=s.symbols('tt ww',real=True)
fullrot=s.Poly(s.expand(cov4.subs({X:cc*h+ss*tt,U:cc*z+ss*ww,Y:-ss*h+cc*tt,B:-ss*z+cc*ww},simultaneous=True)),h,z,tt,ww)
quartic_channels={}
for mon in [(0,4,0,0),(0,2,2,0),(0,2,1,1),(0,2,0,2),(2,2,0,0),(1,1,2,0),(1,1,1,1),(1,1,0,2)]:
    quartic_channels[str(mon)]=str(s.factor(fullrot.coeff_monomial(mon)))
rec['cov4_polynomial_selected_channels']=quartic_channels
print('selected cov4 polynomial coefficients=',quartic_channels,flush=True)
(OUT/'zero_fourth_results.json').write_text(json.dumps(rec,indent=2))
