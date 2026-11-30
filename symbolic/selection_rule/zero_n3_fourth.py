"""All fast/null fourth tensor, exact n=3 arbitrary cubic/phase/null vector."""
import sympy as s,json
from pathlib import Path
from zero_exact import potential_jet
OUT=Path(__file__).resolve().parent
v,h,f,g=s.symbols('v h f g',real=True)
k0,k1,k2,k3=s.symbols('k0 k1 k2 k3',real=True)
x,a,b,r,y,z=s.symbols('x a b r y z',real=True)
ll=1+v*v; cc=(1-v*v)/ll; ss=2*v/ll; qsq=2*ll**3
C=k0*y**3+3*k1*y*y*z+3*k2*y*z*z+k3*z**3
ch=(v*(v*v+3),[1-v*v,0,0],1+3*v*v,[3*v*(1-v*v),0,0])
direction=[(1-v*v)*h,(1-v*v)*f,(1-v*v)*g,-2*v*h,-2*v*f,-2*v*g]
print('n3 fast/null raw fourth begins',flush=True)
raw=s.factor(potential_jet(C,[r,y,z],[x,a,b],ch,direction,4)[4]/ll**4)
AA=f*f+g*g; CC=C.subs({y:f,z:g}); grad=s.Matrix([s.diff(CC,f),s.diff(CC,g)]); BB=grad.dot(grad)
# These contractions follow from G=Hess(-log D)/4 and homogeneity.
Srad=-2*h*h-s.Rational(4,3)*AA
Sshape=-4*h*s.Matrix([f,g])-grad
connHconn=qsq*((9*ss*ss+3*cc*cc)*Srad**2+2*cc*cc*Sshape.dot(Sshape))/4
Krad=4*h**3+8*h*AA+4*CC
cov4=s.factor(24*raw-3*connHconn+9*qsq*h*(1-3*ss*ss)*Krad)
pred=81*qsq*h**4+24*qsq*cc**3*(AA**2/12-BB/16)
res=s.factor(cov4-pred)
print('covariant-fourth residual',res,flush=True)
(OUT/'zero_n3_fourth_results.json').write_text(json.dumps({'cov4_restricted':str(cov4),'prediction':str(pred),'residual':str(res),'mixed_fast_null_coefficient':'0' if res==0 else 'unresolved'},indent=2))
