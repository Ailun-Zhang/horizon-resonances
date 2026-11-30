"""Reconstruct real charges, then differentiate the original cy_core potential."""
import sys
sys.dont_write_bytecode=True
import importlib.util,json
from pathlib import Path
import mpmath as mp
import sympy as sp
ROOT=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('core',ROOT.parents[1]/'calabi_yau'/'survey'/'cy_core.py')
core=importlib.util.module_from_spec(spec);spec.loader.exec_module(core)
b=sp.symbols('b',real=True);core.MODEL_DATA['normal']=(6,0,-2,6*b);model=core.Model('normal')
fn=sp.lambdify(model.args+(b,),[model.Vexpr,model.gradexpr,model.hessexpr],'mpmath',cse=True)
mp.mp.dps=85
g=mp.diag([mp.mpf(3)/4,mp.mpf(1)/2]*2);L=mp.cholesky(g);Li=L**-1
def family(a,theta,sign=1):
    u=(1+a)/(1-2*a);t=sign*mp.sqrt(3*u)/2;shape=(8*t*t-3)/(9*t)
    f=mp.exp(mp.j*theta)*mp.matrix([t,1]);k=(4*t*t-3)/(3*t);Z=-mp.j*k*mp.exp(3*mp.j*theta)/2
    charges=[mp.sqrt(8)*(Z.real+2*f[0].imag)/4,
        mp.sqrt(8)*(3*Z.imag-2*f[0].real)/4,mp.sqrt(8)*f[1].real,
        mp.sqrt(8)*(Z.imag+2*f[0].real)/4,
        mp.sqrt(8)*(mp.mpf(2)/3*f[0].imag-Z.real)/4,-mp.sqrt(8)*f[1].imag/2]
    A=2+mp.mpf(16)/3*a*(1+a);e=mp.mpf(4)/3*a*(1+7*a);beta=-12*a*(1+2*a)
    k0=-8*mp.sqrt(2)/3*a*mp.sqrt((1+a)*(1-2*a));c=mp.cos(2*theta);s=mp.sin(2*theta)
    T=mp.matrix([[A,k0,0],[k0,2+2*e+beta*c,-beta*s],[0,-beta*s,2-beta*c]])
    pred=sorted([mp.mpf(2),*mp.eigsy(T,eigvals_only=True)])
    V,d,H=fn(0,0,1,0,*charges,shape)
    h=list(mp.eigsy(Li*H*Li.T/(2*V),eigvals_only=True))
    normalized_gradient=mp.sqrt(abs((d.T*(g**-1)*d)[0]))/V
    # exact h=2 vector in (x1,x2,y1,y2): i exp(2 i theta) y
    v=mp.matrix([-mp.sin(2*theta),0,mp.cos(2*theta),0])
    eigenvector_residual=mp.norm(H*v/(2*V)-2*g*v)
    return dict(a=a,theta=theta,sign=sign,b=shape,charges=charges,V=V,
        h=h,c=[(mp.sqrt(1+4*x)-1)/2 if x>=0 else None for x in h],
        gradient_residual=normalized_gradient,spectrum_error=max(abs(h[i]-pred[i]) for i in range(4)),
        h2_eigenvector_residual=eigenvector_residual)
rows=[]
for a0 in ['-0.99999999999999999999','-0.9','-0.7','-0.65','-0.6','-0.500000001','-0.499999999','-0.3','-0.00000000000000000001','0.00000000000000000001','0.1','0.15','0.3','0.49999999999999999999']:
    for theta in [mp.mpf(0),mp.pi/7,mp.pi/4,mp.pi/2]:
        for sign in [1,-1]:rows.append(family(mp.mpf(a0),theta,sign))
summary={k:mp.nstr(max(row[k] for row in rows),10) for k in ['gradient_residual','spectrum_error','h2_eigenvector_residual']}
out={'dps':85,'count':len(rows),'summary':summary,'rows':core.serial(rows)}
(ROOT/'constructed_family_checks.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
print(json.dumps({'count':len(rows),**summary}))
