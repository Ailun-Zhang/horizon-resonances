"""EM-CS KK reduction: exact t^3 identity and arbitrary-lambda attractor scans.
Run: python emcs_scan.py
All output paths are relative to this script's own directory.
"""
import json, itertools, math, os
from pathlib import Path
os.environ.setdefault('MPLCONFIGDIR',str(Path(__file__).resolve().parent/'.mplconfig'))
import sympy as s
import numpy as np
import mpmath as mp
from scipy.optimize import minimize
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
x,y,q0,q1,p0,p1,L=s.symbols('x y q0 q1 p0 p1 L',real=True)
z=[x,y]
A=q0+x*q1+L*(3*x*x*p1-x**3*p0)
B=q1+L*(6*x*p1-3*x*x*p0)
V=(y**3*p0*p0+3*y*(p1-x*p0)**2+A*A/y**3+B*B/(3*y))/2
G=s.eye(2)*s.Rational(3,4)/y**2
Gi=G.inv()
C=[[[s.simplify(sum(Gi[i,l]*(s.diff(G[l,k],z[j])+s.diff(G[l,j],z[k])-s.diff(G[j,k],z[l])) for l in range(2))/2) for k in range(2)] for j in range(2)] for i in range(2)]
grad=s.Matrix([s.diff(V,a) for a in z]); Hess=s.hessian(V,z)
T=s.MutableDenseNDimArray.zeros(2,2,2); O=s.MutableDenseNDimArray.zeros(2,2,2)
for i,j,k in itertools.product(range(2),repeat=3):
 O[i,j,k]=s.diff(V,z[i],z[j],z[k]);T[i,j,k]=s.expand(O[i,j,k]-sum(C[l][j][k]*Hess[i,l]+C[l][i][j]*Hess[l,k]+C[l][i][k]*Hess[j,l] for l in range(2)))
args=[x,y,q0,q1,p0,p1,L]
f_np=s.lambdify(args,V,'numpy');g_np=s.lambdify(args,grad,'numpy')
f_mp=s.lambdify(args,V,'mpmath');g_mp=s.lambdify(args,grad,'mpmath');h_mp=s.lambdify(args,Hess,'mpmath')
t_mp=s.lambdify(args,list(T._array),'mpmath');o_mp=s.lambdify(args,list(O._array),'mpmath')
mp.mp.dps=80

def solve(charges,lam,seed=None):
 pars=[mp.mpf(str(a)) for a in [*charges,lam]]
 def fg(a,b):
  g=g_mp(a,b,*pars);return (g[0],g[1])
 candidates=[]
 if seed is not None:candidates.append(seed)
 candidates += [(0,1),(.3,1),(-.3,1),(1,2),(-1,2),(0,.3)]
 # Independent minimization supplies starts when Newton crosses a basin edge.
 for xx0,yy0 in list(candidates):
  try:
   def fun_np(a):
    xx,yy=float(a[0]),math.exp(float(a[1]));aa=(xx,yy,*map(float,pars))
    val=float(f_np(*aa));gg=np.asarray(g_np(*aa),dtype=float).ravel()
    return val,np.array([gg[0],yy*gg[1]])
   opt=minimize(fun_np,[float(xx0),math.log(float(yy0))],jac=True,method='L-BFGS-B',bounds=[(-100,100),(-8,8)],options={'ftol':1e-14,'gtol':1e-10,'maxiter':500})
   if opt.success:candidates.append((float(opt.x[0]),math.exp(float(opt.x[1]))))
  except (ValueError,OverflowError,TypeError):pass
 for sd in candidates:
  try:
   xx,yy=mp.findroot(fg,sd,tol=mp.mpf('1e-65'),maxsteps=100)
   if yy<=0:continue
   ah=(xx,yy,*pars);value=f_mp(*ah);hm=h_mp(*ah)*2*yy*yy/(3*value)
   ev,evects=mp.eigsy(hm)
   if min(ev)<-mp.mpf('1e-50'):continue
   gs=max(abs(v) for v in fg(xx,yy))
   if gs>mp.mpf('1e-50'):continue
   sc=2*yy/mp.sqrt(3)
   u=[sc*evects[i,0] for i in range(2)];w=[sc*evects[i,1] for i in range(2)]
   def contract(tt):
    return sum(tt[4*i+2*j+k]*w[i]*u[j]*u[k] for i,j,k in itertools.product(range(2),repeat=3))/(20*value)
   cs=[(mp.sqrt(1+4*a)-1)/2 for a in ev]
   tc,oc=contract(t_mp(*ah)),contract(o_mp(*ah))
   resonance=(abs(cs[0]-1)<mp.mpf('1e-45') and abs(cs[1]-2)<mp.mpf('1e-45'))
   return {'lambda':str(lam),'charges':list(charges),'x':mp.nstr(xx,55),'y':mp.nstr(yy,55),'V':mp.nstr(value,55),'h':[mp.nstr(a,55) for a in ev],'c':[mp.nstr(a,55) for a in cs],'continued_cov_fss':mp.nstr(abs(tc),55),'continued_ord_fss':mp.nstr(abs(oc),55),'Gamma_cov':mp.nstr(abs(tc),55) if resonance else None,'Gamma_ord':mp.nstr(abs(oc),55) if resonance else None,'resonance_12':resonance,'gradient_max':mp.nstr(gs,8),'min':True}
  except (ValueError,ZeroDivisionError,TypeError):pass
 return {'lambda':str(lam),'charges':list(charges),'failure':'No positive-y minimum from six starts; not a nonexistence proof.'}

def main():
 t=x+s.I*y;W=q0+q1*t-p0*t**3+3*p1*t**2;DW=q1-3*p0*t*t+6*p1*t+3*s.I*W/(2*y)
 check=s.simplify(s.expand_complex(V.subs(L,1)-(W*s.conjugate(W)+4*y*y*DW*s.conjugate(DW)/3)/(8*y**3)))
 assert check==0
 lines=['V_lambda=1 - V_special_geometry: '+str(check),'G='+str(G),'Christoffel='+str(C)]
 for charge in [(1,0,1,0),(1,0,0,1),(-1,0,0,1)]:
  at={q0:charge[0],q1:charge[1],p0:charge[2],p1:charge[3],x:0,y:1}
  hv=s.simplify(Gi*Hess/(2*V)).subs(at)
  lines+=['charges='+str(charge),'gradient='+str(grad.subs(at)),'H='+str(s.simplify(hv)),'cov T_yxx='+str(s.simplify(T[1,0,0].subs(at))),'cov T_xyy='+str(s.simplify(T[0,1,1].subs(at)))]
 (ROOT/'emcs_symbolic.txt').write_text('\n'.join(lines))
 allresults={}
 charge_sets={'generic_nonbps':(1,.7,.3,1),'generic_bps':(-1,.4,.2,1),'D0D6':(1,0,1,0),'D0D4_nonbps':(1,0,0,1)}
 for name,charges in charge_sets.items():
  rows=[];seed=None
  grid=sorted(set([0,.25,.5,.75,.9,.99,1,1.01,1.1,1.25,1.5,1.75,2]))
  for la in grid:
   r=solve(charges,la,seed)
   if 'x' in r:seed=[mp.mpf(r['x']),mp.mpf(r['y'])]
   rows.append(r)
   print(name,la,r.get('c',r.get('failure')),r.get('continued_cov_fss'),flush=True)
  allresults[name]=rows
 # Derivatives near supersymmetric CS coupling via central finite differences at 80 dps.
 for name,charges in list(charge_sets.items())[:2]:
  r0=solve(charges,1);sd=[mp.mpf(r0['x']),mp.mpf(r0['y'])]
  step=mp.mpf('1e-20');rm=solve(charges,mp.mpf(1)-step,sd);rp=solve(charges,mp.mpf(1)+step,sd)
  deriv={k:mp.nstr((mp.mpf(rp[k])-mp.mpf(rm[k]))/(2*step),30) for k in ['x','y','V']}
  deriv['c_right_derivative_sorted']=[mp.nstr((mp.mpf(rp['c'][j])-mp.mpf(r0['c'][j]))/step,30) for j in range(2)]
  deriv['c_left_derivative_sorted']=[mp.nstr((mp.mpf(r0['c'][j])-mp.mpf(rm['c'][j]))/step,30) for j in range(2)]
  if name=='generic_nonbps':deriv['abs_cov_fss_per_abs_delta_lambda']=mp.nstr(mp.mpf(rp['continued_cov_fss'])/step,30)
  else:deriv['caveat']='At lambda=1 the BPS eigenvalue is degenerate. Ordered eigenvectors and their continued cubic contraction are not uniquely defined there; no resonant Gamma exists (E2 is empty).'
  allresults[name+'_lambda1_derivatives']=deriv
 (ROOT/'emcs_scan.json').write_text(json.dumps(allresults,indent=2))
 fig,ax=plt.subplots(1,2,figsize=(10,4))
 for name,col in [('generic_nonbps','tab:blue'),('generic_bps','tab:orange')]:
  rows=[a for a in allresults[name] if 'c' in a]
  ls=[float(a['lambda']) for a in rows]
  label='non-BPS seed' if name=='generic_nonbps' else 'BPS seed'
  for j,style in [(0,'-'),(1,'--')]:ax[0].plot(ls,[float(a['c'][j]) for a in rows],style,color=col,label=label+' c'+str(j+1))
  # BPS lambda=1 has degenerate eigenvectors. Do not plot a basis-dependent
  # cubic contraction there or connect sorted modes through the crossing.
  if name=='generic_nonbps':ax[1].plot(ls,[float(a['continued_cov_fss']) for a in rows],'-o',color=col,label=label)
 ax[0].set(xlabel=r'$\lambda$',ylabel='Radial exponents c');ax[0].legend(fontsize=8)
 ax[1].set(xlabel=r'$\lambda$',ylabel=r'$|\nabla^3V(w,u,u)|/(20V)$, ordered modes');ax[1].legend(fontsize=8)
 for a in ax:a.axvline(1,color='k',lw=.8,alpha=.4);a.grid(alpha=.2)
 fig.tight_layout();fig.savefig(ROOT/'emcs_lambda_scan.png',dpi=180)
if __name__=='__main__':main()
