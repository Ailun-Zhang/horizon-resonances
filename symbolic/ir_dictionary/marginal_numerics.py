"""Full two-field exterior and thermal BVP for a quartically lifted attractor.

Units Q=G4=1. W=1+kappa*phi**4/2+chi**2/2, V=W**2+|grad W|**2.
The thermal solve uses the complete compact radial equations, including the
metric constraint as a horizon boundary condition. x=log(u/k), k=exp(-L).
No near-horizon truncation of the potential is used in the BVP.
"""
from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_bvp, solve_ivp
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parent
KAPPA = 1.0
SOURCE = np.array([0.5, 0.15])

def potential(fields):
    p, c = fields
    w = 1 + KAPPA*p**4/2 + c*c/2
    wx, wy = 2*KAPPA*p**3, c
    v = w*w + wx*wx + wy*wy
    vx = 2*w*wx + 24*KAPPA*KAPPA*p**5
    vy = 2*c*(w+1)
    hxx = 2*wx*wx + 12*KAPPA*w*p*p + 120*KAPPA*KAPPA*p**4
    hxy = 2*wx*c
    hyy = 2*(w+1) + 2*c*c
    return v, np.array([vx,vy]), np.array([[hxx,hxy],[hxy,hyy]])

def ode(x, Y):
    fields, ps, g, h = Y[:2],Y[2:4],Y[4],Y[5]
    _, grad, _ = potential(fields)
    em = np.exp(-2*x)
    return np.vstack((ps,(grad/(2*g*g)-(1+em)*ps)/(-np.expm1(-2*x)),h,h-g*np.sum(ps*ps,axis=0)))

def horizon_data(Y, eps):
    # Recover endpoint values by a second-order backward Taylor expansion.
    fields, ps, g, h = Y[:2],Y[2:4],Y[4],Y[5]
    _, grad, Hess = potential(fields)
    p0 = grad/(4*g*g)
    p1 = p0/2 + Hess@p0/(8*g*g)-grad*h/(4*g**3)
    h1 = h-g*np.dot(p0,p0)
    return fields-eps*ps+eps*eps*p1/2, g-eps*h+eps*eps*h1/2

def boundary(eps):
    def bc(a,b):
        ph, gh = horizon_data(a,eps)
        vh, grad, Hess = potential(ph)
        p0 = grad/(4*gh*gh)
        h0 = (gh*gh-vh)/(2*gh)
        p1 = p0/2 + Hess@p0/(8*gh*gh)-grad*h0/(4*gh**3)
        h1 = h0-gh*np.dot(p0,p0)
        return np.r_[a[2:4]-p0-eps*p1,a[5]-h0-eps*h1,b[:2]-SOURCE,b[4]-1]
    return bc

def initial(x,L):
    u = np.exp(x-L)
    p = 1/np.sqrt(SOURCE[0]**-2+4*KAPPA*(L-x))
    c = SOURCE[1]*u
    ps = 2*KAPPA*p**3
    cs = c
    delta = KAPPA*p**4/2
    g = 1+delta-u*KAPPA*SOURCE[0]**4/2 + SOURCE[1]**2*u*(1-u)/2
    h = 4*KAPPA*KAPPA*p**6-u*KAPPA*SOURCE[0]**4/2 + SOURCE[1]**2*u*(1-2*u)/2
    return np.vstack((p,c,ps,cs,g,h))

def solve_thermal(L,tol=2e-9,eps=1e-6,previous=None):
    x = np.unique(np.r_[np.geomspace(eps,min(1,L),100),np.linspace(min(1,L),L,max(300,int(L*12)))])
    guess = initial(x,L)
    if previous is not None and previous[0]==L:
        guess = previous[1].sol(x)
    sol = solve_bvp(ode,boundary(eps),x,guess,tol=tol,bc_tol=tol/20,max_nodes=50000)
    if not sol.success:
        raise RuntimeError((L,sol.message,sol.rms_residuals.max()))
    ph,gh=horizon_data(sol.y[:,0],eps)
    k=np.exp(-L)
    entropy_over_pi=(1+k)/(1-k)*gh*gh
    theta=k*np.sqrt(1-k*k)/(1+k)**2/(gh*gh)
    logtemp=-np.log(theta)
    xx=np.linspace(eps,L,10001)
    yy=sol.sol(xx)
    v,_,_=potential(yy[:2])
    constraint=yy[4]**2-2*yy[4]*yy[5]+(1-np.exp(-2*xx))*(yy[5]**2+yy[4]**2*np.sum(yy[2:4]**2,axis=0))-v
    row={"L_minus_log_k":L,"theta_2piT":theta,"horizon_phi":ph[0],"horizon_chi":ph[1],"entropy_over_pi_minus_one":entropy_over_pi-1,"leading_entropy_ratio":16*KAPPA*(entropy_over_pi-1)*logtemp**2,"leading_phi_ratio":np.sqrt(4*KAPPA*logtemp)*ph[0],"local_area_ratio":(entropy_over_pi-1)/(KAPPA*ph[0]**4),"constraint_max_abs":float(np.max(np.abs(constraint))),"ode_max_rms_residual":float(sol.rms_residuals.max()),"boundary_max_abs":float(np.max(np.abs(boundary(eps)(sol.y[:,0],sol.y[:,-1])))),"nodes":sol.x.size,"tol":tol,"eps":eps}
    return row,sol

def extremal():
    # Exact scalar trajectory (implicit algebraic/exponential relation), and
    # H=Q/R obeying H_s=1/w-H, H(0)=0 (s=0 is spatial infinity).
    p0,c0=SOURCE
    def fields(s):
        def c_of_p(p): return c0*np.exp((p0**-2-p**-2)/(4*KAPPA))
        def f(p): return (p**-2-p0**-2)/(4*KAPPA)+(p0*p0-p*p)/8+(c0*c0-c_of_p(p)**2)/4-s
        p=brentq(f,1e-8,p0,xtol=2e-15)
        return p,c_of_p(p)
    def ode_h(s,h):
        p,c=fields(s)
        return [1/(1+KAPPA*p**4/2+c*c/2)-h[0]]
    sol=solve_ivp(ode_h,[0,400],[0.0],rtol=2e-12,atol=2e-14,dense_output=True,max_step=.25)
    rows=[]
    for s in [.1,1,5,10,20,40,80,160,320]:
        p,c=fields(s)
        radius=1/sol.sol(s)[0]
        rows.append({"s_minus_log_z":s,"phi":p,"chi":c,"r":radius*np.exp(-s),"R":radius,"phi_ratio":np.sqrt(4*KAPPA*s)*p,"area_ratio":16*KAPPA*(radius*radius-1)*s*s})
    return rows

def main():
    rows=[]
    saved={}
    for L in [10,20,40,80,160,320]:
        row,sol=solve_thermal(L)
        print(json.dumps(row),flush=True)
        rows.append(row)
        saved[L]=sol
    refinement=[]
    for L in [40,160,320]:
        row,sol=solve_thermal(L,tol=2e-10,eps=2e-5,previous=(L,saved[L]))
        old=next(r for r in rows if r["L_minus_log_k"]==L)
        row["relative_entropy_shift"]=abs(row["entropy_over_pi_minus_one"]-old["entropy_over_pi_minus_one"])/abs(row["entropy_over_pi_minus_one"])
        refinement.append(row)
        print("REFINEMENT",json.dumps(row),flush=True)
    result={"model":"Q=G4=kappa=1; W=1+phi^4/2+chi^2/2; V=W^2+|grad W|^2","fixed_sources":SOURCE.tolist(),"thermal":rows,"refinement":refinement,"extremal":extremal()}
    (ROOT/'marginal_numerics.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print("Saved marginal_numerics.json",flush=True)

if __name__=='__main__': main()
