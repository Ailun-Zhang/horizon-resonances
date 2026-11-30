"""Complete extremal bicubic exterior in a symmetry-invariant two-field sector.

Imports exact full equations from full_log_flow. Infinity at s=-infinity and
horizon at s=+infinity are approximated by controlled asymptotic conditions.
Boundary f_inf=0.2, Y_inf=log(1.1); solve to s=500. Original failed trials retained.
"""
from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_bvp
from scipy.special import expit
from scipy.stats import linregress
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from full_log_flow import ode,potential
ROOT=Path(__file__).resolve().parent

def run(left=-14.,end=500.,tol=1e-9,f_inf=.2,Y_inf=np.log(1.1)):
    def boundary(za,zb):
        f,Y,B,wf,wY,beta=zb
        speed=np.exp(-2*Y)*wf**2+.75*wY**2;V=potential(f,Y)[0]
        return np.array([za[0]-za[3]-f_inf,za[1]-za[4]-Y_inf,
                         -np.exp(za[2]+left)*za[5]-1,
                         wf+(2/3)*f**3,wY+(4/3)*f*wf,
                         (1+beta)**2+speed-V/(6*np.exp(2*B))])
    grid=np.r_[np.linspace(left,10,700,endpoint=False),np.linspace(10,end,1500)]
    sg=expit(grid);h=np.logaddexp(0,grid)
    f=(f_inf**-2+4*h/3)**-.5;wf=-2*f**3*sg/3
    Y=Y_inf*(1-sg)-2*f*f*sg/3
    wY=-Y_inf*sg*(1-sg)-4*f*wf*sg/3-2*f*f*sg*(1-sg)/3
    B=np.logaddexp(0,-grid)+f**4*sg/6
    beta=-expit(-grid)+(2/3)*f**3*wf*sg+f**4*sg*(1-sg)/6
    sol=solve_bvp(ode,boundary,grid,np.vstack([f,Y,B,wf,wY,beta]),tol=tol,bc_tol=tol/10,max_nodes=35000)
    ss=np.r_[np.linspace(left,15,1201),np.linspace(15.25,end,1940)]
    z=sol.sol(ss);f,Y,B,wf,wY,beta=z
    V=potential(f,Y)[0];speed=np.exp(-2*Y)*wf**2+.75*wY**2
    C=(1+beta)**2+speed-V/(6*np.exp(2*B))
    # Division by near-zero RHS at asymptotic infinity exaggerates roundoff; retain both.
    Cnorm=np.abs(C)/np.maximum(1e-12,V/(6*np.exp(2*B)))
    fits={}
    for lo,hi in [(20,100),(100,300),(200,400)]:
        mask=(ss>=lo)&(ss<=hi);fit=linregress(ss[mask],f[mask]**-2)
        fits[f'{lo}-{hi}']={'slope':float(fit.slope),'stderr':float(fit.stderr),'intercept':float(fit.intercept),'expected':4/3}
    zleft=sol.sol(left);zright=sol.sol(end)
    # M/Q is lim (b-r)/Q; U=log(r/b), and b' infinity normalized to one.
    M_over_Q=np.exp(zleft[2])+(-np.exp(-left))
    out={'status':int(sol.status),'message':sol.message,'left':left,'right':end,'tol':tol,
         'node_count':len(sol.x),'max_rms_residual':float(max(sol.rms_residuals)),
         'max_abs_constraint':float(max(abs(C))),'max_scaled_constraint':float(max(Cnorm)),
         'f_inf':f_inf,'Y_inf':Y_inf,'left_solution':zleft.tolist(),'right_solution':zright.tolist(),
         'M_over_Q_finite_radius':float(M_over_Q),'fits':fits,
         'max_endpoint_boundary_residual':float(max(abs(boundary(zleft,zright)))),
         'full_exterior_note':'Asymptotically flat static extremal exterior in invariant sector; finite-endpoint conditions impose leading 1/r expansion at infinity and leading center law at horizon. Constraint and tolerance/cutoff comparisons quantify accuracy.'}
    suffix=f'L{int(-left)}_{tol:.0e}'
    np.savetxt(ROOT/f'aligned_exterior_{suffix}.csv',np.column_stack([ss,z.T,V,speed,C,np.log(speed)+2*ss-np.log(6)]),delimiter=',',header='s,phi0,Y,log_b_over_Q,phi0_s,Y_s,beta,V,r2_times_minus_tidal,constraint,log_minus_tidal',comments='')
    return out,ss,z,speed,C

if __name__=='__main__':
    outs=[]
    for left,tol in [(-12.,1e-8),(-14.,1e-10),(-16.,1e-10)]:
        o,s,z,speed,C=run(left=left,tol=tol);outs.append(o);print(json.dumps(o,indent=2),flush=True)
        (ROOT/'aligned_exterior_results.json').write_text(json.dumps(outs,indent=2),encoding='utf8')
    fig,ax=plt.subplots(1,3,figsize=(13,3.8))
    ax[0].plot(s,z[0],label='zero-mode amplitude');ax[0].plot(s,np.exp(z[1]),label='y / y_attractor');ax[0].set(xlabel='s=-log(r/Q)',xlim=(-16,30));ax[0].legend(fontsize=8)
    ax[1].plot(s,z[0]**-2);ax[1].set(xlabel='s',ylabel='1 / phi0^2')
    ax[2].plot(s,np.log(speed)+2*s-np.log(6));ax[2].set(xlabel='s',ylabel='log(-R second derivative / R)')
    fig.tight_layout();fig.savefig(ROOT/'aligned_exterior.png',dpi=200)
