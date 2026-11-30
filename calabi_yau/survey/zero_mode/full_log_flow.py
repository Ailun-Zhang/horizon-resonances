"""Solve FULL second-order Einstein/scalar equations in invariant bicubic sector.

This checks the near-horizon logarithmic center flow, not asymptotic infinity.
Coordinates x=(sqrt(2)*f,-sqrt(2)*f), y=(exp(Y),exp(Y)), b=sqrt(6)*exp(B).
Full scalar metric h=diag(exp(-2Y),3/4). s=-log(r/sqrt(6)).
"""
from pathlib import Path
import json
import numpy as np
from scipy.integrate import solve_bvp
from scipy.stats import linregress
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent

def potential(f,Y):
    e=np.exp(Y)
    V=1.5*((1-2*f*f)**2/e**3+4*f*f/e+3*e)
    Vf=1.5*(-8*f*(1-2*f*f)/e**3+8*f/e)
    Vy=1.5*(-3*(1-2*f*f)**2/e**3-4*f*f/e+3*e)
    return V,Vf,Vy

def ode(s,z):
    f,Y,B,wf,wY,beta=z
    V,Vf,VY=potential(f,Y); h=np.exp(-2*Y); speed=h*wf**2+.75*wY**2
    return np.vstack((wf,wY,beta,wf+2*wY*wf+Vf/(12*np.exp(2*B)*h),wY-4*h*wf**2/3+VY/(9*np.exp(2*B)),-beta-beta**2-speed))

def run(end=500.,tol=1e-9,nodes=1200):
    amp=.2; ystart=np.sqrt((2*amp**2+np.sqrt(4*amp**4+9*(1-2*amp**2)**2))/3)
    def boundary(za,zb):
        f,Y,B,wf,wY,beta=zb
        speed=np.exp(-2*Y)*wf**2+.75*wY**2;V=potential(f,Y)[0]
        speed_left=np.exp(-2*za[1])*za[3]**2+.75*za[4]**2
        return np.array([za[0]-amp,za[1]-np.log(ystart),wf+(2/3)*f**3,wY+(4/3)*f*wf,za[5]+speed_left,(1+beta)**2+speed-V/(6*np.exp(2*B))])
    grid=np.linspace(0,end,nodes)
    f=1/np.sqrt(amp**-2+4*grid/3);wf=-2*f**3/3
    Y=-2*f*f/3;wY=-4*f*wf/3;B=f**4/6;beta=2*f**3*wf/3
    initial=np.vstack([f,Y,B,wf,wY,beta])
    sol=solve_bvp(ode,boundary,grid,initial,tol=tol,max_nodes=20000,bc_tol=tol/10)
    s=np.linspace(0,end,2001);z=sol.sol(s);f,Y,B,wf,wY,beta=z
    V=potential(f,Y)[0];speed=np.exp(-2*Y)*wf**2+.75*wY**2
    constraint=(1+beta)**2+speed-V/(6*np.exp(2*B))
    invsq=f**-2
    fits={}
    for lo,hi in [(20,100),(100,300),(200,400)]:
        mask=(s>=lo)&(s<=hi)
        fit=linregress(s[mask],invsq[mask])
        fits[f'{lo}-{hi}']={'inverse_phi_squared_slope':fit.slope,'stderr':fit.stderr,'intercept':fit.intercept,'slope_theory':4/3,'relative_difference':fit.slope/(4/3)-1}
    drift=(-wf/f**3)
    out={'status':int(sol.status),'message':sol.message,'nodes':sol.x.size,'tol':tol,'s_end':end,'constraint_max_abs':float(np.max(np.abs(constraint))),'bvp_max_rms_residual':float(np.max(sol.rms_residuals)),'fits':fits,'drift_expected':2/3,'drift_s100':float(drift[np.argmin(abs(s-100))]),'drift_s300':float(drift[np.argmin(abs(s-300))]),'drift_s400':float(drift[np.argmin(abs(s-400))]),'note':'Full second-order equations solved in a symmetry-invariant scalar sector; finite s interval, no spatial infinity claim.'}
    np.savetxt(ROOT/f'near_horizon_{tol:.0e}.csv',np.column_stack([s,z.T,V,speed,constraint,2*s+np.log(speed)-np.log(6)]),delimiter=',',header='s,phi0,Y,log_b_over_Q,phi0_s,Y_s,beta,V,r2_times_minus_tidal,constraint,log_minus_tidal',comments='')
    return out,s,z,speed,constraint

if __name__=='__main__':
    outputs=[]
    for tol in [1e-8,1e-10]:
        out,s,z,speed,C=run(tol=tol);outputs.append(out);print(json.dumps(out,indent=2),flush=True)
    (ROOT/'near_horizon_results.json').write_text(json.dumps(outputs,indent=2),encoding='utf8')
    fig,ax=plt.subplots(1,3,figsize=(13,3.8))
    ax[0].plot(s,z[0]**-2,label='full second-order solution');ax[0].plot(s,25+4*s/3,'--',label='leading logarithmic law');ax[0].set(xlabel='s = -log(r/Q)',ylabel='1 / phi0^2');ax[0].legend(fontsize=7)
    ax[1].plot(s,-z[3]/z[0]**3);ax[1].axhline(2/3,color='k',ls='--');ax[1].set(xlabel='s',ylabel='-phi0_s / phi0^3',ylim=(.6,.8))
    ax[2].plot(s,2*s+np.log(speed)-np.log(6));ax[2].set(xlabel='s',ylabel='log(-R second derivative / R)')
    fig.tight_layout();fig.savefig(ROOT/'near_horizon.png',dpi=200)
