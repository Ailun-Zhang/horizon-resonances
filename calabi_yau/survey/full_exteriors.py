"""Full four-scalar extremal exteriors by a two-end boundary value solve.

s=-log(r/Q), w=log(b/Q), Q²=Vstar; a²b²=r².
w_ss=1+w_s-exp(-2w)V/Q²
phi_ss=phi_s-Gamma phi_s phi_s + exp(-2w)G^-1 dV/(2Q²).
Constraint: (1+w_s)^2+G phi_s²=exp(-2w)V/Q².
The infinity boundary sets b'->1 and generic moduli; horizon Robin data select
the decaying scalar subspace. Endpoint/mesh variations quantify truncation.
"""
from cy_core import *
from scipy.integrate import solve_bvp
from scipy.stats import linregress
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sys

def run(name):
    outdir=ROOT/'flows';outdir.mkdir(exist_ok=True)
    raw=json.loads((ROOT/'data'/f'{name}_certified.json').read_text())['accepted']
    idx=0 if name=='bicubic' else 20
    rec=next(r for r in raw if r['charge_index']==idx and r['branch']=='unaligned' and r['minimum']=='strict')
    zstar=np.array(list(map(float,rec['point'])));ch=list(map(float,rec['charges']));Vstar=float(rec['V'])
    cs=np.array(list(map(float,rec['c'])));E=np.array(rec['eigenvectors'],dtype=float).T
    m=Model(name);Gstar,Cstar=m.ode_geometry(zstar);E_inv=E.T@Gstar
    # Four nonzero independent asymptotic amplitudes; linear profiles only seed BVP.
    amplitudes=np.array([.025,-.012,.018,.009])
    phi_inf=zstar+E@amplitudes
    C=E@np.diag(cs)@E_inv
    def fun(s,yy):
        out=np.zeros_like(yy);out[:5]=yy[5:]
        for k in range(len(s)):
            w=yy[0,k];phi=yy[1:5,k];beta=yy[5,k];vel=yy[6:10,k]
            v,d=m.vg(*phi,*ch);d=np.ravel(d)
            G,Gam=m.ode_geometry(phi);e=np.exp(-2*w)/Vstar
            out[5,k]=1+beta-e*v
            out[6:10,k]=vel-np.einsum('ijk,j,k->i',Gam,vel,vel)+e*np.linalg.solve(G,d)/2
        return out
    def bc(ya,yb):
        G,_=m.ode_geometry(yb[1:5]);v=m.vg(*yb[1:5],*ch)[0]
        constraint=(1+yb[5])**2+yb[6:10]@G@yb[6:10]-np.exp(-2*yb[0])*v/Vstar
        return np.r_[-np.exp(ya[0]+left)*ya[5]-1,ya[1:5]-ya[6:10]-phi_inf,
                     yb[6:10]+C@(yb[1:5]-zstar),constraint]
    summaries=[];previous=None;solutions=[]
    for left,right,tol in [(-12.,35.,2e-8),(-16.,50.,2e-9),(-18.,65.,3e-10)]:
        grid=np.linspace(left,right,800)
        w=np.logaddexp(0,-grid);beta=-1/(1+np.exp(grid))
        f=(1+np.exp(grid))[None,:]**(-cs[:,None])
        amp=amplitudes[:,None]*f
        phi=zstar[:,None]+E@amp
        vel=E@(-cs[:,None]*amp*(1/(1+np.exp(-grid)))[None,:])
        guess=np.vstack([w,phi,beta,vel])
        if previous is not None:
            mask=(grid>=previous.x[0])&(grid<=previous.x[-1]);guess[:,mask]=previous.sol(grid[mask])
        sol=solve_bvp(fun,bc,grid,guess,tol=tol,max_nodes=20000,verbose=0)
        print(name,'BVP',left,right,'success',sol.success,'status',sol.status,'nodes',len(sol.x),'residual',max(sol.rms_residuals),flush=True)
        if not sol.success:
            summaries.append(dict(left=left,right=right,tol=tol,success=False,message=sol.message,nodes=len(sol.x)));continue
        previous=sol;solutions.append(sol)
        sample=np.linspace(left,right,2400);yy=sol.sol(sample);dy=sol.sol(sample,1);rhs=fun(sample,yy)
        cons=[];tidal=[];volumes=[];gmins=[]
        for k,s in enumerate(sample):
            phi=yy[1:5,k];vel=yy[6:10,k];G,_=m.ode_geometry(phi);v=m.vg(*phi,*ch)[0]
            kinetic=vel@G@vel
            cons.append(((1+yy[5,k])**2+kinetic-np.exp(-2*yy[0,k])*v/Vstar)/(1+np.exp(-2*yy[0,k])*v/Vstar))
            tidal.append(-np.exp(2*s)*kinetic) # Q² b''/b
            vol,g,_=m.geometry(phi);volumes.append(vol);gmins.append(np.linalg.eigvalsh(g)[0])
        mode=E_inv@(yy[1:5]-zstar[:,None]);fitmask=(sample>18)&(sample<min(right-8,40))
        fit=linregress(-sample[fitmask],np.log(abs(mode[0,fitmask])))
        tidalfit=linregress(-sample[fitmask],np.log(-np.array(tidal)[fitmask]))
        # Ordinary coordinate sup-norm; solver.rms_residuals separately normalizes defects.
        diff=dy-rhs;defect=max(np.max(abs(diff[:6])),np.max(abs(diff[6:10])))
        recout=dict(left=left,right=right,tol=tol,success=True,nodes=len(sol.x),solver_max_relative_residual=float(max(sol.rms_residuals)),dense_absolute_equation_defect=float(defect),constraint_max=float(max(abs(np.array(cons)))),infinity_moduli=(yy[1:5,0]-yy[6:10,0]).tolist(),minimum_y=float(np.min(yy[3:5])),minimum_volume=float(min(volumes)),minimum_metric_eigenvalue=float(min(gmins)),mass_over_Q=float(np.exp(yy[0,0])+np.exp(-sample[0])*yy[5,0]*np.exp(yy[0,0]+sample[0])),slow_fit_c=float(fit.slope),slow_fit_stderr=float(fit.stderr),slow_fit_window=[18,min(right-8,40)],predicted_slow_c=float(cs[0]),tidal_fit_power=float(tidalfit.slope),tidal_fit_stderr=float(tidalfit.stderr),predicted_tidal_power=float(2*cs[0]-2),nonzero_mode_amplitude_estimates=(mode[:,np.argmin(abs(sample-20))]*np.exp(cs*20)).tolist())
        recout['raw_rescaled_mode_projections_at_s20']=recout.pop('nonzero_mode_amplitude_estimates')
        recout['projection_warning']='Only the slowest projection isolates a homogeneous amplitude. Faster projections include nonlinear forcing and must not be read as stable-mode amplitudes.'
        recout['mass_endpoint_warning']='Cancellation-sensitive endpoint estimate; use fit_diagnostics.json asymptotic fit for the reported mass.'
        summaries.append(recout)
        data=np.column_stack([sample,np.exp(-sample),yy.T,mode.T,tidal,cons,volumes])
        np.savetxt(outdir/f'{name}_flow_{int(right)}.csv',data,delimiter=',',header='s,r_over_Q,w,x1,x2,y1,y2,w_s,x1_s,x2_s,y1_s,y2_s,mode0,mode1,mode2,mode3,Q2_bpp_over_b,constraint_relative,volume',comments='')
    if not solutions:dump(outdir/f'{name}_exteriors.json',dict(results=summaries));return
    final=solutions[-1];grid=np.linspace(-16,min(final.x[-1],50),2200);yy=final.sol(grid);mode=E_inv@(yy[1:5]-zstar[:,None])
    tidal=[]
    for k,s in enumerate(grid):
        G,_=m.ode_geometry(yy[1:5,k]);tidal.append(np.exp(2*s)*yy[6:10,k]@G@yy[6:10,k])
    fig,ax=plt.subplots(1,3,figsize=(14,4))
    for i in range(4):ax[0].plot(grid,yy[i+1],label=['x1','x2','y1','y2'][i])
    ax[0].set(xlabel='s = -log(r/Q)',ylabel='Scalar coordinates',title=name+' complete exterior');ax[0].legend()
    for i in range(4):ax[1].semilogy(grid,abs(mode[i]),label=f'c={cs[i]:.6f}')
    ax[1].set(xlabel='s',ylabel='|G-star mode projection|',title='Modes (nonlinear mixing at small amplitudes)');ax[1].legend()
    ax[2].semilogy(grid,tidal);ax[2].set(xlabel='s',ylabel='-Q² b\'\'/b',title='Parallelly propagated tidal growth')
    fig.tight_layout();fig.savefig(outdir/f'{name}_exterior.png',dpi=170);plt.close(fig)
    # Differential map from four local horizon mode amplitudes to infinity at zero
    # amplitude is E (each exact RN linear profile has unit infinity limit).
    # Its full rank persists by continuous dependence for sufficiently small data.
    dump(outdir/f'{name}_exteriors.json',dict(model=name,charge_index=idx,charges=ch,attractor=zstar,c=cs,Vstar=Vstar,amplitudes_at_infinity_linear=amplitudes,infinity_moduli=phi_inf,results=summaries,linear_map_rank=int(np.linalg.matrix_rank(E)),linear_map_singular_values=np.linalg.svd(E,compute_uv=False).tolist(),large_volume_dilation=10 if name=='bicubic' else 6))

if __name__=='__main__':run(sys.argv[1])
