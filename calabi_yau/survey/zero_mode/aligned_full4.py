"""Four-scalar, asymmetrically sourced, asymptotically-flat aligned CY exterior.

Full radial second-order equations, classical bicubic D0-D4 charges (3,0,0,0,1,1).
Parent cy_core potential is cross-checked against the independent symmetric model.
"""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
from scipy.integrate import solve_bvp
from scipy.special import expit
from scipy.stats import linregress
from cy_core import Model
from full_log_flow import ode as reduced_ode
ROOT=Path(__file__).resolve().parent
M=Model('bicubic'); CH=[3,0,0,0,1,1]
C=np.array([[1,1,0,0],[1,1,0,0],[0,0,1,0],[0,0,0,1]],dtype=float)

def geom(z,w):
    y1,y2=z[2:]; ss=y1+y2; n=z.shape[1]
    g=np.empty((n,2,2));g[:,0,0]=.25*(1/y1**2+1/ss**2);g[:,1,1]=.25*(1/y2**2+1/ss**2);g[:,0,1]=g[:,1,0]=.25/ss**2
    dg=np.empty((n,2,2,2));dg[:]=(-.5/ss**3)[:,None,None,None]
    dg[:,0,0,0]-=.5/y1**3;dg[:,1,1,1]-=.5/y2**3
    gi=np.linalg.inv(g);wx=w[:2].T;wy=w[2:].T
    cx=np.einsum('nab,nbik,ni,nk->na',gi,dg,wx,wy)
    cy=.5*np.einsum('nab,nbik,ni,nk->na',gi,dg,wy,wy)-.5*np.einsum('nab,nbik,ni,nk->na',gi,dg,wx,wx)
    speed=np.einsum('ni,nij,nj->n',wx,g,wx)+np.einsum('ni,nij,nj->n',wy,g,wy)
    return gi,np.hstack([cx,cy]).T,speed

def ode(s,z):
    q=z[:4];B=z[4];w=z[5:9];beta=z[9]
    V,dV=M.vg(*q,*CH);dV=np.asarray(dV).reshape(4,-1)
    gi,conn,speed=geom(q,w)
    force=np.vstack([np.einsum('nij,nj->ni',gi,dV[:2].T).T,np.einsum('nij,nj->ni',gi,dV[2:].T).T])/(12*np.exp(2*B))
    return np.vstack([w,beta,w-conn+force,-beta-beta**2-speed])

def check_reduction():
    zz=np.array([[.18],[.05],[.2],[-.004],[.003],[-.07]])
    f,Y,B,wf,wY,beta=zz; q=np.vstack([np.sqrt(2)*f,-np.sqrt(2)*f,np.exp(Y),np.exp(Y)])
    w=np.vstack([np.sqrt(2)*wf,-np.sqrt(2)*wf,np.exp(Y)*wY,np.exp(Y)*wY])
    full=ode(np.array([0.]),np.vstack([q,B,w,beta]));red=reduced_ode(np.array([0.]),zz)
    expected=np.vstack([np.sqrt(2)*red[0],-np.sqrt(2)*red[0],np.exp(Y)*red[1],np.exp(Y)*red[1],red[2],np.sqrt(2)*red[3],-np.sqrt(2)*red[3],np.exp(Y)*(red[4]+wY*wY),np.exp(Y)*(red[4]+wY*wY),red[5]])
    return float(np.max(abs(full-expected)))

def run(inf=np.array([.30,-.24,1.10,1.08]),left=-14.,end=500.,tol=1e-9,initial=None):
    def boundary(za,zb):
        q=zb[:4];w=zb[5:9];B=zb[4];beta=zb[9]
        f=(q[0]-q[1])/(2*np.sqrt(2));fs=-2*f**3/3
        center=np.array([np.sqrt(2)*f,-np.sqrt(2)*f,1-2*f*f/3,1-2*f*f/3])
        drift=np.array([np.sqrt(2)*fs,-np.sqrt(2)*fs,-4*f*fs/3,-4*f*fs/3])
        V=M.vg(*q,*CH)[0];speed=geom(q[:,None],w[:,None])[2][0]
        return np.r_[za[:4]-za[5:9]-inf,-np.exp(za[4]+left)*za[9]-1,
                     w+C@(q-center)-drift,(1+beta)**2+speed-V/(6*np.exp(2*B))]
    grid=np.r_[np.linspace(left,12,750,endpoint=False),np.linspace(12,end,1300)]
    if initial is not None:
        guess=initial.sol(grid)
    else:
        sg=expit(grid);ff=(.2**-2+4*np.logaddexp(0,grid)/3)**-.5;wf=-2*ff**3*sg/3
        YY=np.log(1.1)*(1-sg)-2*ff*ff*sg/3
        wY=-np.log(1.1)*sg*(1-sg)-4*ff*wf*sg/3-2*ff*ff*sg*(1-sg)/3
        B=np.logaddexp(0,-grid)+ff**4*sg/6;beta=-expit(-grid)+2*ff**3*wf*sg/3+ff**4*sg*(1-sg)/6
        delta=inf-np.array([np.sqrt(2)*.2,-np.sqrt(2)*.2,1.1,1.1])
        q=np.vstack([np.sqrt(2)*ff,-np.sqrt(2)*ff,np.exp(YY),np.exp(YY)])+delta[:,None]*(1-sg)
        w=np.vstack([np.sqrt(2)*wf,-np.sqrt(2)*wf,np.exp(YY)*wY,np.exp(YY)*wY])-delta[:,None]*sg*(1-sg)
        guess=np.vstack([q,B,w,beta])
    sol=solve_bvp(ode,boundary,grid,guess,tol=tol,bc_tol=tol/10,max_nodes=40000)
    ss=np.r_[np.linspace(left,20,1400),np.linspace(20.25,end,1920)]
    zz=sol.sol(ss);q=zz[:4];B=zz[4];w=zz[5:9];beta=zz[9]
    V=M.vg(*q,*CH)[0];speed=geom(q,w)[2];con=(1+beta)**2+speed-V/(6*np.exp(2*B))
    f=(q[0]-q[1])/(2*np.sqrt(2));fs=(w[0]-w[1])/(2*np.sqrt(2))
    fits={}
    for lo,hi in [(20,100),(100,300),(200,400)]:
        mask=(ss>=lo)&(ss<=hi);fit=linregress(ss[mask],f[mask]**-2)
        fits[f'{lo}-{hi}']={'slope':float(fit.slope),'stderr':float(fit.stderr),'expected':4/3}
    out={'inf':inf.tolist(),'left':left,'end':end,'tol':tol,'status':int(sol.status),'message':sol.message,'nodes':len(sol.x),'constraint_max_abs':float(max(abs(con))),'rms_residual_max':float(max(sol.rms_residuals)),'boundary_max_abs':float(max(abs(boundary(sol.sol(left),sol.sol(end))))),'min_y':float(np.min(q[2:])),'M_over_Q':float(np.exp(sol.sol(left)[4])-np.exp(-left)),'at_s0':sol.sol(0).tolist(),'at_s10':sol.sol(10).tolist(),'at_s400':sol.sol(400).tolist(),'fits':fits,'f_s_over_minus_f3_at_s400':float(-np.interp(400,ss,fs)/np.interp(400,ss,f)**3),'note':'Finite-cutoff full 4-field classical extremal exterior, with leading center tail at right boundary.'}
    return sol,out,ss,zz,speed,con

if __name__=='__main__':
    out={'symmetric_rhs_check_max_error':check_reduction(),'runs':[]};print('RHS_CHECK',out['symmetric_rhs_check_max_error'],flush=True)
    sol,o,ss,zz,speed,con=run();out['runs'].append(o);print(json.dumps(o,indent=2),flush=True)
    np.savetxt(ROOT/'aligned_full4_profile.csv',np.column_stack([ss,zz.T,speed,con,np.log(speed)+2*ss-np.log(6)]),delimiter=',',header='s,x1,x2,y1,y2,B,x1_s,x2_s,y1_s,y2_s,beta,r2_minus_tidal,constraint,log_minus_tidal',comments='')
    base=np.array([.30,-.24,1.10,1.08]);d=.0001;cols=[]
    for i in range(4):
        inf=base.copy();inf[i]+=d
        so,oo,*_=run(inf=inf,initial=sol);out['runs'].append(oo);print('PERTURB',i,oo['status'],oo['constraint_max_abs'],flush=True)
        cols.append((so.sol(0)[:4]-sol.sol(0)[:4])/d)
    J=np.array(cols).T;out['map_inf_to_s0']={'step':d,'jacobian':J.tolist(),'singular_values':np.linalg.svd(J,compute_uv=False).tolist(),'determinant':float(np.linalg.det(J)),'interpretation':'Finite-difference local rank of the 4-parameter family of complete exterior solutions; not a global injectivity theorem.'}
    (ROOT/'aligned_full4_results.json').write_text(json.dumps(out,indent=2),encoding='utf8')
    print(json.dumps(out['map_inf_to_s0'],indent=2),flush=True)
