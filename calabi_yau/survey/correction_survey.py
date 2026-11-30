"""Continue genuine CY representatives with the prescribed i epsilon correction.
Moderate volume means CLASSICAL attractor D=10,30,100 before correction.
No instantons or higher-derivative spacetime terms included.
"""
from cy_core import *
import sys

def run(name):
    mp.mp.dps=70
    classical=Model(name);corrected=Model(name,True)
    chi=-162 if name=='bicubic' else -540
    eps=mp.mpf(chi)*mp.zeta(3)/(16*mp.pi**3)
    rows=json.loads((ROOT/'data'/f'{name}_certified.json').read_text())['accepted']
    idx=0 if name=='bicubic' else 20
    seed=next(r for r in rows if r['charge_index']==idx and r['branch']=='unaligned' and r['minimum']=='strict')
    D0=classical.geometry([0,0,mp.mpf(1),mp.mpf(1)],high=True)[0]
    cases=[('aligned_D0D4',[mp.mpf(0),mp.mpf(0),mp.mpf(1),mp.mpf(1)],[D0,0,0,0,1,1],D0),
           ('unaligned',list(map(mp.mpf,seed['point'])),list(map(mp.mpf,seed['charges'])),mp.mpf(seed['volume']))]
    # A stable non-D0D4 aligned degree18 family and a generic stable bicubic phase.
    phase=mp.mpf(2) if name=='degree18' else mp.mpf(1)/4
    yp=[mp.mpf(1),mp.mpf(2)]
    dp=classical.geometry([0,0,*yp],high=True)[0]
    da=sp.lambdify(classical.coords[2:],[sp.diff(classical.Dexpr,t) for t in classical.coords[2:]],'mpmath')(*yp)
    ee=(1+3*phase**2)/(1-phase**2);cc=phase*(3+phase**2)/(1-phase**2)
    cases.append(('aligned_phase_'+str(phase),[mp.mpf(0),mp.mpf(0),*yp],[ee*dp,phase*da[0],phase*da[1],cc,*yp],dp))
    output=[];fails=[]
    for branch,z0,q0,vol0 in cases:
        for volume in [10,30,100]:
            L=(mp.mpf(volume)/vol0)**(mp.mpf(1)/3)
            z=[L*v for v in z0];ch=[q0[0]*L**3,q0[1]*L**2,q0[2]*L**2,q0[3],q0[4]*L,q0[5]*L]
            base=classical.refine(z,ch,dps=70,tol='1e-58')
            point=base['point'];steps=[]
            for f in ['0.01','0.05','0.1','0.2','0.4','0.6','0.8','1']:
                try:
                    r=corrected.refine(point,ch,eps*mp.mpf(f),dps=70,tol='1e-56',maxit=100)
                    point=r['point'];steps.append(dict(fraction=f,point=point,c=r['c'],h=r['h'],residual=r['residual'],volume=r['volume']))
                except Exception as exc:
                    fails.append(dict(branch=branch,volume=volume,fraction=f,error=repr(exc),last_point=point,completed_steps=steps));break
            if len(steps)==8:
                output.append(dict(model=name,branch=branch,chi=chi,epsilon=eps,classical_volume=volume,charge_scale_dilation=L,charges=ch,classical=base,corrected=r,continuation=steps,delta_c=[r['c'][i]-base['c'][i] for i in range(4)]))
                print(name,branch,volume,'classical',[mp.nstr(c,10) for c in base['c']],'corrected',[mp.nstr(c,12) for c in r['c']],'Dcorr',mp.nstr(r['volume'],10),flush=True)
            dump(ROOT/'data'/f'{name}_alpha.json',dict(dps=70,results=output,failed=fails))
    return output
if __name__=='__main__':run(sys.argv[1])
