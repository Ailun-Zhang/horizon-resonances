"""Diagnose failed degree18 unaligned continuation without declaring nonexistence.
Retains accepted/rejected steps and tests an augmented stationary-fold equation.
"""
from cy_core import *
mp.mp.dps=70;m=Model('degree18',True);old=Model('degree18')
raw=json.loads((ROOT/'data'/'degree18_certified.json').read_text())['accepted']
r=next(r for r in raw if r['charge_index']==20 and r['minimum']=='strict' and r['branch']=='unaligned')
eps=-540*mp.zeta(3)/(16*mp.pi**3);L=(10/mp.mpf(r['volume']))**(mp.mpf(1)/3)
q=list(map(mp.mpf,r['charges']));ch=[q[0]*L**3,q[1]*L**2,q[2]*L**2,q[3],q[4]*L,q[5]*L]
z=[mp.mpf(v)*L for v in r['point']];current=mp.mpf(0);step=mp.mpf('.02');records=[];failed=[]
last=None
for it in range(180):
    f=min(1,current+step)
    try:
        rr=m.refine(z,ch,eps*f,dps=70,tol='1e-55',maxit=90)
        if last is not None and mp.norm(mp.matrix(rr['point'])-mp.matrix(z))>mp.mpf('.5'):
            raise RuntimeError('large root jump excluded')
        z=rr['point'];current=f;last=rr
        records.append(dict(fraction=f,point=z,volume=rr['volume'],c=rr['c'],h=rr['h'],residual=rr['residual'],metric_min=rr['metric_min']))
        print('accept',mp.nstr(f,13),'cmin',mp.nstr(rr['c'][0],12),'D',mp.nstr(rr['volume'],12),flush=True)
        if f==1:break
        step=min(mp.mpf('.02'),step*mp.mpf('1.2'))
    except Exception as exc:
        failed.append(dict(fraction=f,step=step,error=repr(exc),last_fraction=current));step/=2
        if step<mp.mpf('1e-8'):break
    dump(ROOT/'data'/'degree18_alpha_fold.json',dict(charges=ch,epsilon=eps,accepted=records,failed=failed,status='adaptive_continuation'))

fold=None;fold_error=None
if last is not None and current<1:
    def aug(*u):
        zz=u[:4];ee=u[4]
        V,d,H,_=m.evaluate(zz,ch,ee,True)
        return tuple(d/V)+(mp.det(H)/V**4,)
    try:
        rt=mp.findroot(aug,tuple(z)+(eps*current,),tol=mp.mpf('1e-54'),maxsteps=80)
        V,d,H,_=m.evaluate(rt[:4],ch,rt[4],True);D,g,_=m.geometry(rt[:4],rt[4],True)
        G=mp.zeros(4)
        for i in range(2):
            for j in range(2):G[i,j]=g[i,j];G[i+2,j+2]=g[i,j]
        Li=mp.cholesky(G)**-1;h,E=mp.eigsy(Li*H*Li.T/(2*V))
        fold=dict(point=list(rt[:4]),epsilon=rt[4],fraction=rt[4]/eps,volume=D,h=list(h),metric_eigenvalues=list(mp.eigsy(g,eigvals_only=True)),augmented_residual=max(abs(v) for v in aug(*rt)),cone=bool(min(rt[2:4])>0))
    except Exception as exc:fold_error=repr(exc)
dump(ROOT/'data'/'degree18_alpha_fold.json',dict(charges=ch,epsilon=eps,accepted=records,failed=failed,fold_candidate=fold,fold_error=fold_error,status='complete_bounded_diagnosis'))
print('fold',serial(fold),'error',fold_error,flush=True)
