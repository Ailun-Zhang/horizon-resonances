"""80-digit checks of generalized aligned quartic and zero-direction cubic."""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from cy_core import Model,mp,sp,serial
ROOT=Path(__file__).resolve().parent
mp.mp.dps=80

def check(m,z,ch):
    z=mp.matrix(z);V,d,H,Z=m.evaluate(z,ch,high=True);D,g,_=m.geometry(z,high=True)
    G=mp.zeros(4)
    for i in range(2):
        for j in range(2):G[i,j]=g[i,j];G[i+2,j+2]=g[i,j]
    L=mp.cholesky(G);Li=L**-1;ev,E=mp.eigsy(Li*H*Li.T/(2*V));U=Li.T*E;f=U[:,0]
    direct=mp.diff(lambda t:m.evaluate(z+t*f,ch,high=True)[0],mp.mpf(0),4)/24
    cubic=mp.diff(lambda t:m.evaluate(z+t*f,ch,high=True)[0],mp.mpf(0),3)/6
    mixed=[mp.diff(lambda t:(f.T*m.evaluate(z+t*U[:,i],ch,high=True)[2]*f)[0],mp.mpf(0)) for i in range(1,4)]
    kappa=direct-sum(mixed[i-1]**2/(16*V*ev[i]) for i in range(1,4))
    x=mp.matrix(list(z[:2]));y=mp.matrix(list(z[2:]));p=mp.matrix(ch[4:]);p0=ch[3];q=mp.matrix(ch[1:3])
    da=sp.lambdify(m.coords[2:],[sp.diff(m.Dexpr,t) for t in m.coords[2:]],'mpmath')(*y)
    Dx=m.Dexpr.subs(dict(zip(m.coords[2:],m.coords[:2])))
    dax=sp.lambdify(m.coords[:2],[sp.diff(Dx,t) for t in m.coords[:2]],'mpmath')(*x)
    bx=sp.lambdify(m.coords[:2],sp.hessian(Dx,m.coords[:2]),'mpmath')(*x)
    pd=p-p0*x;qd=q+bx*p-p0*mp.matrix(dax)
    a=(pd.T*y)[0]/(y.T*y)[0]; b=(qd.T*mp.matrix(da))[0]/sum(t*t for t in da);v=b/a
    y1,y2=y
    if m.name=='bicubic':k0=9*y1*y1*y2*y2*(y1+y2)**2/(4*(y1*y1+y1*y2+y2*y2)**3)
    else:k0=-27*y1*y1*(3*y1*y1+3*y1*y2+y2*y2)**2/(4*y2**3*(3*y1+y2)**3)
    pred=k0*((1-v*v)/(1+v*v))**3
    return dict(point=list(z),charges=ch,V=V,h=list(ev),flat_cubic_over_V=cubic/V,kappa_over_V=kappa/V,phase_v=v,base_kappa_over_V=k0,proposed_cos3_factor=((1-v*v)/(1+v*v))**3,proposed_prediction=pred,proposed_minus_actual=pred-kappa/V,grad_norm=mp.norm(d)/V)

out=[]
for name in ['bicubic','degree18']:
    m=Model(name)
    for v in [mp.mpf(2),mp.mpf(-2),mp.mpf('0.5')]:
        y=mp.matrix([1,2]);D,g,_=m.geometry([0,0,*y],high=True);Da=sp.lambdify(m.coords[2:],[sp.diff(m.Dexpr,t) for t in m.coords[2:]],'mpmath')(*y)
        e=(1+3*v*v)/(1-v*v);p0=v*(3+v*v)/(1-v*v)
        ch=[e*D,*[v*t for t in Da],p0,*y]
        row=check(m,[0,0,*y],ch);row['model']=name;row['type']='constructed';out.append(row);print(json.dumps(serial(row)),flush=True)
    rows=json.loads((ROOT.parent/'data'/f'{name}_certified.json').read_text())['accepted']
    quarts=json.loads((ROOT.parent/'data'/f'{name}_quartics.json').read_text())
    targets=[t['charge_index'] for t in quarts if t['classification']=='quartic_saddle'][:1]
    for ix in targets:
        rr=next(t for t in rows if t['charge_index']==ix and t['branch']=='aligned')
        row=check(m,list(map(mp.mpf,rr['point'])),list(map(mp.mpf,rr['charges'])));row['model']=name;row['charge_index']=ix;row['type']='random_saddle';out.append(row);print(json.dumps(serial(row)),flush=True)
(ROOT/'phase_numeric80.json').write_text(json.dumps(serial(out),indent=2),encoding='utf8')
