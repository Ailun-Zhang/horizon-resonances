"""70-digit refinement of every retained random-charge Newton minimum."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
import json,time,argparse,hashlib
import mpmath as mp
ROOT=Path(__file__).resolve().parent

def mm(v):return mp.matrix([[mp.mpf(str(t)) for t in row] for row in v])
def vv(v):return mp.matrix([mp.mpf(str(t)) for t in v])
def bdiag(g):
    n=g.rows;out=mp.zeros(2*n)
    for i in range(n):
        for j in range(n):out[i,j]=out[i+n,j+n]=g[i,j]
    return out
def ob(v,w):return v*w.T
def join(v,w):return mp.matrix(list(v)+list(w))
def block(a,b,c,d):
    n=a.rows;out=mp.zeros(2*n)
    for i in range(n):
        for j in range(n):out[i,j]=a[i,j];out[i,j+n]=b[i,j];out[i+n,j]=c[i,j];out[i+n,j+n]=d[i,j]
    return out

class Model:
    def __init__(self,raw):
        self.n=len(raw);self.d=[mm(mat) for mat in raw]
    def contract(self,y):
        n=self.n
        return mp.matrix([[mp.fsum(self.d[i][j,k]*y[k] for k in range(n)) for j in range(n)] for i in range(n)])
    def evaluate(self,z,ch):
        n=self.n;m=2*n;x=z[:n,0];y=z[n:,0];q0=ch[0];q=ch[1:n+1,0];p0=ch[n+1];p=ch[n+2:,0]
        B=self.contract(y);Da=B*y/2;D=(y.T*Da)[0]/3;g=ob(Da,Da)/(4*D**2)-B/(4*D);Bi=B**-1
        Bx=self.contract(x);Dax=Bx*x/2;Dx=(x.T*Dax)[0]/3
        pd=p-p0*x;qd=q+Bx*p-p0*Dax;qd0=q0+(q.T*x)[0]+(p.T*Dax)[0]-p0*Dx;J=self.contract(pd)
        zero=mp.zeros(n);zv=mp.zeros(n,1);dv=join(zv,Da);dh=block(zero,zero,zero,B)
        a=(qd.T*y)[0];ag=join(J*y,qd);ah=block(-p0*B,J,J,zero)
        b=(pd.T*Da)[0];bg=join(-p0*Da,B*pd);bh=block(zero,-p0*B,-p0*B,J)
        cg=join(qd,zv);chess=block(J,zero,zero,zero)
        U=qd0**2/2+a*a/4+b*b/2;Ug=qd0*cg+a*ag/2+b*bg;Uh=ob(cg,cg)+qd0*chess+(ob(ag,ag)+a*ah)/2+ob(bg,bg)+b*bh
        v=Bi*qd;Cq=(qd.T*v)[0];dvb=self.contract(v)
        qg=join(2*J*v,-dvb*v);qh=block(2*J*Bi*J-2*p0*dvb,-2*J*Bi*dvb,-2*dvb*Bi*J,2*dvb*Bi*dvb)
        Cp=(pd.T*B*pd)[0];pg=join(-2*p0*B*pd,J*pd);ph=block(2*p0*p0*B,-2*p0*J,-2*p0*J,zero)
        V=U/D-Cq/2-Cp/2+D*p0*p0/2
        grad=Ug/D-U*dv/D**2-qg/2-pg/2+dv*p0*p0/2
        hess=Uh/D-(ob(Ug,dv)+ob(dv,Ug))/D**2-U*dh/D**2+2*U*ob(dv,dv)/D**3-qh/2-ph/2+dh*p0*p0/2
        return V,grad,hess,D,g
    def central(self,z,ch):
        n=self.n;t=z[:n,0]+1j*z[n:,0];Bt=self.contract(t);Dt=(t.T*Bt*t)[0]/6;Dat=Bt*t/2
        B=self.contract(z[n:,0]);Da=B*z[n:,0]/2;D=(z[n:,0].T*Da)[0]/3
        W=ch[0]+(ch[1:n+1,0].T*t)[0]+(ch[n+2:,0].T*Dat)[0]-ch[n+1]*Dt
        f=(ch[1:n+1,0]+Bt*ch[n+2:,0]-ch[n+1]*Dat+1j*Da*W/(2*D))/mp.sqrt(8*D)
        return W/mp.sqrt(8*D),f,Da/(2*D)

def st(v):
    if isinstance(v,dict):return {k:st(a) for k,a in v.items()}
    if isinstance(v,(list,tuple)):return [st(a) for a in v]
    if isinstance(v,mp.matrix):return [st(a) for a in v]
    if isinstance(v,(mp.mpf,mp.mpc)):return mp.nstr(v,mp.mp.dps)
    return v

def refine(record,source,index,dps=70):
    mp.mp.dps=dps;model=Model(record['d']);z=vv(record['point']);ch=vv(record['charges']);history=[]
    for it in range(9):
        V,grad,H,D,g=model.evaluate(z,ch);G=bdiag(g);L=mp.cholesky(G);res=mp.norm(mp.lu_solve(L,grad))/V;history.append(res)
        if res<mp.mpf('1e-58'):break
        z-=mp.lu_solve(H,grad)
    if res>=mp.mpf('1e-58'):raise RuntimeError('failed residual '+str(res))
    Li=L**-1;h,U=mp.eigsy(Li*H*Li.T/(2*V));c=[(mp.sqrt(1+4*t)-1)/2 for t in h]
    Z,f,align=model.central(z,ch);gi=g**-1
    unalign=mp.re((f.conjugate().T*gi*f)[0]-abs((align.T*gi*f)[0])**2/(align.T*gi*align)[0])/V
    phase_defect=1-abs((f.T*gi*f)[0])/(mp.re((f.conjugate().T*gi*f)[0]))
    return dict(source=source,index=index,attempt=record['attempt'],n=model.n,dps=dps,point=z,V=V,D=D,metric_min=min(mp.eigsy(g,eigvals_only=True)),h=h,c=c,Z2_over_V=abs(Z)**2/V,unalignment=unalign,phase_defect=phase_defect,residual=res,iterations=it,history=history,distance_to_h2=min(abs(t-2) for t in h))

def main(n,ensemble):
    source=f'newton_n{n}_{ensemble}_minima.json';data=json.loads((ROOT/source).read_text());start=time.time();results=[];failure=[]
    with (ROOT/f'newton_n{n}_{ensemble}_70digit.jsonl').open('w',encoding='utf-8') as out:
        for i,rec in enumerate(data):
            try:
                r=refine(rec,source,i);results.append(r);out.write(json.dumps(st(r))+'\n');out.flush()
            except Exception as ex:
                failure.append(dict(index=i,error=repr(ex)));print('FAIL',n,ensemble,i,repr(ex),flush=True)
            if (i+1)%50==0:print(n,ensemble,i+1,'/',len(data),'elapsed',time.time()-start,flush=True)
    mp.mp.dps=70
    summary=dict(n=n,ensemble=ensemble,count=len(results),failed=failure,dps=70,source=source,source_sha256=hashlib.sha256((ROOT/source).read_bytes()).hexdigest(),seconds=time.time()-start)
    if results:
        summary.update(min_h=min(r['h'][0] for r in results),max_min_h=max(r['h'][0] for r in results),min_c=min(r['c'][0] for r in results),max_min_c=max(r['c'][0] for r in results),max_residual=max(r['residual'] for r in results),min_metric=min(r['metric_min'] for r in results),min_volume=min(r['D'] for r in results),max_distance_h2=max(r['distance_to_h2'] for r in results),common_phase_count=sum(r['phase_defect']<mp.mpf('1e-45') for r in results),noncommon_phase_count=sum(r['phase_defect']>=mp.mpf('1e-45') for r in results),number_below2={str(k):sum(sum(t<2-mp.mpf('1e-40') for t in r['h'])==k for r in results) for k in range(2*n+1)})
    (ROOT/f'newton_n{n}_{ensemble}_70digit_summary.json').write_text(json.dumps(st(summary),indent=2));print(json.dumps(st(summary)),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--n',type=int,required=True);p.add_argument('--ensemble',choices=['broad','targeted'],required=True);a=p.parse_args();main(a.n,a.ensemble)
