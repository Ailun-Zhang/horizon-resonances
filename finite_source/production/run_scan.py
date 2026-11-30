"""Resumable production scan. One JSONL checkpoint, flushed+fsync, per point."""
import argparse,json,math,time
from thermal import ROOT,solve,append_jsonl,arb,ctx,astr

def configurations():
    for direction in ['axis','generic']:
        for eps in ['0.02','0.04','0.08','0.12','0.16','0.2','0.3']:
            e=arb(eps)
            yield 'exp',direction,eps,[astr(e), '0'] if direction=='axis' else [astr(e*4/5),astr(e*3/5)]
    for eps in ['0.05','0.1','0.15','0.2','0.3']:yield 'delayed','diagonal',eps,[eps,eps,'0']
    for eps in ['0.05','0.15','0.3']:yield 't3','axis',eps,[eps,'1']

def main():
    p=argparse.ArgumentParser();p.add_argument('--model');p.add_argument('--direction');p.add_argument('--epsilon');p.add_argument('--count',type=int,default=48);p.add_argument('--dps',type=int,default=80);a=p.parse_args()
    ctx.dps=a.dps
    for model,di,eps,source in configurations():
        if a.model and model!=a.model:continue
        if a.direction and di!=a.direction:continue
        if a.epsilon and eps!=a.epsilon:continue
        out=ROOT/'data'/f'{model}_{di}_{eps}.jsonl'
        old={r['index']:r for r in (json.loads(l) for l in out.read_text().splitlines())} if out.exists() else {}
        last_n=None
        for i in range(a.count):
            if i in old and old[i].get('count')==a.count and abs(arb(old[i]['constraint_max']))<arb('1e-50') and abs(arb(old[i]['firstlaw_residual']))<arb('1e-46'):
                last_n=old[i]['n'];continue
            ctx.dps=a.dps
            theta=(arb(10).log()*(-3+arb(2)*i/(a.count-1))).exp()
            n=int(4*math.ceil((96+34*max(0,math.log10(.03/float(theta))))/4))
            if last_n is not None:n=max(n,last_n-(4 if i%2==0 else 0))
            k=theta/(1-2*theta)
            for trial in range(5):
                r,_=solve(model,astr(k),source,n=n,dps=a.dps,target_theta=astr(theta))
                if abs(arb(r['constraint_max']))<arb('1e-50') and abs(arb(r['firstlaw_residual']))<arb('1e-46'):break
                append_jsonl(ROOT/'data'/'rejected_resolution.jsonl',dict(r,epsilon=eps,direction=di,index=i))
                n+=16
            else:raise RuntimeError('Resolution gate failed')
            r.update(epsilon=eps,direction=di,index=i,count=a.count,theta_target=astr(theta),status='converged')
            last_n=n
            append_jsonl(out,r)
            print(model,di,eps,i+1,a.count,'N',n,'constraint',r['constraint_max'][:10],'seconds',round(r['seconds'],2),flush=True)
    print('SCAN COMPLETE',a.model,a.direction,a.epsilon,flush=True)

if __name__=='__main__':main()
