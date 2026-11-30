"""Reproducible bounded charge survey; preserve EVERY Newton start/result.
Usage: python scan_branches.py [model] [number=300] [starts=8]
"""
from cy_core import *
import sys, warnings
warnings.filterwarnings('ignore',category=RuntimeWarning)

def run(name,N=300,starts=8):
    outdir=ROOT/'data';outdir.mkdir(exist_ok=True)
    rng=np.random.default_rng(20261103)
    charges=rng.integers(-8,9,size=(N,6)).tolist()
    # Same charge sample for all models; independent deterministic seed cloud.
    seed_rng=np.random.default_rng(3112026)
    m=Model(name);records=[];charge_status=[];t0=time.time()
    log=(outdir/f'{name}_attempts.jsonl').open('w',encoding='utf-8')
    for qi,ch in enumerate(charges):
        scale=max(.35,min(4.,(abs(ch[0])+1.)**(1/3)/(abs(ch[3])+1.)**(1/3)))
        seeds=[np.array([0.,0.,scale,scale])]
        seeds += [np.r_[seed_rng.normal(0,1.2,2)*scale,scale*np.exp(seed_rng.normal(0,.9,2))] for _ in range(starts-1)]
        found=[]
        for si,seed in enumerate(seeds):
            try:
                pt,info=m.newton(seed,ch)
                event=dict(charge_index=qi,charges=ch,start_index=si,start=seed.tolist(),**info)
                if pt is not None:
                    r=m.analyze(pt,ch);r.update(charge_index=qi,start_index=si)
                    duplicate=any((r['branch']==p['branch'] and abs(r['V']/p['V']-1)<1e-7 and
                        (r['branch']=='aligned' or np.linalg.norm(pt-np.array(p['point']))/(1+np.linalg.norm(pt))<1e-4)) for p in found)
                    event.update(point=pt.tolist(),branch=r['branch'],minimum=r['minimum'],duplicate=duplicate)
                    if not duplicate:found.append(r);records.append(r)
                log.write(json.dumps(serial(event))+'\n');log.flush()
            except Exception as exc:
                log.write(json.dumps(dict(charge_index=qi,charges=ch,start_index=si,start=seed.tolist(),reason='exception',exception=repr(exc)))+'\n');log.flush()
        charge_status.append(dict(index=qi,charges=ch,found=len(found),branches=sorted(set(p['branch'] for p in found)),strict_minima=sum(p['minimum']=='strict' for p in found),unaligned_strict=sum(p['branch']=='unaligned' and p['minimum']=='strict' for p in found)))
        if (qi+1)%10==0 or qi+1==N:
            dump(outdir/f'{name}_discovery.json',dict(model=name,N=N,starts=starts,seed=20261103,charge_box=[-8,8],records=records,charge_status=charge_status,elapsed=time.time()-t0))
            print(name,qi+1,'/',N,'records',len(records),'branches',{k:sum(r['branch']==k for r in records) for k in ['BPS','Z0','aligned','unaligned']},'seconds',round(time.time()-t0,1),flush=True)
    log.close()

if __name__=='__main__':
    run(sys.argv[1] if len(sys.argv)>1 else 'bicubic',int(sys.argv[2]) if len(sys.argv)>2 else 300,int(sys.argv[3]) if len(sys.argv)>3 else 8)
