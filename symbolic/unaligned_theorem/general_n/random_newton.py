"""Reproducible random real cubic/charge Newton searches, fully archived."""
import sys
sys.dont_write_bytecode=True
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent))
from general_n_core import *
import argparse,time,collections

def run(n,attempts,ensemble,seed):
    rng=np.random.default_rng(seed);base=active_example(n,u=np.sqrt(3),v=3/np.sqrt(2),spectator=-5/np.sqrt(2))
    z0=np.r_[np.zeros(n),1.,np.zeros(n-1)];ch0=np.r_[0.,-15.,24.,np.zeros(n-2),11.,np.zeros(n)]
    records=[];counts=collections.Counter();minimums=[];start=time.time()
    outfile=ROOT/f'newton_n{n}_{ensemble}.jsonl'
    with outfile.open('w',encoding='utf-8') as out:
        for attempt in range(attempts):
            T=np.zeros((n-1,)*3)
            for inds in itertools.combinations_with_replacement(range(n-1),3):
                if ensemble=='targeted':val=base['d'][tuple(i+1 for i in inds)]+rng.normal(scale=1.0)
                else:val=rng.normal(scale=5.0)
                for per in set(itertools.permutations(inds)):T[per]=val
            d=tensor(n,T)
            ch=ch0+rng.normal(size=2*n+2,scale=1.0) if ensemble=='targeted' else rng.normal(size=2*n+2,scale=10.)
            z,info=newton(d,ch,z0,maxit=65,tol=2e-11)
            record=dict(attempt=attempt,seed=seed,n=n,ensemble=ensemble,d=d,charges=ch,newton=info)
            counts[info['reason']]+=1
            if z is not None:
                a=analyze(d,z,ch);record['analysis']=a
                if a['h'][0]>1e-7 and a['Z2_over_V']>1e-10 and 1-a['Z2_over_V']>1e-7 and a['unalignment']>1e-7:
                    counts['unaligned_strict']+=1;a['d']=d;a['attempt']=attempt;a['ensemble']=ensemble;minimums.append(a)
                    counts[f'number_h_below_2_{int(sum(a["h"]<2-1e-7))}']+=1
                elif a['h'][0]>1e-7:counts['other_strict']+=1
                elif a['h'][0]<-1e-7:counts['saddle']+=1
                else:counts['degenerate']+=1
            out.write(json.dumps(serial(record))+'\n');out.flush()
            if (attempt+1)%100==0:
                print(n,ensemble,attempt+1,dict(counts),'elapsed',time.time()-start,flush=True)
                dump(f'newton_n{n}_{ensemble}_status.json',dict(attempts_done=attempt+1,counts=dict(counts),elapsed=time.time()-start))
    report=dict(n=n,ensemble=ensemble,seed=seed,attempts=attempts,counts=dict(counts),elapsed=time.time()-start,precision='IEEE float64',convergence_tolerance=2e-11)
    if minimums:
        report.update(min_h=min(a['h'][0] for a in minimums),max_min_h=max(a['h'][0] for a in minimums),min_c=min(a['c'][0] for a in minimums),max_min_c=max(a['c'][0] for a in minimums),max_residual=max(a['residual'] for a in minimums),min_metric_eigenvalue=min(a['metric_min'] for a in minimums),min_volume=min(a['D'] for a in minimums))
    dump(f'newton_n{n}_{ensemble}_summary.json',report)
    dump(f'newton_n{n}_{ensemble}_minima.json',minimums)
    print(json.dumps(serial(report)),flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--n',type=int,required=True);p.add_argument('--attempts',type=int,default=500);p.add_argument('--ensemble',choices=['targeted','broad'],required=True);p.add_argument('--seed',type=int,required=True);a=p.parse_args();run(a.n,a.attempts,a.ensemble,a.seed)
