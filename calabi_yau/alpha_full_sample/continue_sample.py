"""Arbitrary-precision, resumable alpha-prime continuation of the supplied sample.

Usage (from this directory):
  python -I continue_sample.py --benchmark
  python -I continue_sample.py --model bicubic
  python -I continue_sample.py --model degree18
All imports from the original survey are read-only, with bytecode disabled.
"""
import sys
sys.dont_write_bytecode = True
import argparse
import importlib.util
import json
import os
import time
from pathlib import Path
import mpmath as mp

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT.parent / 'survey'
spec = importlib.util.spec_from_file_location('readonly_cy_core', SOURCE/'cy_core.py')
core = importlib.util.module_from_spec(spec)
spec.loader.exec_module(core)
DPS = 70
TOL = '1e-55'
mp.mp.dps = DPS

def epsilon(name):
    return mp.mpf(-162 if name=='bicubic' else -540)*mp.zeta(3)/(16*mp.pi**3)

def encode(obj):
    return core.serial(obj)

def write(name, data):
    path = ROOT/name
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(encode(data),indent=2),encoding='utf-8')
    os.replace(tmp,path)

def append(name, data):
    with (ROOT/name).open('a',encoding='utf-8') as f:
        f.write(json.dumps(encode(data),separators=(',',':'))+'\n')
        f.flush()
        os.fsync(f.fileno())

def read_lines(name):
    path=ROOT/name
    if not path.exists(): return []
    lines=path.read_text(encoding='utf-8').splitlines()
    out=[]
    for i,line in enumerate(lines):
        try: out.append(json.loads(line))
        except json.JSONDecodeError:
            # An interrupted final write may be truncated; preserve it separately.
            if i!=len(lines)-1: raise
            (ROOT/(name+'.truncated_tail')).write_text(line,encoding='utf-8')
            path.write_text('\n'.join(lines[:i])+'\n',encoding='utf-8')
    return out

def small(r):
    return {k:r[k] for k in ['point','epsilon','V','volume','metric_min','h','c','Z2_over_V','residual','dps','iterations','cone']}

def refine(model,z,q,ep,dps=DPS,tol=TOL):
    r=model.refine(z,q,ep,dps=dps,tol=tol,maxit=60)
    assert r['cone'] and r['metric_min']>0 and 8*r['volume']-4*ep>0 and r['V']>0
    assert r['residual']<mp.mpf(tol)
    assert all(abs(c.imag if hasattr(c,'imag') else 0)<mp.mpf('1e-50') for c in r['c'])
    return r

def benchmark():
    start=time.monotonic();mp.mp.dps=DPS
    model=core.Model('bicubic',corrected=True)
    archived=json.loads((SOURCE/'data/bicubic_alpha.json').read_text())
    ref=next(r for r in archived['results'] if r['branch']=='unaligned' and r['classical_volume']==100)
    q=list(map(mp.mpf,ref['charges']));ep=epsilon('bicubic')
    base=refine(model,ref['classical']['point'],q,0)
    z=base['point']; path=[]
    for k in range(1,51):
        s=mp.mpf(k)/50
        r=refine(model,z,q,ep*s);z=r['point']
        path.append(dict(s=s,**small(r)))
    diffs={key:max(abs(mp.mpf(a)-mp.mpf(b)) for a,b in zip(r[key],ref['corrected'][key])) for key in ['point','c','h']}
    diffs['volume']=abs(r['volume']-mp.mpf(ref['corrected']['volume']))
    passed=all(v<mp.mpf('1e-48') for v in diffs.values())
    result=dict(status='PASS' if passed else 'FAIL',model='bicubic',source='data/bicubic_alpha.json',
                classical_volume=100,charges=q,epsilon=ep,classical=small(base),corrected=small(r),
                max_absolute_differences=diffs,comparison_tolerance='1e-48',continuation=path)
    write('benchmark.json',result)
    print('Archived B-U D=100:',result['status'],'max spectrum error',mp.nstr(max(diffs['c'],diffs['h']),6),flush=True)
    if not passed: raise RuntimeError('Mandatory archived benchmark did not reproduce')
    inputs=json.loads((ROOT/'inputs.json').read_text())
    seed=next(r for r in inputs['selected']['bicubic'] if r['charge_index']==0)
    qinteger=[-5000,600,-400,6,30,-20]
    b=refine(model,[10*mp.mpf(v) for v in seed['point']],qinteger,0)
    z=b['point']
    for k in range(1,51):
        rr=refine(model,z,qinteger,ep*mp.mpf(k)/50);z=rr['point']
    result['user_stated_integer_charges']=dict(charges=qinteger,dilation=10,classical=small(b),corrected=small(rr),
        note='These charges have D=210.349613773994..., not D=100. Archived exact-D=100 uses noninteger dilation.')
    result['elapsed_seconds']=time.monotonic()-start
    write('benchmark.json',result)
    print('Integer-charge B-U classical D=',mp.nstr(b['volume'],18),'elapsed',round(result['elapsed_seconds'],1),flush=True)

def fold_solve(model,q,z,s,ep,dps=80,tol='1e-62'):
    """Augmented stationary + zero-determinant solve, followed by local branch tests."""
    mp.mp.dps=dps
    def aug(*u):
        V,d,H,_=model.evaluate(u[:4],q,ep*u[4],True)
        return tuple(d/V)+(mp.det(H)/V**4,)
    rt=mp.findroot(aug,tuple(z)+(s,),tol=mp.mpf(tol),maxsteps=180)
    V,d,H,_=model.evaluate(rt[:4],q,ep*rt[4],True)
    D,g,_=model.geometry(rt[:4],ep*rt[4],True)
    G=mp.zeros(4)
    for i in range(2):
        for j in range(2): G[i,j]=g[i,j];G[i+2,j+2]=g[i,j]
    Li=mp.cholesky(G)**-1
    h,U=mp.eigsy(Li*H*Li.T/(2*V))
    v=Li.T*U[:,0];v=v/mp.norm(v)
    dds=mp.diff(lambda ss:model.evaluate(rt[:4],q,ep*ss,True)[1],rt[4])
    trans=(v.T*dds)[0]
    cubic=mp.diff(lambda a:(v.T*model.evaluate(mp.matrix(rt[:4])+a*v,q,ep*rt[4],True)[2]*v)[0],mp.mpf(0))
    return dict(s=rt[4],epsilon=ep*rt[4],point=list(rt[:4]),volume=D,h=list(h),
                metric_min=min(mp.eigsy(g,eigvals_only=True)),augmented_residual=max(abs(a) for a in aug(*rt)),
                null_direction=list(v),transversality=trans,cubic_derivative=cubic,
                normalized_transversality=trans/V,
                nondegenerate_fold=bool(abs(trans/V)>mp.mpf('1e-15') and abs(cubic/V)>mp.mpf('1e-15') and min(h[1:])>0),
                classification_note='A stationary zero determinant alone is not a fold proof; near-zero transversality requires branch-crossing diagnosis.',
                cone=bool(min(rt[2:4])>0))

def run(name):
    bench=json.loads((ROOT/'benchmark.json').read_text())
    assert bench['status']=='PASS','Run --benchmark first.'
    inputs=json.loads((ROOT/'inputs.json').read_text())
    rows=inputs['selected'][name]
    mp.mp.dps=DPS;stepmax=mp.mpf('0.02');minstep=mp.mpf('1e-10')
    model=core.Model(name,corrected=True);ep=epsilon(name)
    resultfile=name+'_results.jsonl';stepfile=name+'_steps.jsonl';attemptfile=name+'_rejected.jsonl'
    completed={r['case_id'] for r in read_lines(resultfile)}
    previous=read_lines(stepfile);bycase={}
    for r in previous: bycase.setdefault(r['case_id'],[]).append(r)
    start=time.monotonic()
    for seed in rows:
        if all(seed['id']+f':D>={target}' in completed for target in [100,1000]): continue
        original=refine(model,seed['point'],seed['charges'],0)
        D0=original['volume'];c0=original['c']
        for target in [100,1000]:
            case=seed['id']+f':D>={target}'
            if case in completed: continue
            mp.mp.dps=DPS
            L=max(1,int(mp.floor((mp.mpf(target)/D0)**(mp.mpf(1)/3))))
            while L**3*D0<target: L+=1
            while L>1 and (L-1)**3*D0>=target: L-=1
            q=seed['charges'];q=[q[0]*L**3,q[1]*L**2,q[2]*L**2,q[3],q[4]*L,q[5]*L]
            base=refine(model,[L*v for v in original['point']],q,0)
            assert (L-1)**3*D0<target<=L**3*D0
            scale_error=max(abs(a-b) for a,b in zip(base['c'],c0))
            assert scale_error<mp.mpf('1e-45')
            records=bycase.get(case,[])
            if not records:
                records=[dict(case_id=case,s=mp.mpf(0),step=mp.mpf(0),relative_displacement=0,**small(base))]
                append(stepfile,records[0])
            current=mp.mpf(records[-1]['s']);z=list(map(mp.mpf,records[-1]['point']))
            previous_h=mp.mpf(records[-1]['h'][0]);step=stepmax
            failures=0;fold=None;boundary=None;error=None
            while current<1:
                s=min(mp.mpf(1),current+step)
                if abs(s-1)<mp.mpf('1e-60'): s=mp.mpf(1)
                try:
                    r=refine(model,z,q,ep*s)
                    displacement=max(abs((r['point'][i]-z[i])/z[2+i%2]) for i in range(4))
                    if displacement>mp.mpf('0.05'): raise RuntimeError('branch_guard: relative displacement >0.05')
                    if r['h'][0]<=0: raise RuntimeError('branch_guard: positive eigenvalue lost')
                    if r['h'][0]<previous_h*mp.mpf('0.3'): raise RuntimeError('branch_guard: rapid eigenvalue softening')
                    rec=dict(case_id=case,s=s,step=s-current,relative_displacement=displacement,**small(r))
                    append(stepfile,rec);records.append(encode(rec))
                    current=s;z=r['point'];previous_h=r['h'][0]
                    step=min(stepmax,step*mp.mpf('1.25'))
                except Exception as exc:
                    failures+=1
                    append(attemptfile,dict(case_id=case,from_s=current,trial_s=s,step=step,error=repr(exc)))
                    step/=2
                    if step<minstep:
                        try:
                            candidate=fold_solve(model,q,z,current,ep)
                            if not (current<=candidate['s']+mp.mpf('1e-8') and candidate['s']<=1):
                                raise RuntimeError('Augmented root is outside the traversed interval')
                            if candidate['nondegenerate_fold']: fold=candidate
                            else: boundary=candidate
                        except Exception as foldexc: error=repr(foldexc)
                        break
            final=records[-1]
            deltas=[mp.mpf(a)-b for a,b in zip(final['c'],base['c'])] if current==1 else None
            result=dict(case_id=case,model=name,accepted_index=seed['accepted_index'],charge_index=seed['charge_index'],discovery_index=seed['discovery_index'],
                        threshold=target,original_charges=seed['charges'],original_volume=D0,L=L,charges=q,
                        preceding_integer_volume=(L-1)**3*D0,classical_volume=base['volume'],classical=small(base),
                        scaling_c_error=scale_error,epsilon=ep,status='survived' if current==1 else ('folded' if fold else ('stability_boundary' if boundary else 'unresolved')),
                        last_s=current,strict_minimum_at_all_nodes=all(mp.mpf(a['h'][0])>0 for a in records),
                        nodes=len(records),rejected_attempts=failures,corrected=final if current==1 else None,
                        delta_c=deltas,max_abs_delta_c=max(map(abs,deltas)) if deltas is not None else None,
                        c_min_before=base['c'][0],c_min_after=mp.mpf(final['c'][0]) if current==1 else None,
                        min_h_along_path=min(mp.mpf(a['h'][0]) for a in records),
                        min_c_along_path=min(mp.mpf(a['c'][0]) for a in records),max_c_min_along_path=max(mp.mpf(a['c'][0]) for a in records),
                        max_residual=max(mp.mpf(a['residual']) for a in records),
                        max_relative_displacement=max(mp.mpf(a['relative_displacement']) for a in records),
                        max_step=max(mp.mpf(a['step']) for a in records),fold=fold,stability_boundary=boundary,error=error)
            append(resultfile,result);completed.add(case)
            print(name,f'{len(completed)}/{2*len(rows)}',f'row={seed["accepted_index"]}',f'D>={target}',f'L={L}',result['status'],
                  'cmin',mp.nstr(result['c_min_after'],9) if current==1 else 'none','seconds',round(time.monotonic()-start,1),flush=True)
    write(name+'_complete.json',dict(model=name,cases=len(completed),expected_cases=2*len(rows),elapsed_seconds=time.monotonic()-start,dps=DPS,tolerance=TOL,max_step='0.02'))

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--benchmark',action='store_true');parser.add_argument('--model',choices=['bicubic','degree18'])
    args=parser.parse_args()
    if args.benchmark: benchmark()
    elif args.model: run(args.model)
    else: parser.error('Use --benchmark or --model.')
