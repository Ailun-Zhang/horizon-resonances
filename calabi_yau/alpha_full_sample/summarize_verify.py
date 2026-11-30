"""Verify coverage, original file hashes, spectra, dilations, and summary arithmetic."""
import sys
sys.dont_write_bytecode=True
import csv
import hashlib
import json
from pathlib import Path
import mpmath as mp

ROOT=Path(__file__).resolve().parent
mp.mp.dps=80

def load(name): return json.loads((ROOT/name).read_text(encoding='utf-8'))
def lines(name): return [json.loads(s) for s in (ROOT/name).read_text().splitlines() if s.strip()]
def number(x): return mp.mpf(x)
def string(x):
    if isinstance(x,mp.mpf):return mp.nstr(x,70)
    if isinstance(x,list):return [string(a) for a in x]
    if isinstance(x,dict):return {k:string(v) for k,v in x.items()}
    return x
def median(v):
    v=sorted(v);n=len(v)
    return v[n//2] if n%2 else (v[n//2-1]+v[n//2])/2

def main():
    inputs=load('inputs.json');source=ROOT.parent/'survey'  # relocated; inputs['source'] records the survey folder
    hashes={p:hashlib.sha256((source/p).read_bytes()).hexdigest()==m['sha256'] for p,m in inputs['files'].items()}
    assert all(hashes.values()),'An original source changed.'
    results=[];summaries=[];checks={};csvrows=[]
    for name in ['bicubic','degree18']:
        events=lines(name+'_results.jsonl');rows=list({r['case_id']:r for r in events}.values());nodes=lines(name+'_steps.jsonl')
        expected={s['id']+f':D>={t}' for s in inputs['selected'][name] for t in [100,1000]}
        assert len(rows)==len(expected)==len({r['case_id'] for r in rows})
        assert {r['case_id'] for r in rows}==expected
        bycase={}
        for n in nodes:bycase.setdefault(n['case_id'],[]).append(n)
        for r in rows:
            if r.get('trace_file'):bycase[r['case_id']]=lines(r['trace_file'])
        exponent_residual=mp.mpf(0);shift_residual=mp.mpf(0);maxres=mp.mpf(0)
        for r in rows:
            case=r['case_id'];path=bycase[case]
            assert len(path)==r['nodes']
            assert number(path[0]['s'])==0
            if r['corrected'] is not None:assert number(path[-1]['s'])==1
            D0=number(r['original_volume']);L=r['L'];t=r['threshold']
            assert (L-1)**3*D0<t<=L**3*D0
            assert abs(number(r['classical_volume'])/(L**3*D0)-1)<mp.mpf('1e-50')
            q=r['original_charges'];assert r['charges']==[q[0]*L**3,q[1]*L**2,q[2]*L**2,q[3],q[4]*L,q[5]*L]
            assert all(isinstance(v,int) for v in r['charges'])
            for j,n in enumerate(path):
                s=number(n['s']);h=list(map(number,n['h']));c=list(map(number,n['c']))
                assert len(h)==len(c)==4 and h==sorted(h)
                assert number(n['metric_min'])>0 and n['cone']
                if r['status']=='survived':assert min(h)>0
                else:assert r['status']=='lost_strict_minimum' and h[1]>0
                assert min(map(number,n['point'][2:]))>0 and number(n['V'])>0
                assert 8*number(n['volume'])-4*number(n['epsilon'])>0
                assert n['dps']>=70 and number(n['residual'])<mp.mpf('1e-55')
                assert abs(number(n['epsilon'])-s*number(r['epsilon']))<mp.mpf('1e-65')
                maxres=max(maxres,number(n['residual']))
                exponent_residual=max(exponent_residual,max(abs(a-b*(b+1)) for a,b in zip(h,c)))
                if j:
                    delta=s-number(path[j-1]['s'])
                    assert 0<delta<=mp.mpf('.020000000000000000000000000000000000000000000000000000000000000001')
                    assert abs(delta-number(n['step']))<mp.mpf('1e-65')
            if r['corrected'] is not None:
                delta=[number(a)-number(b) for a,b in zip(r['corrected']['c'],r['classical']['c'])]
                shift_residual=max(shift_residual,max(abs(a-number(b)) for a,b in zip(delta,r['delta_c'])))
                assert abs(max(map(abs,delta))-number(r['max_abs_delta_c']))<mp.mpf('1e-60')
                out={k:r[k] for k in ['case_id','model','accepted_index','charge_index','discovery_index','threshold','L','classical_volume','status','nodes','max_abs_delta_c','c_min_before','c_min_after']}
                out['charges']=';'.join(map(str,r['charges']));out['corrected_volume']=r['corrected']['volume']
                out['delta_c_min']=r['delta_c'][0]
                for i in range(4):
                    out[f'c{i+1}_classical']=r['classical']['c'][i]
                    out[f'c{i+1}_corrected']=r['corrected']['c'][i]
                    out[f'h{i+1}_corrected']=r['corrected']['h'][i]
                csvrows.append(out)
        checks[name]=dict(cases=len(rows),result_events=len(events),superseded_events=len(events)-len(rows),
                          nodes=sum(len(p) for p in bycase.values()),initial_attempt_nodes=len(nodes),source_members=len(inputs['selected'][name]),
                          max_residual=maxres,max_exponent_identity_residual=exponent_residual,max_shift_rounding_residual=shift_residual,
                          rejected_attempts=sum(r['rejected_attempts'] for r in rows))
        for target in [100,1000]:
            group=[r for r in rows if r['threshold']==target];surv=[r for r in group if r['status']=='survived']
            endpoints=[r for r in group if r['corrected'] is not None]
            cminshift=[abs(number(r['delta_c'][0])) for r in endpoints]
            allshift=[abs(number(x)) for r in endpoints for x in r['delta_c']]
            maxshift=[number(r['max_abs_delta_c']) for r in endpoints]
            cminext=max(endpoints,key=lambda r:abs(number(r['delta_c'][0])))
            maxext=max(endpoints,key=lambda r:number(r['max_abs_delta_c']))
            summaries.append(dict(model=name,threshold=target,total=len(group),survived=len(surv),
                endpoints=len(endpoints),lost_strict_minimum=sum(r['status']=='lost_strict_minimum' for r in group),
                folded=sum(r['status']=='folded' for r in group),unresolved=sum(r['status']=='unresolved' for r in group),
                max_abs_delta_c_min=max(cminshift),median_abs_delta_c_min=median(cminshift),
                signed_delta_c_min_range=[min(number(r['delta_c'][0]) for r in endpoints),max(number(r['delta_c'][0]) for r in endpoints)],
                max_abs_delta_c_any=max(allshift),median_abs_delta_c_pooled=median(allshift),median_member_max_abs_delta_c=median(maxshift),
                c_min_before_range=[min(number(r['c_min_before']) for r in group),max(number(r['c_min_before']) for r in group)],
                c_min_after_range=[min(number(r['c_min_after']) for r in endpoints),max(number(r['c_min_after']) for r in endpoints)],
                surviving_c_min_after_range=[min(number(r['c_min_after']) for r in surv),max(number(r['c_min_after']) for r in surv)],
                outside_open_interval_at_endpoint=[r['case_id'] for r in endpoints if not 0<number(r['c_min_after'])<1],
                outside_open_interval_on_path=[r['case_id'] for r in group if not (0<number(r['min_c_along_path']) and number(r['max_c_min_along_path'])<1)],
                classical_volume_range=[min(number(r['classical_volume']) for r in group),max(number(r['classical_volume']) for r in group)],
                corrected_volume_range=[min(number(r['corrected']['volume']) for r in endpoints),max(number(r['corrected']['volume']) for r in endpoints)],
                L_range=[min(r['L'] for r in group),max(r['L'] for r in group)],
                min_h_along_any_path=min(number(r['min_h_along_path']) for r in group),
                max_residual=max(number(r['max_residual']) for r in group),
                max_cmin_shift_case=cminext['case_id'],max_any_shift_case=maxext['case_id'],
                survivors_only_shift_stats=dict(max_abs_delta_c_min=max(abs(number(r['delta_c'][0])) for r in surv),
                    median_abs_delta_c_min=median([abs(number(r['delta_c'][0])) for r in surv]),
                    max_abs_delta_c_any=max(abs(number(v)) for r in surv for v in r['delta_c']),
                    median_abs_delta_c_pooled=median([abs(number(v)) for r in surv for v in r['delta_c']]))))
        results.extend(rows)
    summary=dict(precision=70,newton_tolerance='1e-55',max_delta_s='0.02',summary=summaries,
                 nonsurviving=[r for r in results if r['status']!='survived'])
    (ROOT/'summary.json').write_text(json.dumps(string(summary),indent=2),encoding='utf-8')
    (ROOT/'all_results.json').write_text(json.dumps(dict(records=results,record_count=len(results),resolution='Last event per case_id; see JSONL for preliminary and superseding events'),indent=2),encoding='utf-8')
    verification=dict(status='PASS',source_hashes_unchanged=hashes,checks=checks,total_cases=len(results),
                      total_nodes=sum(v['nodes'] for v in checks.values()),coverage='Every selected input at both thresholds; every accepted continuation node',
                      interpretation='High-precision numerical continuation; not an interval proof between nodes')
    (ROOT/'verification.json').write_text(json.dumps(string(verification),indent=2),encoding='utf-8')
    with (ROOT/'member_results.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(csvrows[0]));w.writeheader();w.writerows(csvrows)
    for s in summaries:
        print(s['model'],s['threshold'],f"{s['survived']}/{s['total']}",
              'cmin max/median',*[mp.nstr(s[k],11) for k in ['max_abs_delta_c_min','median_abs_delta_c_min']],
              'all max/median',*[mp.nstr(s[k],11) for k in ['max_abs_delta_c_any','median_abs_delta_c_pooled']],flush=True)
    print('QA PASS, nodes',verification['total_nodes'],'original hashes unchanged',flush=True)

if __name__=='__main__':main()
