"""Non-destructive structural/numerical delivery checks; does not rerun solvers."""
import json,hashlib,csv
import re
from decimal import Decimal,getcontext
from thermal import ROOT,arb,ctx,astr
from extraction import read_rows

ctx.dps=140
result=json.loads((ROOT/'data'/'results.json').read_text())
checks={'complete_22_sources':result['complete_sources']==22 and result['pending']==[]}
rows=[];dups=0
for s in result['summaries']:
    path=ROOT/'data'/(s['key']+'.jsonl');rr=read_rows(path);rows+=rr
    dups+=len(path.read_text().splitlines())-len(rr)
    checks[s['key']+'_48_indices']=[r['index'] for r in rr]==list(range(48))
    checks[s['key']+'_sha256']=hashlib.sha256(path.read_bytes()).hexdigest()==s['thermal_sha256']
checks['1056_thermal_points']=len(rows)==1056
checks['all_constraint_below_1e-50']=all(abs(arb(r['constraint_max']))<arb('1e-50') for r in rows)
checks['all_firstlaw_below_1e-46']=all(abs(arb(r['firstlaw_residual']))<arb('1e-46') for r in rows)
checks['all_horizon_positive']=all(arb(r['gh'])>0 for r in rows)
temp_error=[];ts_error=[];F_error=[];S_error=[]
for r in rows:
    k=arb(r['k']);theta=arb(r['theta']);gh=arb(r['gh']);gp=arb(r['gp1']);b=(1-k*k).sqrt()
    target=(arb(10).log()*(-3+arb(2)*r['index']/47)).exp()
    temp_error.append(abs(theta-target).mid())
    ts_error.append(abs(arb(r['S'])*theta-arb.pi()*k/b).mid())
    F_error.append(abs(arb(r['F'])-((1-k/2)/b-b*gp)).mid())
    S_error.append(abs(arb(r['S'])-arb.pi()*(1+k)/(1-k)*gh*gh).mid())
checks['temperature_grid_error_below_1e-70']=max(temp_error,default=arb(1))<arb('1e-70')
checks['thermodynamic_serialization_below_1e-65']=max(ts_error+F_error+S_error,default=arb(1))<arb('1e-65')
checks['all_ratios_within_reported_error']=all(s['ratio'] is None or abs(arb(s['C_F'])-arb(s['C_predicted']))<=arb(s['error_estimate']) for s in result['summaries'])
checks['protected_consistent_zero']=all(abs(arb(s['C_F']))<=arb(s['error_estimate']) for s in result['summaries'] if s['model']=='t3')
checks['leading_log2_consistent_zero']=all(abs(arb(s['log2_C']))<=arb(s['log2_error']) for s in result['summaries'])
getcontext().prec=110
wl=[json.loads(l) for l in (ROOT/'validation_wolfram.jsonl').read_text().splitlines()]
cc=[json.loads(l) for l in (ROOT/'data'/'convergence.jsonl').read_text().splitlines()]
def parse_wl(s):return Decimal(re.sub(r'`[^*]*','',s).replace('*^','e'))
comparison=[]
for kk in ['0.05','0.001']:
    w=max([r for r in wl if parse_wl(r['k'])==Decimal(kk) and r['offset_exponent']>=25],key=lambda r:r['accuracy_goal'])
    c=max([r for r in cc if r['k_input']==kk and r['source_input']==['0.1','0']],key=lambda r:r['n'])
    df=abs(parse_wl(w['F'])-Decimal(c['F']));ds=abs(parse_wl(w['S'])-Decimal(c['S']))
    comparison.append({'k':kk,'collocation_n':c['n'],'wolfram_wp':w['working_precision'],'goal':w['accuracy_goal'],'offset_exponent':w['offset_exponent'],'F_difference':str(df),'S_difference':str(ds)})
    checks['Wolfram_agreement_'+kk]=max(df,ds)<Decimal('1e-28')
(ROOT/'data'/'wolfram_collocation_comparison.json').write_text(json.dumps(comparison,indent=2))
stats={'thermal_points':len(rows),'retained_superseded_records':dups,'max_constraint':astr(max((arb(r['constraint_max']) for r in rows),default=arb(0)),30),'max_firstlaw':astr(max((abs(arb(r['firstlaw_residual'])).mid() for r in rows),default=arb(0)),30),'max_temperature_grid_error':astr(max(temp_error,default=arb(0)),30),'max_TS_identity_error':astr(max(ts_error,default=arb(0)),30),'max_F_serialization_error':astr(max(F_error,default=arb(0)),30),'max_S_serialization_error':astr(max(S_error,default=arb(0)),30),'N_min':min((r['n'] for r in rows),default=0),'N_max':max((r['n'] for r in rows),default=0),'sum_accepted_point_seconds':sum(r['seconds'] for r in rows)}
out={'checks':checks,'all_pass':all(checks.values()),'statistics':stats,'interpretation':'Structural checks and evidence-bounded numerical consistency, not a rigorous BVP or asymptotic remainder certificate.'}
(ROOT/'data'/'delivery_checks.json').write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
if not out['all_pass']:
    import sys;sys.exit(1)
