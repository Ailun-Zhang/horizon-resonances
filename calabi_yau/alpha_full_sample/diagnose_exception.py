"""Resolve the nature of the small-eigenvalue exception, preserving initial records."""
import sys
sys.dont_write_bytecode=True
import importlib.util
import json
from pathlib import Path
import mpmath as mp
ROOT=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('continuation',ROOT/'continue_sample.py')
C=importlib.util.module_from_spec(spec);spec.loader.exec_module(C)
mp.mp.dps=100
m=C.core.Model('degree18',True)
ep=C.epsilon('degree18')
rows=[json.loads(s) for s in (ROOT/'degree18_results.jsonl').read_text().splitlines()]
r=next(r for r in rows if r['accepted_index']==205 and r['threshold']==100)
q=r['charges'];case=r['case_id']
candidate=r.get('fold') or r['stability_boundary']
nodes=[json.loads(s) for s in (ROOT/'degree18_steps.jsonl').read_text().splitlines() if json.loads(s)['case_id']==case]
node0=min(nodes,key=lambda n:abs(mp.mpf(n['s'])-mp.mpf('.50')))
node1=min(nodes,key=lambda n:abs(mp.mpf(n['s'])-mp.mpf('.52')))
z0=mp.matrix(list(map(mp.mpf,node0['point'])));s0=mp.mpf(node0['s'])
z1=mp.matrix(list(map(mp.mpf,node1['point'])));s1=mp.mpf(node1['s'])
out=[]
for target in ['.53','.534','.5345','.53454','.534549','.534550','.53456','.5346','.535','.54','.55','.56','.58','.60','.62','.64','.66','.68','.70','.72','.74','.76','.78','.80','.82','.84','.86','.88','.90','.92','.94','.96','.98','1']:
    s=mp.mpf(target)
    guess=z1+(z1-z0)*(s-s1)/(s1-s0)
    rr=C.refine(m,guess,q,ep*s,dps=100,tol='1e-82')
    n=dict(s=s,**C.small(rr));out.append(n)
    z0,s0=z1,s1;z1,s1=mp.matrix(rr['point']),s
    print('s',target,'hmin',mp.nstr(rr['h'][0],14),'D',mp.nstr(rr['volume'],14),'res',mp.nstr(rr['residual'],3),flush=True)
    C.write('exception_diagnosis.json',dict(case_id=case,charges=q,epsilon=ep,initial_candidate=candidate,tracked_continuation=out))

mp.mp.dps=120
boundary=C.fold_solve(m,q,list(map(mp.mpf,candidate['point'])),mp.mpf(candidate['s']),C.epsilon('degree18'),dps=120,tol='1e-100')
print('Boundary s=',mp.nstr(boundary['s'],45),'trans/V=',mp.nstr(boundary['normalized_transversality'],8),flush=True)
paired=[]
for target in ['.5345','.5346']:
    a=next(n for n in out if abs(n['s']-mp.mpf(target))<mp.mpf('1e-90'))
    za=mp.matrix(a['point']);s=mp.mpf(target)
    V,d,H,_=m.evaluate(za,q,ep*s,True)
    vals,E=mp.eigsy(H);v=E[:,min(range(4),key=lambda i:abs(vals[i]))]
    lam=(v.T*H*v)[0]
    cub=mp.diff(lambda x:(v.T*m.evaluate(za+x*v,q,ep*s,True)[2]*v)[0],mp.mpf(0))
    guess=za-2*lam/cub*v
    b=C.refine(m,guess,q,ep*s,dps=110,tol='1e-90')
    separation=mp.norm(mp.matrix(b['point'])-za)
    assert separation>mp.mpf('1e-8')
    assert mp.mpf(a['h'][0])*b['h'][0]<0
    paired.append(dict(s=s,tracked_branch=a,other_branch=C.small(b),coordinate_separation=separation))
    print('two branches',target,'hmin',mp.nstr(a['h'][0],12),mp.nstr(b['h'][0],12),'distance',mp.nstr(separation,8),flush=True)

old=C.json.loads((C.SOURCE/'data/degree18_alpha_fold.json').read_text())
mp.mp.dps=110
oldfold=C.fold_solve(m,list(map(mp.mpf,old['charges'])),list(map(mp.mpf,old['fold_candidate']['point'])),
                     mp.mpf(old['fold_candidate']['fraction']),C.epsilon('degree18'),dps=110,tol='1e-88')
assert oldfold['nondegenerate_fold']
print('Archived D=10 fold: s=',mp.nstr(oldfold['s'],30),'trans/V=',mp.nstr(oldfold['normalized_transversality'],8),flush=True)
C.write('historical_fold_recheck.json',oldfold)
diagnosis=dict(case_id=case,charges=q,epsilon=ep,initial_candidate=candidate,tracked_continuation=out,
               stability_boundary=boundary,paired_stationary_branches=paired,
               classification='transcritical stability exchange; continued sampled branch becomes a one-negative-mode saddle',
               genuine_minimum_saddle_fold=False,
               reason='Two stationary branches exist on both sides and exchange Hessian sign; projected parameter derivative tends to zero as precision increases.')
C.write('exception_diagnosis.json',diagnosis)

# A final event supersedes the preliminary zero-mode classification without deleting history.
canonical=[n for n in nodes if mp.mpf(n['s'])<=mp.mpf('.52000000000000000000001')]
for n in out:
    n=dict(n);n['case_id']=case
    prev=canonical[-1];n['step']=n['s']-mp.mpf(prev['s'])
    n['relative_displacement']=max(abs((mp.mpf(n['point'][i])-mp.mpf(prev['point'][i]))/mp.mpf(prev['point'][2+i%2])) for i in range(4))
    canonical.append(n)
trace='degree18_exception_steps.jsonl'
(ROOT/trace).write_text(''.join(json.dumps(C.encode(n),separators=(',',':'))+'\n' for n in canonical),encoding='utf-8')
final=out[-1];delta=[mp.mpf(a)-mp.mpf(b) for a,b in zip(final['c'],r['classical']['c'])]
updated=dict(r)
updated.update(status='lost_strict_minimum',last_s='1',strict_minimum_at_all_nodes=False,nodes=len(canonical),
    corrected=final,delta_c=delta,max_abs_delta_c=max(map(abs,delta)),c_min_after=final['c'][0],fold=None,
    stability_loss=boundary,stability_boundary=None,trace_file=trace,
    min_h_along_path=min(mp.mpf(n['h'][0]) for n in canonical),min_c_along_path=min(mp.mpf(n['c'][0]) for n in canonical),
    max_c_min_along_path=max(mp.mpf(n['c'][0]) for n in canonical),max_residual=max(mp.mpf(n['residual']) for n in canonical),
    max_step=max(mp.mpf(n['step']) for n in canonical),max_relative_displacement=max(mp.mpf(n['relative_displacement']) for n in canonical),
    error=None,analysis_revision='branch_crossing_v1',supersedes_status=r['status'],
    classification=diagnosis['classification'],classification_evidence='exception_diagnosis.json',
    audit_note='Initial determinant-zero candidate is superseded: transversality vanishes and two branches cross, exchanging stability.')
if not any(a.get('analysis_revision')=='branch_crossing_v1' and a['case_id']==case for a in rows):
    C.append('degree18_results.jsonl',updated)
print('Resolved:',updated['status'],'endpoint cmin',mp.nstr(final['c'][0],16),'canonical nodes',len(canonical),flush=True)
