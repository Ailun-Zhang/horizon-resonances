"""Step-halving and precision increase on extrema of every model/threshold group."""
import sys
sys.dont_write_bytecode=True
import importlib.util
import json
from pathlib import Path
import mpmath as mp
ROOT=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('continuation',ROOT/'continue_sample.py')
C=importlib.util.module_from_spec(spec);spec.loader.exec_module(C)
mp.mp.dps=90
rows=json.loads((ROOT/'all_results.json').read_text())['records']
selected={}
for name in ['bicubic','degree18']:
    for target in [100,1000]:
        group=[r for r in rows if r['model']==name and r['threshold']==target and r['status']=='survived']
        for r in [max(group,key=lambda x:mp.mpf(x['max_abs_delta_c'])),
                  max(group,key=lambda x:abs(mp.mpf(x['delta_c'][0]))),
                  min(group,key=lambda x:mp.mpf(x['c_min_after'])),
                  max(group,key=lambda x:mp.mpf(x['c_min_after']))]:
            selected[r['case_id']]=r
results=[]
for name in ['bicubic','degree18']:
    model=C.core.Model(name,True)
    for r in [r for r in selected.values() if r['model']==name]:
        mp.mp.dps=90;ep=C.epsilon(name);q=r['charges']
        base=C.refine(model,r['classical']['point'],q,0,dps=90,tol='1e-72');z=base['point']
        min_h=base['h'][0];max_res=base['residual']
        for k in range(1,101):
            rr=C.refine(model,z,q,ep*mp.mpf(k)/100,dps=90,tol='1e-72');z=rr['point']
            min_h=min(min_h,rr['h'][0]);max_res=max(max_res,rr['residual'])
        errors={key:max(abs(a-mp.mpf(b)) for a,b in zip(rr[key],r['corrected'][key])) for key in ['point','h','c']}
        ok=all(v<mp.mpf('1e-45') for v in errors.values()) and min_h>0
        result=dict(case_id=r['case_id'],dps=90,steps=100,max_delta_s='.01',tolerance='1e-72',
                    min_h_along_path=min_h,max_residual=max_res,max_absolute_differences=errors,status='PASS' if ok else 'FAIL')
        results.append(result)
        C.write('sensitivity_checks.json',dict(status='PASS' if all(a['status']=='PASS' for a in results) else 'FAIL',
                  selected_cases=len(selected),completed=len(results),checks=results))
        print('Sensitivity',len(results),'/',len(selected),r['case_id'],result['status'],'max c error',mp.nstr(errors['c'],4),flush=True)
        assert ok
