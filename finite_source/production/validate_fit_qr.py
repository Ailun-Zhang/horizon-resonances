"""Independent mpmath QR check of the final most-amplified diagnostic family."""
import json
import mpmath as mp
from extraction import ROOT,fit,read_rows,rn,arb,astr,ctx

mp.mp.dps=180
records=[]
for name in ['exp_axis_0.02','exp_axis_0.3']:
    rows=read_rows(ROOT/'data'/(name+'.jsonl'))
    r=fit(rows,29,'0.09',channel='F',logstop=9,leadlog2=True,extra_terms=[(7,3),(8,3),(9,3)])
    selected=[x for x in rows if mp.mpf(x['theta'])<=mp.mpf('.09')]
    theta=[mp.mpf(x['theta']) for x in selected];t0=max(theta)
    raw=[[mp.power(t/t0,n)*mp.power(mp.log(t),l) for n,l in r['terms']] for t in theta]
    scale=[mp.sqrt(mp.fsum(row[j]**2 for row in raw)) for j in range(len(r['terms']))]
    matrix=mp.matrix([[row[j]/scale[j] for j in range(len(scale))] for row in raw])
    ys=mp.matrix([mp.mpf(row['F'])-mp.mpf(astr(rn(arb(row['theta']))[0],150)) for row in selected])
    solution,norm=mp.qr_solve(matrix,ys)
    index=r['terms'].index((5,1));index2=r['terms'].index((5,2))
    c=solution[index]/scale[index]/t0**5;c2=solution[index2]/scale[index2]/t0**5
    diff=abs(c-mp.mpf(r['C_equivalent']));diff2=abs(c2-mp.mpf(r['C_log2_equivalent']))
    records.append({'source':name,'working_digits':180,'rows':len(selected),'columns':len(scale),'C_QR':mp.nstr(c,140),'C2_QR':mp.nstr(c2,140),'C_difference_from_stored_FLINT60digits':mp.nstr(diff,60),'C2_difference_from_stored_FLINT60digits':mp.nstr(diff2,60),'L1_gain':r['L1_noise_gain'],'passed_55_significant_digits':diff<max(abs(c),mp.mpf('1e-30'))*mp.mpf('1e-55')})
    print(name,'QR difference',mp.nstr(diff,6),'gain',r['L1_noise_gain'],flush=True)
(ROOT/'data'/'qr_final_stress.json').write_text(json.dumps(records,indent=2))
assert all(x['passed_55_significant_digits'] for x in records)
