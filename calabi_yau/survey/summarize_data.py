"""Charge-level coverage statistics; no completeness or invariant measure claim."""
from cy_core import *
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
stats={};tab=[];large=[]
fig,axes=plt.subplots(1,2,figsize=(10,4))
for kk,name in enumerate(['bicubic','degree18','degree8','degree12']):
    data=json.loads((ROOT/'data'/f'{name}_certified.json').read_text());rows=data['accepted'];N=data['N']
    qpath=ROOT/'data'/f'{name}_quartics.json'
    quartics={r['charge_index']:r for r in json.loads(qpath.read_text())} if qpath.exists() else {}
    for r in rows:
        if r['branch']=='aligned':
            r['nonlinear_classification']=quartics[r['charge_index']]['classification'] if name in ['bicubic','degree18'] else 'exact_flat_minimum_symmetric'
        else:r['nonlinear_classification']=r['minimum']
        tab.append(dict(model=name,charge_index=r['charge_index'],charges=';'.join(r['charges']),point=';'.join(r['point']),V=r['V'],volume=r['volume'],c=';'.join(r['c']),h=';'.join(r['h']),branch=r['branch'],minimum=r['nonlinear_classification'],residual=r['residual']))
        mp.mp.dps=65
        q=list(map(mp.mpf,r['charges']));z=list(map(mp.mpf,r['point']));vol=mp.mpf(r['volume'])
        L=int(mp.ceil(max(3/min(z[2:]),(30/vol)**(mp.mpf(1)/3),1)))
        qs=[L**3*q[0],L**2*q[1],L**2*q[2],q[3],L*q[4],L*q[5]]
        large.append(dict(model=name,charge_index=r['charge_index'],L=L,charges=';'.join(str(int(t)) for t in qs),point=';'.join(str(L*t) for t in z),Q2=str(L**3*mp.mpf(r['V'])),volume=str(L**3*vol),minimum_y=str(L*min(z[2:])),c=';'.join(r['c']),branch=r['branch'],minimum=r['nonlinear_classification'],cone=True))
    groups={
      'any_root':rows,
      'BPS':[r for r in rows if r['branch']=='BPS'],
      'Z0':[r for r in rows if r['branch']=='Z0'],
      'aligned_all':[r for r in rows if r['branch']=='aligned'],
      'aligned_stable':[r for r in rows if r['branch']=='aligned' and r['nonlinear_classification'] in ['quartic_minimum','exact_flat_minimum_symmetric']],
      'aligned_quartic_saddle':[r for r in rows if r['nonlinear_classification']=='quartic_saddle'],
      'unaligned_strict':[r for r in rows if r['branch']=='unaligned' and r['minimum']=='strict'],
      'unaligned_saddle':[r for r in rows if r['branch']=='unaligned' and r['minimum']=='saddle']}
    report=dict(N=N,starts=data['starts'],dps=data['dps'],certified_roots=len(rows),failed_refinements=len(data['failed']),groups={k:dict(roots=len(v),charges=len(set(r['charge_index'] for r in v)),fraction=len(set(r['charge_index'] for r in v))/N) for k,v in groups.items()})
    report['no_root_found']=N-report['groups']['any_root']['charges']
    stable=groups['unaligned_strict']
    if stable:
        minimum=[min(map(float,r['c'])) for r in stable]
        noninteger=[float(c) for r in stable for c in r['c'] if abs(float(c)-round(float(c)))>1e-12]
        report['unaligned_spectra']=dict(number_roots=len(stable),number_noninteger_exponents=len(noninteger),number_cmin_lt1=sum(c<1-1e-12 for c in minimum),cmin_quantiles=dict(zip(['min','q25','median','q75','max'],np.quantile(minimum,[0,.25,.5,.75,1]).tolist())),all_noninteger_range=[min(noninteger),max(noninteger)])
        axes[kk].hist(minimum,bins=np.linspace(0,1,16),color=['#3377aa','#c66c40'][kk],edgecolor='white')
        axes[kk].set(title=f'{name}: {len(stable)} strict unaligned roots',xlabel='Smallest c',ylabel='Count')
    report['max_relative_gradient_residual']=max(float(r['residual']) for r in rows)
    stats[name]=report
dump(ROOT/'data'/'statistics.json',stats)
with (ROOT/'data'/'attractors.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=list(tab[0]));w.writeheader();w.writerows(tab)
with (ROOT/'data'/'attractors_large_volume.csv').open('w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=list(large[0]));w.writeheader();w.writerows(large)
fig.tight_layout();fig.savefig(ROOT/'data'/'cmin_distribution.png',dpi=170);plt.close(fig)
print(json.dumps(stats,indent=2))
