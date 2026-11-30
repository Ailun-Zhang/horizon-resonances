"""Numerical acceptance and cross-method QA (not a scientific completeness proof)."""
from cy_core import *
import csv
checks=[]
def check(name,ok,detail=None):
    checks.append(dict(name=name,passed=bool(ok),detail=serial(detail)))

mp.mp.dps=65
for name in ['bicubic','degree18','degree8','degree12']:
    m=Model(name);d=json.loads((ROOT/'data'/f'{name}_certified.json').read_text());rows=d['accepted']
    check(name+'_every_root_physical',all(r['cone'] and mp.mpf(r['V'])>0 and mp.mpf(r['volume'])>0 and mp.mpf(r['metric_min'])>0 and min(map(mp.mpf,r['point'][2:]))>0 for r in rows))
    check(name+'_stationarity',max(mp.mpf(r['residual']) for r in rows)<mp.mpf('1e-52'))
    check(name+'_no_failed_refinements',not d['failed'])
    attempts=(ROOT/'data'/f'{name}_attempts.jsonl').read_text().splitlines()
    check(name+'_all_starts_retained',len(attempts)==2400,len(attempts))
    check(name+'_all_charges_represented',len({json.loads(v)['charge_index'] for v in attempts})==300)
    if name in ['bicubic','degree18']:
        qrows=json.loads((ROOT/'data'/f'{name}_quartics.json').read_text());byidx={r['charge_index']:r for r in rows if r['branch']=='aligned'}
        Da=sp.Matrix([sp.diff(m.Dexpr,z) for z in m.coords[2:]])
        dx=m.Dexpr.subs(dict(zip(m.coords[2:],m.coords[:2])))
        dxx=sp.Matrix([sp.diff(dx,z) for z in m.coords[:2]])
        bx=sp.hessian(dx,m.coords[:2]);daf=sp.lambdify(m.coords[2:],Da,'mpmath');dxf=sp.lambdify(m.coords[:2],dxx,'mpmath');bxf=sp.lambdify(m.coords[:2],bx,'mpmath')
        errors=[]
        for qr in qrows:
            r=byidx[qr['charge_index']];x=mp.matrix(list(map(mp.mpf,r['point'][:2])));y=mp.matrix(list(map(mp.mpf,r['point'][2:])));q=list(map(mp.mpf,r['charges']));p=mp.matrix(q[4:]);pd=p-q[3]*x;qd=mp.matrix(q[1:3])+bxf(*x)*p-q[3]*dxf(*x);da=daf(*y)
            aa=(pd.T*y)[0]/(y.T*y)[0];bb=(qd.T*da)[0]/(da.T*da)[0];v=bb/aa;u,t=y
            k0=9*u*u*t*t*(u+t)**2/(4*(u*u+u*t+t*t)**3) if name=='bicubic' else -27*u*u*(3*u*u+3*u*t+t*t)**2/(4*t**3*(3*u+t)**3)
            expected=k0*((1-v*v)/(1+v*v))**3;actual=mp.mpf(qr['kappa_over_V']);errors.append(abs(expected-actual)/(1+abs(expected)))
        check(name+'_quartic_matches_independent_exact_formula',max(errors)<mp.mpf('1e-45'),max(errors))
        stable=[r for r in rows if r['branch']=='unaligned' and r['minimum']=='strict']
        check(name+'_unaligned_stability',all(min(map(mp.mpf,r['h']))>0 for r in stable))
        check(name+'_unaligned_noninteger',all(sum(abs(mp.mpf(c)-mp.nint(mp.mpf(c)))>mp.mpf('1e-40') for c in r['c'])==3 for r in stable))
        fd=json.loads((ROOT/'flows'/f'{name}_exteriors.json').read_text())['results'][-1]
        check(name+'_full_exterior_equations',fd['success'] and fd['solver_max_relative_residual']<3.1e-10 and fd['dense_absolute_equation_defect']<1e-8)
        check(name+'_full_exterior_constraint',fd['constraint_max']<1e-11,fd['constraint_max'])
        check(name+'_full_exterior_physical',fd['minimum_y']>0 and fd['minimum_volume']>0 and fd['minimum_metric_eigenvalue']>0)
        fits=json.loads((ROOT/'flows'/'fit_diagnostics.json').read_text())[name][-1]['fits'][-1]
        check(name+'_slow_fit_matches_hessian',abs(fits['c_fit']-fd['predicted_slow_c'])<(1e-6 if name=='bicubic' else 1e-5),fits)
        check(name+'_tidal_power',abs(fits['tidal_power']-fd['predicted_tidal_power'])<2e-5)
    else:
        check(name+'_symmetric_nonBPS_integer_spectra',all(max(abs(mp.mpf(c)-cc) for c,cc in zip(r['c'],[0,1,1,2]))<mp.mpf('1e-35') for r in rows if r['branch']=='aligned'))

large=list(csv.DictReader((ROOT/'data'/'attractors_large_volume.csv').open()))
check('large_volume_inventory_count',len(large)==910,len(large))
check('all_large_volume_representatives',all(mp.mpf(r['volume'])>=30 and mp.mpf(r['minimum_y'])>=3 for r in large))
check('large_volume_charges_integral',all(all(str(int(v))==v for v in r['charges'].split(';')) for r in large))
fold=json.loads((ROOT/'data'/'degree18_alpha_fold.json').read_text())['fold_candidate']
check('corrected_fold_physical',fold['cone'] and min(map(mp.mpf,fold['metric_eigenvalues']))>0)
check('corrected_fold_stationary',mp.mpf(fold['augmented_residual'])<mp.mpf('1e-55'))
check('fold_before_physical_epsilon',0<mp.mpf(fold['fraction'])<1)
stats=json.loads((ROOT/'data'/'statistics.json').read_text())
check('statistics_count_matches_inventory',sum(v['certified_roots'] for v in stats.values())==len(large))
dump(ROOT/'QA.json',dict(checks=checks,total=len(checks),passed=sum(c['passed'] for c in checks),failed=[c for c in checks if not c['passed']],scope='Algebraic identities, physical-domain acceptance, saved search coverage, cross-method spectra, and finite-domain ODE consistency. Not a complete charge-space classification or proof of exact global solutions.'))
print(json.dumps(serial(dict(total=len(checks),passed=sum(c['passed'] for c in checks),failed=[c for c in checks if not c['passed']])),indent=2))
