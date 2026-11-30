"""Fine scan in psi (closed forms only) to get existence windows and the ranges of
tau, c_min, r5, R.  Also R computed with the Kaehler-cone generators (H, L) instead of the
effective-cone generators (E, L) for degree 18, to show that the cone matters.
Run: python -I 02b_ranges.py -> 02b_ranges.json / .log
"""
import sys, os, json, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from scipy.optimize import brentq
spec = importlib.util.spec_from_file_location('scan', os.path.join(HERE, '02_scan.py'))
scan = importlib.util.module_from_spec(spec)
spec.loader.exec_module(scan)
from numcore import DT, Da, c_of_h

log = open(os.path.join(HERE, '02b_ranges.log'), 'w')


def P_(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    log.write(s + '\n')


out = {}
for model in ('bicubic', 'deg18'):
    d = DT[model]
    rows = []
    psis = np.concatenate((np.arange(-89.95, 0, 0.05), np.arange(0.05, 90, 0.5)))
    for psi in psis:
        for r in scan.analyse_ray(model, float(psi), direct=False, ngrid=20001):
            if r['aligned']:
                continue
            Y = np.array(r['Y'])
            p = np.array(r['p'])
            sig = np.sqrt(r['V5'] / 3)
            SK = float(np.sum(np.abs(p) * Da(d, Y)))             # Kaehler-cone basis decomposition
            r['R_kahler_basis'] = 4 * sig / (sig + SK)
            r['cmin_plus'] = min(r['c_closed_plus']) if r['stable_plus'] else None
            r['cmin_minus'] = min(r['c_closed_minus']) if r['stable_minus'] else None
            rows.append(r)
    P_('=' * 80)
    P_(model, ': unaligned critical points of V_5 inside the Kaehler cone, psi grid step 0.05 deg (outside cone), 0.5 (inside)')
    def summarize(sel, name):
        if not sel:
            P_('  ', name, ': none')
            return None
        g = lambda k: [r[k] for r in sel]
        st_p = [r for r in sel if r['stable_plus']]
        st_m = [r for r in sel if r['stable_minus']]
        both = [r for r in sel if r['stable_plus'] and r['stable_minus']]
        cm = [r['cmin_plus'] for r in st_p] + [r['cmin_minus'] for r in st_m]
        s = dict(n=len(sel), psi=[min(g('psi')), max(g('psi'))], tau=[min(g('tau')), max(g('tau'))],
                 r5=[min(g('r5')), max(g('r5'))], R=[min(g('R')), max(g('R'))],
                 R_kahler_basis=[min(g('R_kahler_basis')), max(g('R_kahler_basis'))],
                 ceff6=[min(g('ceff_over_6')), max(g('ceff_over_6'))],
                 n_stable_plus=len(st_p), n_stable_minus=len(st_m), n_stable_both=len(both),
                 n_stable_none=len([r for r in sel if not (r['stable_plus'] or r['stable_minus'])]),
                 cmin=[min(cm), max(cm)] if cm else None)
        P_('  ', name)
        for k, v in s.items():
            P_('      %-18s %s' % (k, v))
        return s
    outside = [r for r in rows if r['psi'] < 0]
    inside = [r for r in rows if r['psi'] > 0]
    res = {}
    res['outside_all'] = summarize(outside, 'D4 class outside the Kaehler cone (p1>0>p2), all unaligned critical points')
    res['outside_5Dmin'] = summarize([r for r in outside if r['V5_shape_min']], '   of which local minima of V_5 on D=1 (tau^2 < 7/3)')
    res['outside_5Dmax'] = summarize([r for r in outside if not r['V5_shape_min']], '   of which local maxima of V_5 on D=1 (tau^2 > 7/3)')
    if model == 'deg18':
        res['outside_effective'] = summarize([r for r in outside if r['effective']], '   effective but not nef (-71.565 < psi < 0)')
    res['inside'] = summarize(inside, 'D4 class inside the Kaehler cone: unaligned critical points (besides the BPS one)')
    out[model] = res
    # existence threshold for degree 18
    if model == 'deg18':
        f = lambda psi: len(scan.analyse_ray(model, psi, direct=False)) - 0.5
        lo, hi = -85.0, -80.0
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if f(mid) > 0:
                lo = mid
            else:
                hi = mid
        p = np.array([np.cos(np.deg2rad(lo)), np.sin(np.deg2rad(lo))])
        P_('  degree 18: unaligned critical points exist for psi < psi_c = %.6f deg, i.e. p^2/p^1 < %.5f ; in the (E, L) basis p = p_E E + p_L L: p_L/p_E < %.5f'
           % (lo, p[1] / p[0], (p[1] + 3 * p[0]) / p[0]))
        rr = scan.analyse_ray(model, lo - 1e-6, direct=False)
        P_('  at threshold: tau =', [r['tau'] for r in rr])
        out[model]['psi_c'] = lo
        out[model]['p2_over_p1_c'] = float(p[1] / p[0])
        out[model]['pL_over_pE_c'] = float((p[1] + 3 * p[0]) / p[0])
json.dump(out, open(os.path.join(HERE, '02b_ranges.json'), 'w'), indent=1)
