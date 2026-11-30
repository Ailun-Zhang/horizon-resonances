"""Two-body BPS splits with the attractor-flow existence test imposed INSIDE the search.

03_decay.py imposes only the necessary condition N during the search and tests the gradient flow
at the optimum.  Where that optimum fails the flow test, this script repeats the search with the
flow test ("F": the gradient flow of |Z_i| from t* reaches a regular BPS attractor of Gamma_i inside
the Kaehler cone, for both constituents) applied to every candidate with sum|Z_i| < M.
A reported split with R > 1 is then a pair of single-centred BPS black holes, both existing at the
attractor moduli t* of the non-BPS black hole, with total charge Gamma and smaller total mass.
Run: python -I 03b_decay_flow.py -> 03b_decay_flow.log / .json
"""
import sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from scipy.optimize import differential_evolution
src = open(os.path.join(HERE, '03_decay.py')).read().split("if __name__ == '__main__':")[0]
src = src.replace("LOG = open(os.path.join(HERE, '03_decay.log'), 'a' if ONLY else 'w')", "LOG = open(os.devnull, 'w')")
ns = {'__file__': os.path.join(HERE, '03_decay.py'), '__name__': 'decay'}
exec(compile(src, '03_decay.py', 'exec'), ns)
DT, charges_from, bps_points, absZ, flow_ok, period, V_of = (ns[k] for k in
    ('DT', 'charges_from', 'bps_points', 'absZ', 'flow_ok', 'period', 'V_of'))
from numcore import refine_mp

log = open(os.path.join(HERE, '03b_decay_flow.log'), 'w')


def P_(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    log.write(s + '\n')
    log.flush()


def search_F(d, G, tstar, eps, seed=3, maxiter=120, popsize=15):
    G = np.asarray(G, float)
    M = np.sqrt(V_of(d, G, tstar.real, tstar.imag))
    ys = tstar.imag
    L = max(np.max(np.abs(tstar.real)), np.max(ys))
    X, F = period(d, tstar)
    om0 = np.max(np.abs(G)) / np.max(np.abs(np.concatenate((X, F))))
    big = 50.0 * M
    stats = dict(nflow=0, npass=0)
    best = dict(f=np.inf, v=None)

    def unpack(v):
        return v[0:2] * L + 1j * ys * np.exp(v[2:4]), om0 * np.exp(v[4]) * np.exp(1j * v[5])

    def obj(v):
        t1, om = unpack(v)
        G1 = charges_from(d, t1, om)
        G2 = G - G1
        z1, z2 = absZ(d, G1, tstar), absZ(d, G2, tstar)
        viol = max(0.0, absZ(d, G1, t1) - z1) + M * max(0.0, eps - np.min(t1.imag / ys))
        pts = [t for t in bps_points(d, G2, check=False) if np.min(t.imag / ys) >= eps]
        if not pts:
            return big
        viol += max(0.0, min(absZ(d, G2, t) for t in pts) - z2)
        if viol > 0:
            return min(big, 5.0 * M + 20.0 * viol)
        f = z1 + z2
        if f < M and f < best['f']:
            stats['nflow'] += 1
            ok1, e1 = flow_ok(d, G1, tstar)
            ok2, e2 = flow_ok(d, G2, tstar) if ok1 else (False, None)
            # the flows must end at attractors that respect the eps cut
            if ok1 and ok2 and np.min(e1.imag / ys) >= eps * 0.999 and np.min(e2.imag / ys) >= eps * 0.999:
                stats['npass'] += 1
                best['f'] = f
                best['v'] = np.array(v)
                best['G1'] = G1
                best['G2'] = G2
                best['e1'] = e1
                best['e2'] = e2
                return f
            return 2.0 * M + (M - f)          # promising by N but the flow fails: push away
        return f

    bounds = [(-6, 6), (-6, 6), (-4, 4), (-4, 4), (-8, 4), (-np.pi, np.pi)]
    r = differential_evolution(obj, bounds, seed=seed, maxiter=maxiter, popsize=popsize, tol=1e-10, polish=False,
                               mutation=(0.4, 1.0), recombination=0.8, init='sobol')
    return M, r.fun, best, stats


if __name__ == '__main__':
    S2 = json.load(open(os.path.join(HERE, '02_scan.json')))
    cases = []
    for r in S2['bicubic']:
        if not r.get('none') and r['psi'] == -18.435 and not r['aligned']:
            sig = np.sqrt(r['V5'] / 3)
            cases.append(('bicubic', 'D0-D4 psi=-18.435 s=+1', np.array([sig, 0, 0, 0, r['p'][0], r['p'][1]]), 1j * np.array(r['Y']), (0.0, 0.1)))
    reps = {'B-U': ('bicubic', (-5000, 600, -400, 6, 30, -20), (5.007982, -5.608327, 4.911028, 3.425326), (0.0, 0.1)),
            '18-U': ('deg18', (0, -252, -288, -4, 48, -42), (-1.779866, 6.652279, 3.594352, 4.129435), (0.0, 0.3, 1.0))}
    for lab, (model, chg, guess, epss) in reps.items():
        pt = [float(v) for v in refine_mp(DT[model], list(chg), guess)]
        cases.append((model, lab, np.array(chg, float), np.array([pt[0] + 1j * pt[2], pt[1] + 1j * pt[3]]), epss))
    out = []
    for model, lab, G, tstar, epss in cases:
        d = DT[model]
        P_('-' * 90)
        P_(model, lab, G.tolist())
        for eps in epss:
            M, fun, best, stats = search_F(d, G, tstar, eps)
            if best['v'] is None:
                P_('  eps=%.1f: no split with sum|Z_i| < M passes the flow test (%d candidates with sum < M under N were flow-tested); best N-only objective %.6f, M = %.6f'
                   % (eps, stats['nflow'], fun, M))
                out.append(dict(model=model, label=lab, eps=eps, M=float(M), found=False, nflow=stats['nflow']))
            else:
                P_('  eps=%.1f: flow-verified split with sum|Z_i| = %.6f < M = %.6f :  R >= %.4f   (%d flow tests, %d passed)'
                   % (eps, best['f'], M, M / best['f'], stats['nflow'], stats['npass']))
                P_('     Gamma1 =', np.round(best['G1'], 4).tolist(), ' attractor', np.round(best['e1'], 4).tolist())
                P_('     Gamma2 =', np.round(best['G2'], 4).tolist(), ' attractor', np.round(best['e2'], 4).tolist())
                out.append(dict(model=model, label=lab, eps=eps, M=float(M), found=True, sum=float(best['f']), R=float(M / best['f']),
                                Gamma1=best['G1'].tolist(), Gamma2=best['G2'].tolist(),
                                attr1=[repr(complex(z)) for z in best['e1']], attr2=[repr(complex(z)) for z in best['e2']],
                                nflow=stats['nflow'], npass=stats['npass']))
            json.dump(out, open(os.path.join(HERE, '03b_decay_flow.json'), 'w'), indent=1)
