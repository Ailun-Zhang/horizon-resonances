"""The opposite edge chi = +1 of the two-modulus family.
Pure D2-D6 charges (q_a, p^0) at x = 0:  W = i (q.y + p0 D(y)),  D_aW real  ->  theta = 0, chi = +1.
These are the 4D reductions (Taub-NUT / D6) of 5D black holes, M2 on a curve class q.
For q outside the cone of effective curves (Mori cone = {q_a >= 0} in the basis dual to J_a)
we look for x = 0 critical points inside the Kaehler cone, compute the spectrum, compare with the
chi = +1 closed form of the paper (text below Eq. (D.62)):
   h = { 2, 2+12a+24a^2, 2-2a +- 2|a| sqrt(17+16a) },   a^2 = |Z|^2/V,
and the decay ratio against D6 + M2/anti-M2 on the Mori generators.
Run: python -I 04_edge_plus.py -> 04_edge_plus.log/json
"""
import sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from scipy.optimize import brentq
from numcore import DT, Dc, Da, Dab, metric, V_of, W_of, spectrum_mp, c_of_h

log = open(os.path.join(HERE, '04_edge_plus.log'), 'w')


def P_(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    log.write(s + '\n')


def V_x0(d, q, p0, y):
    return V_of(d, [0, q[0], q[1], p0, 0, 0], [0, 0], y)


def crit(d, q):
    """x=0 critical points with p0 = +-1 scale-fixed: V = p0^2 D/2 + D^{-1/3} V5e(Y)/2 (same structure as D0-D4);
    find critical directions of the degree-0 function ve(y) = [V(p0=0)] * 2 D^{1/3}."""
    f = lambda ph: 2 * V_x0(d, q, 0.0, np.array([np.cos(ph), np.sin(ph)])) * Dc(d, np.array([np.cos(ph), np.sin(ph)]))**(1 / 3.0)
    h = 1e-5
    df = lambda ph: (f(ph + h) - f(ph - h)) / (2 * h)
    phis = np.linspace(1e-4, np.pi / 2 - 1e-4, 4001)
    vals = np.array([df(ph) for ph in phis])
    roots = [brentq(df, phis[i], phis[i + 1], xtol=1e-14) for i in range(len(vals) - 1) if vals[i] * vals[i + 1] < 0]
    return roots, f


out = {}
for model in ('bicubic', 'deg18'):
    d = DT[model]
    P_('=' * 100)
    P_(model, ': D2-D6 charges (0, q1, q2; p0, 0, 0), q = (cos psi, sin psi); x = 0 critical points in the Kaehler cone')
    P_(' psi     Y2/Y1    |a|      | p0>0: c sorted                    | p0<0: c sorted                    |  R (D6 + M2 on Mori generators)  closed-form dev')
    rows = []
    for psi in [-80, -70, -60, -50, -45, -40, -30, -20, -10, 100, 110, 120, 135, 150, 160, 170]:
        q = np.array([np.cos(np.deg2rad(psi)), np.sin(np.deg2rad(psi))])
        roots, f = crit(d, q)
        if not roots:
            P_('%5.0f   no x=0 critical point in the Kaehler cone' % psi)
            continue
        for ph in roots:
            y = np.array([np.cos(ph), np.sin(ph)])
            Y = y / Dc(d, y)**(1 / 3.0)
            V5e = f(ph)                               # V = p0^2 vol/2 + vol^{-1/3} V5e/2, vol = D
            # d/dvol: p0^2/2 - V5e/(6 vol^{4/3}) = 0
            rec = dict(model=model, psi=psi, Y=Y.tolist())
            line = '%5.0f %8.4f' % (psi, Y[1] / Y[0])
            for s in (+1, -1):
                p0 = s * np.sqrt(V5e / 3)             # then vol = 1 is critical
                ch = [0.0, q[0], q[1], p0, 0.0, 0.0]
                ev, Vs, res, _ = spectrum_mp(d, ch, [0, 0, Y[0], Y[1]])
                t = 1j * Y
                Z2 = abs(W_of(d, ch, t))**2 / (8 * Dc(d, Y))
                a_abs = np.sqrt(Z2 / Vs)
                best = None
                for a in (a_abs, -a_abs):
                    if 17 + 16 * a < 0:
                        continue
                    hcl = sorted([2, 2 + 12 * a + 24 * a * a, 2 - 2 * a + 2 * abs(a) * np.sqrt(17 + 16 * a), 2 - 2 * a - 2 * abs(a) * np.sqrt(17 + 16 * a)])
                    dev = max(abs(u - v) for u, v in zip(hcl, ev))
                    if best is None or dev < best[0]:
                        best = (dev, a)
                eK2 = 1 / np.sqrt(8 * Dc(d, Y))
                S = (abs(p0) * Dc(d, Y) + abs(q[0]) * Y[0] + abs(q[1]) * Y[1]) * eK2
                R = np.sqrt(Vs) / S
                key = 'plus' if s > 0 else 'minus'
                rec.update({'h_' + key: ev, 'c_' + key: [c_of_h(h) for h in ev], 'a_' + key: best[1], 'dev_' + key: best[0],
                            'res_' + key: res, 'R': R, 'stable_' + key: bool(min(ev) > 1e-9)})
                if s > 0:
                    line += ' %7.4f  ' % a_abs
                line += '| a=%+.4f (%s) %-4s ' % (best[1], ','.join('%.4f' % c_of_h(h) for h in ev), 'min' if min(ev) > 1e-9 else 'sad')
            line += '| R=%.4f  dev=%.1e/%.1e res=%.0e' % (rec['R'], rec['dev_plus'], rec['dev_minus'], rec['res_plus'])
            P_(line)
            rows.append(rec)
    out[model] = rows
json.dump(out, open(os.path.join(HERE, '04_edge_plus.json'), 'w'), indent=1)
