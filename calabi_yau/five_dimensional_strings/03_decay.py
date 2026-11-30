"""Decay channels beyond D0 + D4 + anti-D4.

(i)  Elementary-brane sum at the attractor point (D0, D2 on Mori generators, D4 on effective
     generators, D6), for the representatives B-U and 18-U of App. E.2.
(ii) Two-body splits Gamma = Gamma_1 + Gamma_2 in which BOTH constituents admit a regular BPS
     attractor inside the Kaehler cone ("BPS-supporting").  The set of BPS-supporting charges is
     parametrized exactly: Gamma_1 = Im( omega * Pi(t_1) ), Pi = (X^I; F_I), any t_1 in the cone and
     any complex omega.  Gamma_2 = Gamma - Gamma_1 is tested with the closed-form solution of the
     BPS attractor equations (checked numerically against D_a W = 0).
     We minimize |Z_1(t*)| + |Z_2(t*)| by differential evolution + Nelder-Mead.
     Any feasible split gives an upper bound on the minimal BPS mass in these channels, i.e. a
     lower bound on  R = sqrt(V*) / min sum |Z_i|.   Triangle inequality: R <= sqrt(V*)/|Z(t*)|.
Existence at t*: |Z_i(t*)| is the mass of a BPS state of charge Gamma_i only if such a state exists at
the moduli t*.  Along a BPS attractor flow |Z| decreases, so a single-centred BPS black hole of
charge Gamma_i with asymptotic moduli t* requires a regular BPS attractor point t_i in the cone with
|Z_i(t_i)| <= |Z_i(t*)|  (necessary condition "N", imposed in the search).  The optimum is then
tested with the actual gradient flow of |Z_i| from t* (sufficient condition "F").
Multi-centred realizations of the constituents (split flows) are NOT examined.
Run: python -I 03_decay.py  -> 03_decay.json / 03_decay.log   (python -I 03_decay.py 18-U reruns one case and appends)
"""
import sys, os, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from scipy.optimize import differential_evolution, minimize
from numcore import DT, EFF, NAMES, Dc, Da, Dab, W_of, V_of, metric, refine_mp, spectrum_mp

ONLY = sys.argv[1] if len(sys.argv) > 1 else None       # optional: run only the cases whose label starts with this
LOG = open(os.path.join(HERE, '03_decay.log'), 'a' if ONLY else 'w')


def P_(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    LOG.write(s + '\n')
    LOG.flush()


def period(d, t):
    """Pi = (X^0, X^a ; F_0, F_a) = (1, t ; D(t), -D_a(t))."""
    return np.concatenate(([1.0], t)), np.concatenate(([Dc(d, t)], -Da(d, t)))


def charges_from(d, t1, omega):
    """BPS-supporting charge with attractor point t1: p^I = Im(omega X^I), q_I = Im(omega F_I)."""
    X, F = period(d, t1)
    p = np.imag(omega * X)
    q = np.imag(omega * F)
    return np.concatenate((q, p))          # (q0,q_a; p0,p^a)


def DW(d, ch, t):
    n = d.shape[0]
    q, p0, p = np.asarray(ch[1:n + 1]), ch[n + 1], np.asarray(ch[n + 2:])
    y = t.imag
    return q + Dab(d, t) @ p - p0 * Da(d, t) + 0.5j * Da(d, y) / Dc(d, y) * W_of(d, ch, t)


def in_cone(y, tol=0.0):
    return bool(np.all(y > tol))


def solve_Da(d, c):
    """real solutions X of D_a(X) = c_a (two moduli)."""
    sols = []
    # direction u=(cos f, sin f) with D_1(u) c_2 - D_2(u) c_1 = 0 : binary quadratic in u
    # D_a(u) = 1/2 d_abc u^b u^c -> quadratic form Q = c_2 d_1bc - c_1 d_2bc
    Q = c[1] * d[0] - c[0] * d[1]
    A, B, C = Q[0, 0], 2 * Q[0, 1], Q[1, 1]          # A u1^2 + B u1 u2 + C u2^2 = 0
    us = []
    if abs(C) > 1e-300:
        disc = B * B - 4 * A * C
        if disc >= 0:
            for sg in (1, -1):
                us.append(np.array([1.0, (-B + sg * np.sqrt(disc)) / (2 * C)]))
    else:
        us.append(np.array([0.0, 1.0]))
        if abs(B) > 1e-300:
            us.append(np.array([1.0, -A / B]))
    for u in us:
        Du = Da(d, u)
        k = int(np.argmax(np.abs(c)))
        if abs(Du[k]) < 1e-300:
            continue
        r2 = c[k] / Du[k]
        if r2 > 0:
            sols.append(np.sqrt(r2) * u)
            sols.append(-np.sqrt(r2) * u)
    return sols


def bps_points(d, ch, check=True):
    """all regular BPS attractor points (D_a W = 0, W != 0) inside the cone y1,y2>0, closed form."""
    n = d.shape[0]
    q0, q, p0, p = ch[0], np.asarray(ch[1:n + 1], float), ch[n + 1], np.asarray(ch[n + 2:], float)
    pts = []
    scale = np.max(np.abs(ch)) + 1e-300
    if abs(p0) > 1e-12 * scale:
        Qa = q + Da(d, p) / p0
        Q0 = q0 + q @ p / p0 + 2 * Dc(d, p) / p0**2
        for X in solve_Da(d, Qa / p0):
            DX = Dc(d, X)
            ca = -Q0 / (2 * p0 * DX)
            if abs(ca) >= 1:
                continue
            for sa in (np.sqrt(1 - ca * ca), -np.sqrt(1 - ca * ca)):
                t = X * (ca - 1j * sa) + p / p0
                if in_cone(t.imag):
                    pts.append(t)
    else:
        M = Dab(d, p)
        if abs(np.linalg.det(M)) > 1e-300:
            x = -np.linalg.solve(M, q)
            q0h = q0 + q @ x + 0.5 * x @ M @ x
            Dp = Dc(d, p)
            if abs(Dp) > 1e-300 and -q0h / Dp > 0:
                for sg in (1, -1):
                    y = sg * p * np.sqrt(-q0h / Dp)
                    if in_cone(y):
                        pts.append(x + 1j * y)
    good = []
    for t in pts:
        Wv = W_of(d, ch, t)
        if check:
            r = np.max(np.abs(DW(d, ch, t))) / (abs(Wv) / np.min(t.imag) + 1e-300)
            if r > 1e-6:
                continue
        if abs(Wv) > 0:
            good.append(t)
    return good


def flow_ok(d, ch, tstar, smax=400.0):
    """gradient flow of |Z|^2 from tstar: dt^a/ds = - g^{ab} conj(D_b Z) Z / |Z|^2 (normalized).
    Returns (True, t_end) if it converges to a regular BPS attractor inside the cone."""
    from scipy.integrate import solve_ivp

    count = [0]

    class TooLong(Exception):
        pass

    def rhs(s_, v):
        count[0] += 1
        if count[0] > 60000:
            raise TooLong()
        t = v[:2] + 1j * v[2:]
        y = t.imag
        if np.any(y <= 0):
            return np.zeros(4)
        Wv = W_of(d, ch, t)
        dw = DW(d, ch, t)
        ginv = np.linalg.inv(metric(d, y))
        dt = -(ginv @ np.conj(dw)) * Wv / (abs(Wv)**2 + 1e-300)
        return np.concatenate((dt.real, dt.imag))

    def ev_cone(s_, v):
        return min(v[2], v[3]) - 1e-9 * max(abs(v[2]), abs(v[3]), 1e-30)
    ev_cone.terminal = True

    def ev_zero(s_, v):
        t = v[:2] + 1j * v[2:]
        if np.any(t.imag <= 0):
            return 1.0
        return absZ(d, ch, t) / (absZ(d, ch, tstar) + 1e-300) - 1e-6
    ev_zero.terminal = True
    v0 = np.concatenate((tstar.real, tstar.imag))
    try:
        sol = solve_ivp(rhs, (0, smax), v0, method='LSODA', events=[ev_cone, ev_zero], rtol=1e-8, atol=1e-11)
    except (TooLong, ValueError, FloatingPointError):
        return False, np.array([np.nan, np.nan], complex)
    v = sol.y[:, -1]
    t = v[:2] + 1j * v[2:]
    if sol.status == 1 or np.any(t.imag <= 0):
        return False, t
    Wv = W_of(d, ch, t)
    resid = np.sqrt(abs(np.conj(DW(d, ch, t)) @ np.linalg.inv(metric(d, t.imag)) @ DW(d, ch, t))) / abs(Wv)
    return bool(resid < 1e-5), t


def absZ(d, ch, t):
    return abs(W_of(d, ch, t)) / np.sqrt(8 * Dc(d, t.imag))


def two_body_search(d, G, tstar, seed=1, maxiter=200, popsize=20, label='', eps=0.0, nseeds=2):
    """minimize |Z(G1)|+|Z(G-G1)| at tstar over BPS-supporting G1 = Im(omega Pi(t1)) with G-G1 BPS-supporting."""
    G = np.asarray(G, float)
    M = np.sqrt(V_of(d, G, tstar.real, tstar.imag))
    Zt = absZ(d, G, tstar)
    ys = tstar.imag
    L = max(np.max(np.abs(tstar.real)), np.max(ys))
    # scale of omega: |Gamma| ~ |omega| * |Pi|
    X, F = period(d, tstar)
    om0 = np.max(np.abs(G)) / np.max(np.abs(np.concatenate((X, F))))
    big = 50.0 * M

    def unpack(v):
        x1 = v[0:2] * L
        y1 = ys * np.exp(v[2:4])
        om = om0 * np.exp(v[4]) * np.exp(1j * v[5])
        return x1 + 1j * y1, om

    def cons(v):
        """returns (sum, violation>=0)."""
        t1, om = unpack(v)
        G1 = charges_from(d, t1, om)
        G2 = G - G1
        z1, z2 = absZ(d, G1, tstar), absZ(d, G2, tstar)
        viol = max(0.0, absZ(d, G1, t1) - z1)
        viol += M * max(0.0, eps - np.min(t1.imag / ys))
        pts = [t for t in bps_points(d, G2, check=False) if np.min(t.imag / ys) >= eps]
        if not pts:
            return z1 + z2, np.inf
        viol += max(0.0, min(absZ(d, G2, t) for t in pts) - z2)
        return z1 + z2, viol

    def obj(v):
        f, viol = cons(v)
        if not np.isfinite(viol):
            return big
        if viol > 0:
            return min(big, 5.0 * M + 20.0 * viol)
        return f

    bounds = [(-6, 6), (-6, 6), (-4, 4), (-4, 4), (-8, 4), (-np.pi, np.pi)]
    best = None
    for sd in range(seed, seed + nseeds):
        r = differential_evolution(obj, bounds, seed=sd, maxiter=maxiter, popsize=popsize, tol=1e-12, polish=False,
                                   mutation=(0.4, 1.0), recombination=0.8, init='sobol')
        r2 = minimize(obj, r.x, method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-12, maxiter=6000))
        cand = r2 if r2.fun < r.fun else r
        if best is None or cand.fun < best.fun:
            best = cand
    t1, om = unpack(best.x)
    G1 = charges_from(d, t1, om)
    G2 = G - G1
    f1, e1 = flow_ok(d, G1, tstar)
    f2, e2 = flow_ok(d, G2, tstar)
    res = dict(label=label, M=float(M), absZ=float(Zt), R_upper_triangle=float(M / Zt), sum_min=float(best.fun),
               R_two_body=float(M / best.fun), eps=eps, y_ratio1=float(np.min(t1.imag / ys)),
               y_ratio2=[float(np.min(t.imag / ys)) for t in bps_points(d, G2, check=False)], necessary_ok=bool(best.fun < 4.9 * M), flow_ok=[f1, f2],
               Gamma1=G1.tolist(), Gamma2=G2.tolist(),
               t1=[repr(complex(z)) for z in t1], flow_end1=[repr(complex(z)) for z in e1], flow_end2=[repr(complex(z)) for z in e2],
               Z1=float(absZ(d, G1, tstar)), Z2=float(absZ(d, G2, tstar)), Z1_attr=float(absZ(d, G1, t1)),
               Z2_attr=[float(absZ(d, G2, t)) for t in bps_points(d, G2, check=False)])
    return res


def elementary_sum(model, G, tstar):
    """D0 + D2 on Mori generators (q_a t^a for the dual basis curves) + D4 on effective generators + D6."""
    d = DT[model]
    G = np.asarray(G, float)
    q0, q, p0, p = G[0], G[1:3], G[3], G[4:6]
    eK2 = 1 / np.sqrt(8 * Dc(d, tstar.imag))
    alpha = np.linalg.solve(EFF[model].T, p)
    parts = {'D0': abs(q0) * eK2,
             'D2_C1': abs(q[0] * tstar[0]) * eK2, 'D2_C2': abs(q[1] * tstar[1]) * eK2,
             'D6': abs(p0 * Dc(d, tstar)) * eK2}
    for a_, e_, nm in zip(alpha, EFF[model], NAMES[model]):
        parts['D4_' + nm] = abs(a_ * (e_ @ Da(d, tstar))) * eK2
    return parts, float(sum(parts.values()))


if __name__ == '__main__':
    out = {}
    # ---------------------------------------------------------------- self-test of the BPS solver
    rng = np.random.default_rng(0)
    worst = 0.0
    nfound = 0
    for model in ('bicubic', 'deg18'):
        d = DT[model]
        for _ in range(2000):
            t1 = rng.normal(size=2) * 2 + 1j * np.exp(rng.normal(size=2))
            om = np.exp(rng.normal()) * np.exp(1j * rng.uniform(-np.pi, np.pi))
            G1 = charges_from(d, t1, om)
            pts = bps_points(d, G1)
            if pts:
                nfound += 1
                worst = max(worst, min(np.max(np.abs(t - t1)) for t in pts))
            else:
                worst = np.inf
    P_('self-test: 4000 random BPS charges Im(omega Pi(t1)); closed-form solver recovers t1 in %d cases, max |t - t1| = %.2e' % (nfound, worst))
    out['selftest'] = dict(n=4000, found=nfound, max_err=float(worst))

    # ---------------------------------------------------------------- cases
    S2 = json.load(open(os.path.join(HERE, '02_scan.json')))
    tests = []
    # control: aligned non-BPS D0-D4 (B-A of the paper); threshold channel D0 + D4 has R = 1
    tests.append(('bicubic', 'B-A aligned non-BPS (192,0,0;0,4,4)', np.array([192, 0, 0, 0, 4, 4.0]), np.array([4j, 4j])))
    for model, psi_list in (('bicubic', [-18.435]), ('deg18', [-85])):
        for r in S2[model]:
            if r.get('none') or r['psi'] not in psi_list or r['aligned'] or not r['stable_plus']:
                continue
            sig = np.sqrt(r['V5'] / 3)
            G = np.array([sig, 0, 0, 0, r['p'][0], r['p'][1]])
            tests.append((model, 'D0-D4 psi=%g s=+1 tau=%.4f (R_D0D4=%.4f)' % (r['psi'], r['tau'], r['R']), G, 1j * np.array(r['Y'])))
    reps = {'B-U': ('bicubic', (-5000, 600, -400, 6, 30, -20), (5.007982, -5.608327, 4.911028, 3.425326)),
            '18-U': ('deg18', (0, -252, -288, -4, 48, -42), (-1.779866, 6.652279, 3.594352, 4.129435))}
    out['elementary'] = {}
    for lab, (model, chg, guess) in reps.items():
        d = DT[model]
        G = np.array(chg, float)
        ptm = refine_mp(d, list(chg), guess)
        ev, Vs, res, _ = spectrum_mp(d, list(chg), ptm)
        pt = [float(v) for v in ptm]
        tstar = np.array([pt[0] + 1j * pt[2], pt[1] + 1j * pt[3]])
        M = np.sqrt(Vs)
        parts, S = elementary_sum(model, G, tstar)
        P_('=' * 90)
        P_(lab, 'charges', G.tolist(), ' t* =', tstar.tolist(), ' V* = %.9f grad residual %.1e' % (Vs, res))
        P_('  c =', [round(float((-1 + np.sqrt(1 + 4 * h)) / 2), 10) for h in ev])
        P_('  M = sqrt(V*) = %.6f   |Z| = %.6f   M/|Z| = %.4f (triangle-inequality upper bound on any R)' % (M, absZ(d, G, tstar), M / absZ(d, G, tstar)))
        P_('  elementary branes:', {k: round(float(v), 4) for k, v in parts.items()}, ' sum = %.6f   R_elem = %.4f' % (S, M / S))
        P_('  regular BPS attractor of the full charge inside the cone:', bool(bps_points(d, G)))
        out['elementary'][lab] = dict(parts={k: float(v) for k, v in parts.items()}, sum=S, R_elem=float(M / S), M=float(M),
                                      absZ=float(absZ(d, G, tstar)), tstar=pt, c=[float((-1 + np.sqrt(1 + 4 * h)) / 2) for h in ev])
        tests.append((model, lab + ' ' + str(chg), G, tstar))
    out['two_body'] = []
    if ONLY:
        prev = json.load(open(os.path.join(HERE, '03_decay.json')))
        out['two_body'] = [r for r in prev['two_body'] if not r['label'].startswith(ONLY)]
        tests = [t for t in tests if t[1].startswith(ONLY)]
    for model, lab, G, tstar in tests:
        d = DT[model]
        P_('-' * 90)
        P_(model, lab)
        for eps in (0.0, 0.3, 1.0):
            r = two_body_search(d, G, tstar, label=lab, eps=eps)
            P_('  eps=%.1f: M = %.6f |Z| = %.6f ; min sum|Z_i| = %.6f  R_2body >= %.4f  (N ok: %s; gradient flows from t* reach the BPS attractors: %s)' % (
                eps, r['M'], r['absZ'], r['sum_min'], r['R_two_body'], r['necessary_ok'], r['flow_ok']))
            P_('     Gamma1 =', np.round(r['Gamma1'], 4).tolist(), ' |Z1(t*)| = %.4f, at its attractor %.4f, min y/y* = %.3f' % (r['Z1'], r['Z1_attr'], r['y_ratio1']))
            P_('     Gamma2 =', np.round(r['Gamma2'], 4).tolist(), ' |Z2(t*)| = %.4f, at its attractor(s) %s, min y/y* = %s' % (r['Z2'], np.round(r['Z2_attr'], 4).tolist(), np.round(r['y_ratio2'], 3).tolist()))
            r['model'] = model
            out['two_body'].append(r)
            json.dump(out, open(os.path.join(HERE, '03_decay.json'), 'w'), indent=1)
