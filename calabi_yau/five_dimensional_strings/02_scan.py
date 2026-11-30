"""Scans of pure D0-D4 charges, D4 class on rays p = (cos psi, sin psi).
For every ray: all critical points Y* of V_5 = 2 G_ab p^a p^b on D = 1 inside the Kaehler cone,
c_eff/6, tau, the four exponents for both signs of q0 (closed form AND direct numerical Hessian
of the 4D potential built from K and W), stability, and the decay ratio R against
D0 + BPS D4 on effective classes + anti-BPS D4 on anti-effective classes.
Run: python -I 02_scan.py   -> 02_scan.json, 02_scan_<model>.csv, 02_scan.log
"""
import sys, os, json, csv
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from scipy.optimize import brentq
from numcore import DT, EFF, NAMES, Dc, Da, Dab, spectrum_mp, c_of_h


def v5_hom(d, p, y):
    """degree-0 extension of V_5: [ (p.dD)^2 - D D_ab p p ] / D^{4/3}."""
    Dv = Dc(d, y)
    P = p @ Da(d, y)
    return (P**2 - Dv * (p @ Dab(d, y) @ p)) / Dv**(4.0 / 3)


def dv5_dphi(d, p, ph):
    """analytic d/dphi of v5_hom along y = (cos phi, sin phi); ph may be an array."""
    ph = np.atleast_1d(np.asarray(ph, float))
    y = np.stack((np.cos(ph), np.sin(ph)))
    u = np.stack((-np.sin(ph), np.cos(ph)))
    Dv = np.einsum('abc,ai,bi,ci->i', d, y, y, y) / 6
    Dav = np.einsum('abc,bi,ci->ai', d, y, y) / 2
    Pv = np.einsum('a,ai->i', p, Dav)
    Piv = np.einsum('abc,a,b,ci->i', d, p, p, y)
    m = np.einsum('abc,b,ci->ai', d, p, y)                 # dP/dy_a
    nvec = np.einsum('abc,b,c->a', d, p, p)                # dPi/dy_a
    grad = (2 * Pv * m - Dav * Piv - Dv * nvec[:, None]) / Dv**(4.0 / 3)         - (4.0 / 3) * (Pv**2 - Dv * Piv) * Dav / Dv**(7.0 / 3)
    return np.einsum('ai,ai->i', grad, u)


def crit_points(d, p, ngrid=40001):
    """critical points of v5 on the open Kaehler cone y1,y2>0, y=(cos phi, sin phi)."""
    eps = 1e-7
    phis = np.linspace(eps, np.pi / 2 - eps, ngrid)
    f = lambda ph: v5_hom(d, p, np.array([np.cos(ph), np.sin(ph)]))
    df = lambda ph: float(dv5_dphi(d, p, ph)[0])
    vals = dv5_dphi(d, p, phis)
    roots = []
    for i in range(len(vals) - 1):
        if vals[i] == 0 or vals[i] * vals[i + 1] < 0:
            r = brentq(df, phis[i], phis[i + 1], xtol=1e-15, rtol=1e-15)
            roots.append(r)
    return roots, f


def closed_exponents(T):
    """two-modulus closed form: T = sign(q0) * tau. Returns h list [vol, shape, ax+, ax-]."""
    m = [(-T + sg * np.sqrt(5 * T * T + 4)) / 2 for sg in (1, -1)]
    return [2.0, (7 - 3 * T * T) / 2, m[0] * (m[0] + 1), m[1] * (m[1] + 1)]


def refine_Y(d, p, phi):
    """Newton refinement of the critical direction using analytic condition
    M(2 P Y - p) = lambda dD(Y), i.e. cross product of grad V5_hom tangent = 0 (done by brentq already)."""
    y = np.array([np.cos(phi), np.sin(phi)])
    return y / Dc(d, y)**(1.0 / 3)


def analyse_ray(model, psi_deg, direct=True, ngrid=40001):
    d = DT[model]
    psi = np.deg2rad(psi_deg)
    p = np.array([np.cos(psi), np.sin(psi)])
    gens = EFF[model]
    alpha = np.linalg.solve(gens.T, p)           # p = alpha_i e_i
    roots, f = crit_points(d, p, ngrid)
    rows = []
    for ph in roots:
        Y = refine_Y(d, p, ph)
        P = p @ Da(d, Y)
        V5 = P**2 - (p @ Dab(d, Y) @ p)
        sig = np.sqrt(V5 / 3)
        tau = P / sig
        aligned = abs(Y[0] * p[1] - Y[1] * p[0]) < 1e-7
        # constituents: D4 on effective generators (BPS mass ~ e_i.dD(Y)), anti-D4 for negative alpha_i
        mgen = gens @ Da(d, Y)
        SD4 = float(np.sum(np.abs(alpha) * mgen))
        r5 = 3 * sig / SD4                         # 5D: non-BPS tension / piecewise-calibrated tension
        R = 4 * sig / (sig + SD4)                  # 4D: sqrt(V*) / (|Z_D0| + sum |Z_D4,i|)
        RK = 4 * sig / (sig + float(np.sum(np.abs(p) * Da(d, Y))))   # same with Kaehler-cone generators
        row = dict(model=model, psi=psi_deg, p=p.tolist(), alpha=dict(zip(NAMES[model], alpha.tolist())),
                   effective=bool(np.all(alpha >= -1e-12)), anti_effective=bool(np.all(alpha <= 1e-12)),
                   Y=Y.tolist(), Y_ratio=float(Y[1] / Y[0]), V5=float(V5), ceff_over_6=float(sig**3), tau=float(tau),
                   aligned=bool(aligned), V5_shape_min=bool((7 - 3 * tau**2) > 0) if not aligned else True,
                   r5=float(r5), R=float(R), R_kahler_basis=float(RK))
        for s in (+1, -1):
            T = s * tau
            if aligned:
                hcl = [2.0, 2.0] + ([2.0, 2.0] if T < 0 else [6.0, 0.0])
            else:
                hcl = closed_exponents(T)
            key = 'plus' if s > 0 else 'minus'
            row['h_closed_' + key] = hcl
            row['c_closed_' + key] = sorted(c_of_h(h) for h in hcl)
            row['stable_' + key] = bool(min(hcl) > 1e-9)
            row['status_' + key] = 'min' if min(hcl) > 1e-9 else ('flat' if min(hcl) > -1e-9 else 'sad')
            row['a_' + key] = float((T - 1) / 4)
            if direct:
                ch = [s * sig, 0.0, 0.0, 0.0, p[0], p[1]]
                ev, Vs, res, _ = spectrum_mp(d, ch, [0, 0, Y[0], Y[1]])
                row['h_direct_' + key] = ev
                row['c_direct_' + key] = [c_of_h(h) for h in ev]
                row['grad_res_' + key] = res
                row['dev_closed_direct_' + key] = float(max(abs(u - v) for u, v in zip(sorted(hcl), ev)))
                row['Vstar_minus_2sig2_' + key] = float(Vs - 2 * sig**2)
        rows.append(row)
    return rows


def fmt(v, n=4):
    return ('%.' + str(n) + 'f') % v


if __name__ == '__main__':
    out = {}
    log = open(os.path.join(HERE, '02_scan.log'), 'w')
    def P_(*a):
        s = ' '.join(str(x) for x in a)
        print(s)
        log.write(s + '\n')
    # psi in (-90, 0): p^1 > 0 > p^2.  (p -> -p is charge conjugation: tau -> -tau, chiralities swap.)
    # The second quadrant is its image.  Rays inside the Kaehler cone (0 < psi < 90) are included as a control.
    psis = {'bicubic': [-85, -80, -75, -70, -65, -60, -55, -50, -45, -40, -35, -30, -25, -20, -18.435, -15, -10, -5,
                        15, 45, 75],
            'deg18': [-88, -85, -80, -75, -73, -71.565, -70, -65, -60, -50, -45, -40, -30, -20, -10, -5,
                      95, 100, 105, 108.435, 110, 120, 135, 150, 165, 175,
                      15, 45, 75]}
    for model in ('bicubic', 'deg18'):
        allrows = []
        P_('=' * 100)
        P_(model, ' effective-cone generators', NAMES[model], EFF[model].tolist())
        P_('psi   class            Y2/Y1    c_eff/6   tau      | s=+: c (sorted)                 stab | s=-: c (sorted)                 stab |  r5      R    R_Kbas  maxdev')
        for psi in psis[model]:
            rows = analyse_ray(model, psi)
            if not rows:
                P_('%7.3f  no critical point of V_5 in the Kaehler cone' % psi)
                allrows.append(dict(model=model, psi=psi, none=True))
            for r in rows:
                cls = 'nef' if (r['p'][0] >= 0 and r['p'][1] >= 0) else ('eff' if r['effective'] else ('anti-eff' if r['anti_effective'] else 'non-eff'))
                if r['aligned']:
                    cls += '/aligned'
                cs = lambda k: '(' + ','.join(fmt(c) for c in r['c_direct_' + k]) + ')'
                dev = max(r['dev_closed_direct_plus'], r['dev_closed_direct_minus'])
                P_('%7.3f %-14s %8.4f %9.5f %8.4f | %-32s %-4s | %-32s %-4s | %6.4f %6.4f %6.4f  %.1e' % (
                    psi, cls, r['Y_ratio'], r['ceff_over_6'], r['tau'], cs('plus'), r['status_plus'],
                    cs('minus'), r['status_minus'], r['r5'], r['R'], r['R_kahler_basis'], dev))
                allrows.append(r)
        out[model] = allrows
    json.dump(out, open(os.path.join(HERE, '02_scan.json'), 'w'), indent=1)
    log.close()
