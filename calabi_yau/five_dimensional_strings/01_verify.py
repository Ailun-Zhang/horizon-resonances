"""Symbolic proofs + independent re-verification of the earlier reading.
Run: python -I 01_verify.py   (writes 01_verify.log by tee, 01_verify.json)
"""
import sys, json, random, itertools, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp, mpmath as mp
from cubic4d import Model, BICUBIC, DEG18, cubic_from_kappa, c_of_h
mp.mp.dps = 40
out = {}

# ---------------------------------------------------------------- A. exact potential for D0-D4 charges
def claim(Mod, Dfun, n):
    x, y, p, q0 = Mod.x, Mod.y, Mod.p, Mod.q0
    Dy = Dfun(y)
    Da = [sp.diff(Dy, v) for v in y]
    Dab = sp.Matrix(n, n, lambda i, j: sp.diff(Dy, y[i], y[j]))
    P = sum(p[i] * Da[i] for i in range(n))
    Pi = sum(Dab[i, j] * p[i] * p[j] for i in range(n) for j in range(n))
    Mm = sp.Matrix(n, n, lambda i, j: sp.diff(Dfun(p), p[i], p[j]))     # M_ab = d_abc p^c
    xv = sp.Matrix(x)
    qhat = Mm * xv
    q0hat = q0 + (xv.T * Mm * xv)[0] / 2
    return (q0hat**2 + P**2 - Dy * Pi) / (2 * Dy) + (qhat.T * Mod.g.inv() * qhat)[0] / (8 * Dy)


print("A. exact D0-D4 potential: V(x,y) = [(q0+p.dD(x))^2 + P^2 - D Pi]/(2D) + qhat g^-1 qhat/(8D)", flush=True)
for name, Dfun in [('bicubic', BICUBIC), ('degree 18', DEG18)]:
    Mod = Model(Dfun, simplify=False)
    V = Mod.V.subs({Mod.p0: 0, Mod.q[0]: 0, Mod.q[1]: 0})
    diff = sp.cancel(sp.together(V - claim(Mod, Dfun, 2)))
    print("  %s: symbolic difference (all x, y, p, q0) =" % name, diff, flush=True)
    out['A_exact_potential_' + name] = str(diff)

print("A2. random cubics with n = 2,3,4 moduli: independent numpy implementation (numcore.V_of) vs formula", flush=True)
import numpy as np
from numcore import dtensor, V_of, Dc, Da as Da_n, Dab as Dab_n, metric
rng = np.random.default_rng(11)
mx = 0.0
ntest = 0
for n in (2, 3, 4):
    for _ in range(200):
        kap = {key: float(rng.integers(-4, 7)) for key in itertools.combinations_with_replacement(range(n), 3)}
        kap[(0, 0, 0)] = 40.0
        dd = dtensor(kap, n)
        yv = np.concatenate(([rng.uniform(3, 5)], rng.uniform(0.05, 0.4, n - 1)))
        gm = metric(dd, yv)
        if np.min(np.linalg.eigvalsh(gm)) <= 0:
            continue
        xv = rng.normal(size=n)
        pv = rng.normal(size=n)
        q0v = rng.normal()
        ch = np.concatenate(([q0v], np.zeros(n), [0.0], pv))
        Vd = V_of(dd, ch, xv, yv)
        Dv = Dc(dd, yv)
        Pv = pv @ Da_n(dd, yv)
        Piv = pv @ Dab_n(dd, yv) @ pv
        Mv = Dab_n(dd, pv)
        qh = Mv @ xv
        Vf = ((q0v + 0.5 * xv @ Mv @ xv)**2 + Pv**2 - Dv * Piv) / (2 * Dv) + qh @ np.linalg.inv(gm) @ qh / (8 * Dv)
        mx = max(mx, abs(Vd - Vf) / abs(Vd))
        ntest += 1
print("  %d random (cubic, point, charge) samples with positive metric, max relative |V - Vclaim| = %.2e" % (ntest, mx), flush=True)
out['A_random_cubics_n234_max_rel_diff'] = mx
out['A_random_cubics_n234_samples'] = ntest

# ---------------------------------------------------------------- B. two-modulus closed forms
print("B. two-modulus closed forms in T = s*tau; match to (D.59)-(D.61) at chi=-1, a=(T-1)/4")
T = sp.symbols('T', real=True)
a = (T - 1) / 4
A = 2 + sp.Rational(16, 3) * a * (1 + a)
e = sp.Rational(4, 3) * a * (1 + 7 * a)
beta = -12 * a * (1 + 2 * a)
kappa2 = sp.Rational(128, 9) * a**2 * (1 + a) * (1 - 2 * a)
chi = -1
tr_E = sp.expand(A + 2 + 2 * e + beta * chi)
det_E = sp.expand(A * (2 + 2 * e + beta * chi) - kappa2)
mroots = [(-T + sg * sp.sqrt(5 * T**2 + 4)) / 2 for sg in (1, -1)]
hp, hm = [sp.expand(mm * (mm + 1)) for mm in mroots]
print("  trace: (D.59) block - [h+ + h-] =", sp.simplify(tr_E - (hp + hm)))
print("  det  : (D.59) block - [h+ h-]   =", sp.simplify(det_E - sp.expand(hp * hm)))
print("  third eigenvalue 2 - beta*chi =", sp.factor(sp.expand(2 - beta * chi)), " (claim (7-3T^2)/2)")
Delta = -4 * (1 + 2 * a) * ((1 + chi) * (8 * a**2 + 4 * a - 1) * (12 * a**2 + 6 * a + 1)
                            + (1 - chi) * (1 + 4 * a) * (8 * a**2 + 4 * a + 1) * (12 * a**2 + 6 * a - 1))
print("  Delta(a,chi=-1) =", sp.factor(sp.expand(Delta)))
out['B_trace_diff'] = str(sp.simplify(tr_E - (hp + hm)))
out['B_det_diff'] = str(sp.simplify(det_E - sp.expand(hp * hm)))
out['B_third'] = str(sp.factor(sp.expand(2 - beta * chi)))
out['B_Delta_chi_m1'] = str(sp.factor(sp.expand(Delta)))

# ---------------------------------------------------------------- C. re-verification of the earlier numbers
print("C. bicubic pure D0-D4 (direct differentiation of K and W, 40 digits)")
MB = Model(BICUBIC, simplify=False)


def analyse(Mod, ch, guess, label):
    pt = Mod.refine(ch, guess)
    s = Mod.spectrum(ch, pt)
    cs = [c_of_h(h) for h in s['h']]
    print("  %s\n    point=%s\n    V*=%s  |Z|^2/V=%s  residual=%s\n    h=%s\n    c=%s" % (
        label, [mp.nstr(v, 14) for v in pt], mp.nstr(s['V'], 14), mp.nstr(s['Z2overV'], 12), mp.nstr(s['residual'], 3),
        [mp.nstr(h, 12) for h in s['h']], [mp.nstr(c, 12) for c in cs]))
    return pt, s, cs


res = {}
for ch, gs in [((10, 0, 0, 0, 3, -1), (0, 0, 2.0, 0.6)), ((-10, 0, 0, 0, 3, -1), (0, 0, 2.0, 0.6)),
               ((10, 0, 0, 0, 3, -2), (0, 0, 2.0, 0.5)), ((-10, 0, 0, 0, 3, -2), (0, 0, 2.0, 0.5))]:
    pt, s, cs = analyse(MB, ch, gs, "charges (q0,q1,q2;p0,p1,p2)=%s" % (ch,))
    y1, y2 = pt[2], pt[3]
    Dv = mp.mpf(3) / 2 * y1 * y2 * (y1 + y2)
    D1 = mp.mpf(3) / 2 * y2 * (2 * y1 + y2)
    D2 = mp.mpf(3) / 2 * y1 * (y1 + 2 * y2)
    Pn = ch[4] * D1 + ch[5] * D2
    Pin = 3 * y2 * ch[4]**2 + 6 * (y1 + y2) * ch[4] * ch[5] + 3 * y1 * ch[5]**2
    V5h = (Pn**2 - Dv * Pin) / Dv**(mp.mpf(4) / 3)           # V_5(Y), Y = y/D^(1/3)
    sig = mp.sqrt(V5h / 3)
    tau = Pn / Dv**(mp.mpf(2) / 3) / sig
    sgn = 1 if ch[0] > 0 else -1
    Tn = sgn * tau
    Vpred = mp.mpf(2) / 3 * (3 * mp.mpf(ch[0])**2)**mp.mpf('0.25') * V5h**mp.mpf('0.75')
    hpred = sorted([mp.mpf(2), (7 - 3 * Tn**2) / 2] + [mm * (mm + 1) for mm in
                                                    [(-Tn + sg * mp.sqrt(5 * Tn**2 + 4)) / 2 for sg in (1, -1)]])
    BPSsum = (abs(ch[0]) + abs(ch[4]) * D1 + abs(ch[5]) * D2) / mp.sqrt(8 * Dv)
    dev = max(abs(u - v) for u, v in zip(hpred, s['h']))
    print("    Y*=%s tau=%s  a=(s tau-1)/4=%s  V*pred-V*=%s  vol^(4/3)-3q0^2/V5=%s  c_eff/6=%s" % (
        [mp.nstr(v / Dv**(mp.mpf(1) / 3), 10) for v in (y1, y2)], mp.nstr(tau, 12), mp.nstr((Tn - 1) / 4, 12),
        mp.nstr(Vpred - s['V'], 3), mp.nstr(Dv**(mp.mpf(4) / 3) - 3 * ch[0]**2 / V5h, 3), mp.nstr(sig**3, 10)))
    print("    closed-form h:", [mp.nstr(h, 12) for h in hpred], " max dev:", mp.nstr(dev, 3))
    print("    M=sqrt(V*)=%s  sum|Z_i|[D0 + D4(p1 J1) + anti-D4(|p2| J2)]=%s  R=%s" % (
        mp.nstr(mp.sqrt(s['V']), 10), mp.nstr(BPSsum, 10), mp.nstr(mp.sqrt(s['V']) / BPSsum, 10)))
    res[str(ch)] = dict(point=[mp.nstr(v, 20) for v in pt], V=mp.nstr(s['V'], 20), h=[mp.nstr(h, 16) for h in s['h']],
                        c=[mp.nstr(c, 16) for c in cs], tau=mp.nstr(tau, 16), a=mp.nstr((Tn - 1) / 4, 16),
                        h_closed_maxdev=mp.nstr(dev, 3), M=mp.nstr(mp.sqrt(s['V']), 12), BPSsum=mp.nstr(BPSsum, 12),
                        R=mp.nstr(mp.sqrt(s['V']) / BPSsum, 12), Z2overV=mp.nstr(s['Z2overV'], 16))
out['C'] = res

print("D. paper representatives B-U and 18-U (App. E.2)")
M18 = Model(DEG18, simplify=False)
rep = {}
for Mod, ch, gs, lab in [(MB, (-5000, 600, -400, 6, 30, -20), (5.007982, -5.608327, 4.911028, 3.425326), 'B-U'),
                         (M18, (0, -252, -288, -4, 48, -42), (-1.779866, 6.652279, 3.594352, 4.129435), '18-U')]:
    pt, s, cs = analyse(Mod, ch, gs, lab)
    rep[lab] = dict(charges=ch, point=[mp.nstr(v, 25) for v in pt], V=mp.nstr(s['V'], 20),
                    Z2overV=mp.nstr(s['Z2overV'], 16), c=[mp.nstr(c, 14) for c in cs])
out['D'] = rep
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '01_verify.json'), 'w'), indent=1)
