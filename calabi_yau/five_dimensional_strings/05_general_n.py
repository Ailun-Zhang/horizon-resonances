"""Check of the general-n statements of the proposition on random three- and
four-modulus cubics:
  (i)   x = 0, Y* critical for V_5 on D = 1, q0 = s*sigma  is a critical point of the 4D potential;
  (ii)  the normalized Hessian is block diagonal; axion block = N(N+s), N = g^{-1} D_ab(p) / (4 sigma);
  (iii) span(Y*, p) is N-invariant with mu^2 + tau mu - (1+tau^2) = 0;
  (iv)  saxion block = {2} + (3/(4 V_5)) * spec( G^{-1} Hess V_5 on D=1 ), identical for both signs of q0.
Run: python -I 05_general_n.py -> 05_general_n.log
"""
import sys, os, itertools, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from scipy.optimize import root
from numcore import dtensor, Dc, Da, Dab, metric, spectrum_mp

log = open(os.path.join(HERE, '05_general_n.log'), 'w')


def P_(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    log.write(s + '\n')


def v5h(d, p, y):
    Dv = Dc(d, y)
    return ((p @ Da(d, y))**2 - Dv * (p @ Dab(d, y) @ p)) / Dv**(4 / 3.0)


def grad_fd(f, y, h=1e-6):
    g = np.zeros(len(y))
    for i in range(len(y)):
        e = np.zeros(len(y)); e[i] = h
        g[i] = (f(y + e) - f(y - e)) / (2 * h)
    return g


rng = np.random.default_rng(5)
results = []
found = 0
trial = 0
while found < 6 and trial < 4000:
    trial += 1
    n = 3 if found < 4 else 4
    # normal form r^3 - r |z|^2 + C(z) + small generic perturbation, in coordinates (r, z_1..z_{n-1})
    kap = {}
    kap[(0, 0, 0)] = 6.0
    for A in range(1, n):
        kap[(0, A, A)] = -2.0
    for key in itertools.combinations_with_replacement(range(1, n), 3):
        kap[key] = float(rng.normal() * 3)
    d = dtensor(kap, n)
    p = rng.normal(size=n)
    f = lambda z: v5h(d, p, np.concatenate(([1.0], z)))
    sol = root(lambda z: grad_fd(f, z), rng.normal(size=n - 1) * 0.25, tol=1e-13)
    if not sol.success:
        continue
    y = np.concatenate(([1.0], sol.x))
    if Dc(d, y) <= 0 or np.min(np.linalg.eigvalsh(metric(d, y))) <= 0:
        continue
    Y = y / Dc(d, y)**(1 / 3.0)
    if np.linalg.norm(np.cross(Y, p) if n == 3 else Y / np.linalg.norm(Y) - np.sign(Y @ p) * p / np.linalg.norm(p)) < 1e-3:
        continue
    P5 = p @ Da(d, Y)
    V5 = P5**2 - p @ Dab(d, Y) @ p
    if V5 <= 0:
        continue
    sig = np.sqrt(V5 / 3)
    tau = P5 / sig
    g = metric(d, Y)
    N = np.linalg.inv(g) @ Dab(d, p) / (4 * sig)
    mu = np.sort(np.linalg.eigvals(N).real)
    # invariant plane
    B = np.stack((Y, p), axis=1)
    coef = np.linalg.lstsq(B, N @ B, rcond=None)
    resid = np.linalg.norm(N @ B - B @ coef[0])
    mu_plane = np.sort(np.linalg.eigvals(coef[0]).real)
    mu_pred = np.sort([(-tau + sg * np.sqrt(5 * tau**2 + 4)) / 2 for sg in (1, -1)])
    # 5D Hessian of V_5 restricted to D = 1 (tangent vectors u with dD.u = 0), metric G = 2 g on tangent
    fh = lambda yy: v5h(d, p, yy)
    H5 = np.zeros((n, n))
    h = 1e-4
    for i in range(n):
        for j in range(n):
            ei = np.zeros(n); ei[i] = h
            ej = np.zeros(n); ej[j] = h
            H5[i, j] = (fh(Y + ei + ej) - fh(Y + ei - ej) - fh(Y - ei + ej) + fh(Y - ei - ej)) / (4 * h * h)
    # tangent basis
    dD = Da(d, Y)
    U, S_, Vt = np.linalg.svd(dD.reshape(1, -1))
    Tb = Vt[1:].T                                  # n x (n-1), orthonormal, dD.Tb = 0
    Hs = Tb.T @ H5 @ Tb
    Gs = Tb.T @ (2 * g) @ Tb
    shape = np.sort(np.linalg.eigvals(np.linalg.inv(Gs) @ Hs).real) * 3 / (4 * V5)
    rec = dict(n=n, tau=float(tau), mu=mu.tolist(), plane_resid=float(resid),
               mu_plane=mu_plane.tolist(), mu_pred=mu_pred.tolist(), shape_pred=shape.tolist())
    ok = True
    for s in (+1, -1):
        ch = [s * sig] + [0.0] * n + [0.0] + list(p)
        ev, Vs, res, Hn = spectrum_mp(d, ch, [0.0] * n + list(Y), dps=30)
        pred = np.sort(np.concatenate(([2.0], shape, mu * (mu + s))))
        dev = float(np.max(np.abs(pred - np.array(ev))))
        offblock = float(max(abs(Hn[i, j]) for i in range(n) for j in range(n, 2 * n)))
        rec['s%+d' % s] = dict(h_direct=ev, h_pred=pred.tolist(), maxdev=dev, grad_res=res, offblock=offblock,
                               Vstar_minus_2sig2=float(Vs - 2 * sig**2))
        ok = ok and res < 1e-8
    if not ok:
        continue
    found += 1
    results.append(rec)
    P_('-' * 80)
    P_('n = %d  tau = %.6f   mu(N) = %s' % (n, tau, np.round(mu, 6).tolist()))
    P_('  invariant plane span(Y*,p): residual %.1e ; mu on plane %s ; predicted roots of mu^2+tau mu-(1+tau^2): %s' % (
        resid, np.round(mu_plane, 8).tolist(), np.round(mu_pred, 8).tolist()))
    for s in (+1, -1):
        r = rec['s%+d' % s]
        P_('  s=%+d: grad residual %.1e, off-block %.1e, V*-2sigma^2 = %.1e' % (s, r['grad_res'], r['offblock'], r['Vstar_minus_2sig2']))
        P_('        h direct   :', np.round(r['h_direct'], 7).tolist())
        P_('        h predicted:', np.round(r['h_pred'], 7).tolist(), ' max dev %.1e' % r['maxdev'])
json.dump(results, open(os.path.join(HERE, '05_general_n.json'), 'w'), indent=1)
