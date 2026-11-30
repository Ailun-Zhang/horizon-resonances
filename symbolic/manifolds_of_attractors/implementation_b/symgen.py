"""Symbolic generation of the perturbative hierarchy for
    D_u(D phi') = grad v /(2 g^2),  g'' = -g |phi'|^2,   flat target metric.
Fields phi_i = sum_{m>=1} eps^m f_{i,m},  g = 1 + sum_{m>=2} eps^m g_m.
Returns, for n = 1..nmax,  J[i][n] = [eps^n] (d_i v /(2 g^2)) - m_i^2 f_{i,n}
(a polynomial in the lower-order symbols) and vser[n] = [eps^n] v(phi).
"""
import sympy as sp

eps = sp.Symbol('eps')


def taylor_poly(v, fields, deg):
    lam = sp.Symbol('lam_')
    e = v.subs({f: lam * f for f in fields}, simultaneous=True)
    e = sp.series(e, lam, 0, deg + 1).removeO()
    return sp.expand(e.subs(lam, 1))


def smul(A, B, nmax):
    C = [sp.Integer(0)] * (nmax + 1)
    for i, a in enumerate(A):
        if a == 0:
            continue
        for j, b in enumerate(B):
            if i + j > nmax:
                break
            if b == 0:
                continue
            C[i + j] += a * b
    return C


def spow_table(S, emax, nmax):
    one = [sp.Integer(1)] + [sp.Integer(0)] * nmax
    tab = [one]
    for _ in range(emax):
        tab.append([sp.expand(c) for c in smul(tab[-1], S, nmax)])
    return tab


def eval_poly(P, fields, tabs, nmax):
    """P: sympy polynomial expr in fields; tabs[i][e] = series of field_i^e."""
    out = [sp.Integer(0)] * (nmax + 1)
    if P == 0:
        return out
    poly = sp.Poly(P, *fields)
    for mon, coef in poly.terms():
        term = [coef] + [sp.Integer(0)] * nmax
        for i, e in enumerate(mon):
            if e:
                term = smul(term, tabs[i][e], nmax)
        out = [o + t for o, t in zip(out, term)]
    return out


def build(v, fields, nmax):
    nf = len(fields)
    vT = taylor_poly(v, fields, nmax + 1)
    hess = [[sp.diff(vT, a, b).subs({f: 0 for f in fields}) for b in fields] for a in fields]
    for a in range(nf):
        for b in range(nf):
            if a != b:
                assert hess[a][b] == 0, 'Hessian must be diagonal at the base point'
    assert all(sp.diff(vT, f).subs({q: 0 for q in fields}) == 0 for f in fields)
    m2 = [hess[a][a] / 2 for a in range(nf)]
    fs = [[sp.Symbol(f'f{i}_{m}') for m in range(nmax + 1)] for i in range(nf)]
    gs = [sp.Symbol(f'g_{m}') for m in range(nmax + 1)]
    F = [[sp.Integer(0)] + fs[i][1:] for i in range(nf)]
    G = [sp.Integer(1), sp.Integer(0)] + gs[2:]
    emax = nmax + 1
    tabs = [spow_table(F[i], emax, nmax) for i in range(nf)]
    # 1/g^2 series
    G2 = smul(G, G, nmax)
    inv = [sp.Integer(1)] + [sp.Integer(0)] * nmax
    for n in range(1, nmax + 1):
        inv[n] = sp.expand(-sum(G2[j] * inv[n - j] for j in range(1, n + 1)))
    J = []
    for i in range(nf):
        Pi = sp.diff(vT, fields[i])
        ser = eval_poly(Pi, fields, tabs, nmax)
        ser = smul(ser, inv, nmax)
        Ji = [None]
        for n in range(1, nmax + 1):
            e = sp.expand(ser[n] / 2 - m2[i] * fs[i][n])
            bad = {fs[q][n] for q in range(nf)} | {gs[n]}
            assert not (e.free_symbols & bad), (i, n)
            Ji.append(e)
        J.append(Ji)
    vser = [sp.expand(c) for c in eval_poly(vT, fields, tabs, nmax)]
    return dict(J=J, vser=vser, m2=m2, fs=fs, gs=gs, vT=vT)


def vhom(vT, fields, xi, n):
    """degree-n homogeneous part of v evaluated at fields = xi."""
    lam = sp.Symbol('lam_')
    e = sp.expand(vT.subs({f: lam * x for f, x in zip(fields, xi)}, simultaneous=True))
    return e.coeff(lam, n)


# ---------------------------------------------------------------- models
def model_flat(gamma0, g1, mu, K=0, lam3=0, kap=0):
    """Morse-Bott model: flat coordinate s, slow X, fast Y in a frame rotating with s.
    v = 1 + 2(1+K s) X^2 + 6 Y^2 + (gamma0+g1 s) X^2 Y + lam3 X^3 + kap s X Y^2 ... (flat metric in s,x,y)"""
    s, x, y = sp.symbols('s x y')
    th = mu * s
    X = x * sp.cos(th) + y * sp.sin(th)
    Y = -x * sp.sin(th) + y * sp.cos(th)
    v = 1 + 2 * (1 + K * s) * X**2 + 6 * Y**2 + (gamma0 + g1 * s) * X**2 * Y + lam3 * X**3
    return v, [s, x, y]


def model_delayed(gam, lam):
    """Paper's three-scalar model, defined through W."""
    x1, x2, y = sp.symbols('x1 x2 y')
    W = 1 + sp.Rational(1, 2) * (x1**2 + x2**2) + y**2 + gam * y * (x1**2 - x2**2) + lam * x1**3
    v = sp.expand(W**2 + sum(sp.diff(W, q)**2 for q in (x1, x2, y)))
    return v, [x1, x2, y]


def model_circ(R0, gamma0, g1, mu):
    """Curved attractor manifold in a flat target: M = circle of radius R0 in the (s, x) plane (centre at x = -R0),
    rho = r - R0 slow, y fast, frame rotating with the angle phi along M, Gamma depending on phi.
    M is not totally geodesic: the flat-flat-slow cubic block is nonzero (second fundamental form)."""
    s, x, y = sp.symbols('s x y')
    r = sp.sqrt((R0 + x)**2 + s**2)
    phi = sp.atan(s / (R0 + x))
    rho = r - R0
    X = rho * sp.cos(mu * phi) + y * sp.sin(mu * phi)
    Y = -rho * sp.sin(mu * phi) + y * sp.cos(mu * phi)
    v = 1 + 2 * X**2 + 6 * Y**2 + (gamma0 + g1 * phi) * X**2 * Y
    return v, [s, x, y]
