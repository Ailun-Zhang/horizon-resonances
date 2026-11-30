"""Independent engine: exact 3-jet of the N=2 black-hole potential of a cubic
prepotential at a point, by truncated power series over QQ(params).

Conventions (paper App. D): K=-log 8D(y), W=q0+q_a t^a+p^a D_a(t)-p^0 D(t),
V=e^K(|W|^2+g^{ab}DW_a conj DW_b), real metric G=g(+)g on (x,y),
H=G^{-1}Hess V/(2Q^2), Gamma=nabla^3 V/(20 Q^2).
"""
import itertools
import sympy as sp
from sympy.polys.rings import ring
from sympy import QQ

ORDER = 3


def jet(Dexpr, Y, params, q0, q, p, p0, x0, y0):
    """Return dict with V0, grad(list 2n), Hess(2n x 2n), T (dict of sorted
    index triples), g (n x n), dg[c][a][b]=d_{y^c} g_ab ; all sympy exprs.
    Coordinates ordered (x^1..x^n, y^1..y^n)."""
    n = len(Y)
    K = QQ.frac_field(*params) if params else QQ
    names = ['e'] + ['dx%d' % i for i in range(n)] + ['dy%d' % i for i in range(n)]
    R, *gens = ring(names, K)
    e = gens[0]; dx = gens[1:1 + n]; dy = gens[1 + n:]

    def k(expr):
        return R.ground_new(K.from_sympy(sp.sympify(expr)))

    def tr(pl):
        return R.from_dict({m: c for m, c in pl.items() if m[0] <= ORDER})

    def mul(a, b):
        return tr(a * b)

    # complex numbers as pairs
    class C:
        def __init__(s, re, im): s.re, s.im = re, im
        def __add__(s, o): return C(s.re + o.re, s.im + o.im)
        def __mul__(s, o): return C(mul(s.re, o.re) - mul(s.im, o.im), mul(s.re, o.im) + mul(s.im, o.re))
        def scale(s, r): return C(mul(s.re, r), mul(s.im, r))

    yv = [k(y0[i]) + e * dy[i] for i in range(n)]
    tv = [C(k(x0[i]) + e * dx[i], yv[i]) for i in range(n)]

    def ev_real(expr):
        P = sp.Poly(sp.expand(expr), *Y)
        tot = R.zero
        for mon, c in P.terms():
            term = k(c)
            for i, m in enumerate(mon):
                for _ in range(m):
                    term = mul(term, yv[i])
            tot += term
        return tot

    def ev_cplx(expr):
        P = sp.Poly(sp.expand(expr), *Y)
        tot = C(R.zero, R.zero)
        for mon, c in P.terms():
            term = C(k(c), R.zero)
            for i, m in enumerate(mon):
                for _ in range(m):
                    term = term * tv[i]
            tot = tot + term
        return tot

    Da = [sp.diff(Dexpr, a) for a in Y]
    Bab = [[sp.diff(Dexpr, a, b) for b in Y] for a in Y]
    Dy = ev_real(Dexpr)
    Day = [ev_real(d) for d in Da]
    # 1/D series
    zero_m = tuple([0] * (2 * n + 1))
    D0 = Dy.get(zero_m, K.zero)
    delta = (Dy - R.ground_new(D0)) * R.ground_new(1 / D0)
    invD = R.one; pw = R.one
    for j in range(1, ORDER + 1):
        pw = mul(pw, -delta); invD += pw
    invD = invD * R.ground_new(1 / D0)
    # B = B0 + e B1 ; Neumann series
    sub0 = dict(zip(Y, y0))
    B0 = sp.Matrix(n, n, lambda a, b: Bab[a][b].subs(sub0))
    B0i = B0.inv().applyfunc(sp.cancel)
    B0iR = [[k(B0i[a, b]) for b in range(n)] for a in range(n)]
    By = [[ev_real(Bab[a][b]) for b in range(n)] for a in range(n)]
    B1 = [[By[a][b] - k(B0[a, b]) for b in range(n)] for a in range(n)]

    def mm(A, Bm):
        return [[sum((mul(A[a][c], Bm[c][b]) for c in range(n)), R.zero) for b in range(n)] for a in range(n)]
    X = mm(B0iR, B1)  # O(e)
    Binv = [row[:] for row in B0iR]
    term = B0iR
    for j in range(1, ORDER + 1):
        term = mm(X, term)
        sgn = -1 if j % 2 else 1
        Binv = [[Binv[a][b] + sgn * term[a][b] for b in range(n)] for a in range(n)]
    ginv = [[mul(R(-4) * Dy, Binv[a][b]) + R(2) * mul(yv[a], yv[b]) for b in range(n)] for a in range(n)]

    # superpotential
    Wexpr = q0 + sum(q[a] * Y[a] for a in range(n)) + sum(p[a] * Da[a] for a in range(n)) - p0 * Dexpr
    Wc = ev_cplx(Wexpr)
    Wa = [ev_cplx(sp.diff(Wexpr, a)) for a in Y]
    # K_a = i D_a/(2D)
    DW = []
    for a in range(n):
        ka = mul(Day[a], invD) * K.from_sympy(sp.Rational(1, 2))
        # i*ka*W = i*ka*(re+i im) = -ka*im + i ka*re
        DW.append(C(Wa[a].re - mul(ka, Wc.im), Wa[a].im + mul(ka, Wc.re)))
    S = mul(Wc.re, Wc.re) + mul(Wc.im, Wc.im)
    for a in range(n):
        for b in range(n):
            S += mul(ginv[a][b], mul(DW[a].re, DW[b].re) + mul(DW[a].im, DW[b].im))
    V = mul(S, invD) * K.from_sympy(sp.Rational(1, 8))

    d = dx + dy
    N = 2 * n
    out = {}
    def ts(c):
        return sp.factor(K.to_sympy(c)) if params else sp.Rational(str(c))
    out['V0'] = ts(V.get(zero_m, K.zero))
    grad = [sp.Integer(0)] * N; Hess = sp.zeros(N, N); T = {}
    for mon, c in V.items():
        deg = mon[0]; idx = []
        for i, m in enumerate(mon[1:]):
            idx += [i] * m
        assert len(idx) == deg
        cs = ts(c)
        if deg == 1:
            grad[idx[0]] = cs
        elif deg == 2:
            i, j = idx
            if i == j: Hess[i, i] = 2 * cs
            else: Hess[i, j] = cs; Hess[j, i] = cs
        elif deg == 3:
            mult = sp.Integer(1)
            for i in set(idx): mult *= sp.factorial(idx.count(i))
            T[tuple(idx)] = cs * mult  # third partial derivative
    out['grad'] = grad; out['Hess'] = Hess; out['T'] = T
    # metric and derivatives
    Kp = -sp.log(Dexpr)
    g = sp.Matrix(n, n, lambda a, b: sp.Rational(1, 4) * sp.diff(Kp, Y[a], Y[b]))
    out['g'] = g.subs(sub0).applyfunc(sp.cancel)
    out['dg'] = [g.diff(Y[c]).subs(sub0).applyfunc(sp.cancel) for c in range(n)]
    out['n'] = n
    return out


def covariant(J, subs=None, numeric=None):
    """Build G, Christoffels, nabla^3 V as numeric/sympy arrays.
    subs: dict of param substitutions; numeric: digits -> mpmath evaluation."""
    n = J['n']; N = 2 * n
    f = (lambda z: sp.sympify(z).subs(subs)) if subs else (lambda z: sp.sympify(z))
    if numeric:
        g0 = f
        f = lambda z: sp.N(g0(z), numeric)
    else:
        g1 = f
        f = lambda z: sp.simplify(g1(z))
    g = J['g'].applyfunc(f)
    G = sp.zeros(N, N)
    G[:n, :n] = g; G[n:, n:] = g
    # dG[k][i][j] = d_k G_ij ; only k in y-block
    dG = [sp.zeros(N, N) for _ in range(N)]
    for c in range(n):
        m = J['dg'][c].applyfunc(f)
        dG[n + c][:n, :n] = m; dG[n + c][n:, n:] = m
    Ginv = G.inv()
    if not numeric: Ginv = Ginv.applyfunc(sp.simplify)
    # Chr[m][i][j] = Gamma^m_ij
    low = [[[sp.Rational(1, 2) * (dG[i][kk, j] + dG[j][kk, i] - dG[kk][i, j]) for j in range(N)] for i in range(N)] for kk in range(N)]
    Chr = [[[sum(Ginv[m, kk] * low[kk][i][j] for kk in range(N)) for j in range(N)] for i in range(N)] for m in range(N)]
    H = J['Hess'].applyfunc(f)
    T3 = {}
    def Tget(i, j, kk):
        key = tuple(sorted((i, j, kk)))
        return f(J['T'].get(key, 0))
    for i, j, kk in itertools.combinations_with_replacement(range(N), 3):
        val = Tget(i, j, kk)
        for m in range(N):
            val -= Chr[m][i][j] * H[m, kk] + Chr[m][i][kk] * H[m, j] + Chr[m][j][kk] * H[m, i]
        T3[(i, j, kk)] = val if numeric else sp.simplify(val)
    return dict(G=G, Ginv=Ginv, H=H, T3=T3, Chr=Chr, V0=f(J['V0']), grad=[f(z) for z in J['grad']])


def contract3(T3, a, b, c):
    N = len(a); tot = 0
    for i in range(N):
        if a[i] == 0: continue
        for j in range(N):
            if b[j] == 0: continue
            for kk in range(N):
                if c[kk] == 0: continue
                tot += a[i] * b[j] * c[kk] * T3[tuple(sorted((i, j, kk)))]
    return tot
