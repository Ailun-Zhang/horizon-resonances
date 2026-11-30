"""Exact extremal hierarchy (k = 0) in u = rho/(rho+Q):  theta(theta+1) phi = grad v/(2 g^2),
theta(theta-1) g = -g (theta phi)^2, constraint v = (g - theta g)^2 + g^2 (theta phi)^2, theta = u d/du.
Profiles are polynomials in u and ell = log u with rational coefficients.
Gives the endpoint p(xi) on M, the slow amplitude A(xi) (z = u/g, g(0) = 1), and the predicted
coefficient C = -(4/9) ||Gamma_p(A,A)||^2 order by order in eps (Q = 1).
Usage: python extremal_sym.py <config>"""
import sys
import sympy as sp
import symgen, thermal_num as T

u, ell, eps = sp.symbols('u ell eps')
ZERO = sp.Poly(0, u, ell, domain='QQ')

def P(e):
    return sp.Poly(e, u, ell, domain='QQ')

def theta(p):
    return P(u * sp.diff(p.as_expr(), u) + sp.diff(p.as_expr(), ell))

def at1(p):
    return p.as_expr().subs({u: 1, ell: 0})

def solve_channel(Jp, a, b, c):
    """solve  (a(n) + b(n) d + d^2) q_n = J_n  for each power u^n (d = d/d ell);
    a, b functions of n.  Returns particular solution Poly."""
    out = sp.Integer(0)
    Je = Jp.as_expr()
    if Je == 0:
        return ZERO
    pj = sp.Poly(Je, u)
    for (n,), cn in pj.terms():
        r = sp.Poly(cn, ell)
        an, bn = a(n), b(n)
        coeffs = r.all_coeffs()[::-1]  # low -> high
        d = len(coeffs) - 1
        if an != 0:
            q = [sp.Integer(0)] * (d + 3)
            for j in range(d, -1, -1):
                q[j] = (coeffs[j] - bn * (j + 1) * q[j + 1] - (j + 2) * (j + 1) * q[j + 2]) / an
        else:
            assert bn != 0
            # bn q' + q'' = r ; unknown w = q'
            w = [sp.Integer(0)] * (d + 2)
            for j in range(d, -1, -1):
                w[j] = (coeffs[j] - (j + 1) * w[j + 1]) / bn
            q = [sp.Integer(0)] + [w[j] / (j + 1) for j in range(d + 1)]
        out += u**n * sum(qj * ell**j for j, qj in enumerate(q))
    return P(sp.expand(out))

def run(name, nmax=None):
    v, fields, xi, nm = T.get_model(name)
    nmax = nmax or nm
    B = symgen.build(v, fields, nmax)
    nf = len(fields)
    cs = [sp.solve(sp.Symbol('c') * (sp.Symbol('c') + 1) - m, sp.Symbol('c'))[-1] for m in B['m2']]
    f = [[ZERO] * (nmax + 1) for _ in range(nf)]
    th = [[ZERO] * (nmax + 1) for _ in range(nf)]
    g = [ZERO] * (nmax + 1); g[0] = P(1)
    tg = [ZERO] * (nmax + 1)
    for n in range(1, nmax + 1):
        if n >= 2:
            args = [B['fs'][i][m] for i in range(nf) for m in range(1, n)] + [B['gs'][m] for m in range(2, n)]
            vals = [f[i][m].as_expr() for i in range(nf) for m in range(1, n)] + [g[m].as_expr() for m in range(2, n)]
            sub = dict(zip(args, vals))
        for i in range(nf):
            Jp = P(sp.expand(B['J'][i][n].subs(sub, simultaneous=True))) if n >= 2 else ZERO
            m2, c = B['m2'][i], cs[i]
            part = solve_channel(Jp, lambda q: q * (q + 1) - m2, lambda q: 2 * q + 1, c)
            bc = xi[i] if n == 1 else 0
            f[i][n] = part + P((bc - at1(part)) * u**c)
            th[i][n] = theta(f[i][n])
            # residual check
            assert sp.expand((theta(th[i][n]) + th[i][n] - m2 * f[i][n] - Jp).as_expr()) == 0
        if n >= 2:
            def p2(q):
                return sum((th[i][a] * th[i][q - a] for i in range(nf) for a in range(1, q)), ZERO)
            R = -sum((g[m] * p2(n - m) for m in range(0, n - 1)), ZERO)
            part = solve_channel(R, lambda q: q * (q - 1), lambda q: 2 * q - 1, None)
            vxn = symgen.vhom(B['vT'], fields, xi, n)
            quad = sum(at1(tg[a]) * at1(tg[n - a]) for a in range(2, n - 1)) + at1(p2(n))
            dg1 = (-vxn + quad) / 2
            tp = theta(part)
            c1 = dg1 - at1(tp)
            c0 = -at1(part) - c1
            g[n] = part + P(c0 + c1 * u)
            tg[n] = theta(g[n])
            assert g[n].as_expr().subs(u, 0) == 0, 'g(0) must stay 1'
    return dict(f=f, g=g, B=B, fields=fields, xi=xi, nmax=nmax)

def coeff_u(p, n):
    """coefficient of u^n (a polynomial in ell)"""
    return sp.Poly(p.as_expr(), u).coeff_monomial(u**n) if p.as_expr() != 0 else sp.Integer(0)

def ser(c, nmax):
    return sp.series(c, eps, 0, nmax + 1).removeO()

if __name__ == '__main__':
    name = sys.argv[1]
    kind, kw, _, _ = T.CONFIGS[name]
    kw = {a: sp.Rational(b) for a, b in kw.items()}
    nmax = 3
    S = run(name, nmax)
    f = S['f']
    if kind == 'flat':
        p = sum(eps**n * coeff_u(f[0][n], 0) for n in range(1, nmax + 1))
        x1 = sum(eps**n * coeff_u(f[1][n], 1) for n in range(1, nmax + 1))
        y1 = sum(eps**n * coeff_u(f[2][n], 1) for n in range(1, nmax + 1))
        assert all(sp.diff(q, ell) == 0 for q in (p, x1, y1)), 'no logs at weights 0, 1'
        mu = kw['mu']
        A = sp.expand(ser(x1 * sp.cos(mu * p) + y1 * sp.sin(mu * p), nmax))
        Afast = sp.expand(ser(-x1 * sp.sin(mu * p) + y1 * sp.cos(mu * p), nmax))
        gam = kw['gamma0'] + kw['g1'] * p
        C = sp.expand(ser(-sp.Rational(4, 9) * (gam / 10)**2 * A**4, 6))
        Cnaive = sp.expand(ser(-sp.Rational(4, 9) * ((kw['gamma0'] + kw['g1'] * S['xi'][0] * eps) / 10)**2 * A**4, 6))
        print('endpoint p(eps) =', p)
        print('A(eps) =', A, '   [fast-frame weight-1 part (must vanish):', Afast, ']')
        for n in (4, 5, 6):
            print(f'C_{n} predicted (Gamma at extremal endpoint p) = {C.coeff(eps, n)} = {sp.N(C.coeff(eps, n), 15)}'
                  f'   | with Gamma frozen at xi_s instead: {sp.N(Cnaive.coeff(eps, n), 15)}')
    elif kind == 'circ':
        R0, mu = kw['R0'], kw['mu']
        c0 = [sum(eps**n * coeff_u(f[i][n], 0) for n in range(1, nmax + 1)) for i in range(3)]
        c1 = [sum(eps**n * coeff_u(f[i][n], 1) for n in range(1, nmax + 1)) for i in range(3)]
        assert all(sp.diff(q, ell) == 0 for q in c0 + c1), 'no logs at weights 0, 1'
        print('endpoint (s, x, y)(u=0) =', c0)
        print('  on M?  (R0+x)^2+s^2-R0^2 =', sp.expand(ser((R0 + c0[1])**2 + c0[0]**2 - R0**2, nmax)), ', y =', c0[2])
        php = ser(sp.atan(c0[0] / (R0 + c0[1])), nmax)
        rh = (sp.sin(php), sp.cos(php)); th = (sp.cos(php), -sp.sin(php))
        wr = c1[0] * rh[0] + c1[1] * rh[1]; wt = c1[0] * th[0] + c1[1] * th[1]
        A = sp.expand(ser(wr * sp.cos(mu * php) + c1[2] * sp.sin(mu * php), nmax))
        Af = sp.expand(ser(-wr * sp.sin(mu * php) + c1[2] * sp.cos(mu * php), nmax))
        At = sp.expand(ser(wt, nmax))
        print('angle of endpoint phi_p =', sp.expand(php))
        print('A =', A, '  [weight-1 fast and tangent parts (must vanish):', Af, ',', At, ']')
        C = sp.expand(ser(-sp.Rational(4, 9) * ((kw['gamma0'] + kw['g1'] * php) / 10)**2 * A**4, 6))
        ph0 = ser(sp.atan(S['xi'][0] * eps / (R0 + S['xi'][1] * eps)), nmax)
        Cn = sp.expand(ser(-sp.Rational(4, 9) * ((kw['gamma0'] + kw['g1'] * ph0) / 10)**2 * A**4, 6))
        for n in (4, 5, 6):
            print(f'C_{n} predicted (Gamma at extremal endpoint) = {C.coeff(eps, n)} = {sp.N(C.coeff(eps, n), 16)}'
                  f'   | Gamma at the boundary angle instead: {sp.N(Cn.coeff(eps, n), 16)}')
    else:
        A1 = sum(eps**n * coeff_u(f[0][n], 1) for n in range(1, nmax + 1))
        A2 = sum(eps**n * coeff_u(f[1][n], 1) for n in range(1, nmax + 1))
        C = sp.expand(ser(-sp.Rational(4, 9) * kw['gam']**2 * (A1**2 - A2**2)**2, 6))
        print('A1, A2 =', A1, ',', A2)
        for n in (4, 5, 6):
            print(f'C_{n} predicted = {C.coeff(eps, n)} = {sp.N(C.coeff(eps, n), 15)};  paper: -16 gam^2 lam^2 = {-16*kw["gam"]**2*kw["lam"]**2}')
