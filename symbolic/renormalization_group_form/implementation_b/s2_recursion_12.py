"""
s2_recursion_12.py -- formal Hamilton-Jacobi / Callan-Symanzik recursion for the spectrum {1,2}
in the two-field model (flat target, Q = 1)

    v = 1 + 2x^2 + 6y^2 + v30 x^3 + 10 g x^2 y + v03 y^3 + v4 x^4 + v22 x^2 y^2 .

K(xi,b) = sum_n kappa_n(xi, log beta) beta^n,  beta = b/Q,
  (Z - (n-1) - d/dlog beta) kappa_n = [delta_{n2} - sum_{i+j=n} (mu_i mu_j + grad kappa_i . grad kappa_j)]/(2w),
  mu_i = (1-i) kappa_i - d kappa_i/dlog beta,   Z = grad log w . grad .

What is checked:
 1. normal-form coordinates:  Z X = X,  Z Y = 2Y + g X^2;  A = X(eps,eta), B = Y(eps,eta):
    A = eps - g eps eta + a3 eps^3 (v30=0), a3 = (3 - 2 v4 + 7 g^2)/10  [Eqs. (C.27)-(C.28)], B_02 = -3 v03/28.
 2. the forcing of kappa_4 has no resonant (weight-3) component  -> no logarithm at beta^4.
 3. kappa_2 and kappa_4 (with the single homogeneous constant c3 X^3 fixed at cubic order)
    reproduce the k^0, k^2, k^4 coefficients of the direct quartic results K22 and K40 (script s4).
 4. kappa_5 = q4 X^4 - (4/9) g X^2 (Y + g X^2 log beta): k^5 coefficients of K21, K22, and
    the log coefficients [eps^4], [eps^4 eta], [eps^6] = -(4/9) g^2, (16/9) g^3, -(16/9) g^2 a3
    [Eqs. (3.1), (C.29), (C.30)].
"""
import itertools
import sympy as sp

x, y = sp.symbols('x y')
g, v4, v22, v03, v30 = sp.symbols('gamma v4 v22 v03 v30')
WMAX = 6

def wt(i, j):
    return i + 2*j

def monos(m):
    return [x**i*y**j for i in range(m+1) for j in range(m//2+1) if wt(i, j) == m]

def trunc(expr, W=WMAX):
    p = sp.Poly(sp.expand(expr), x, y)
    return sum(c*x**i*y**j for (i, j), c in p.terms() if wt(i, j) <= W)

def part(expr, m):
    p = sp.Poly(sp.expand(expr), x, y)
    return sum(c*x**i*y**j for (i, j), c in p.terms() if wt(i, j) == m)

def inv_series(f, W=WMAX):          # 1/f for f = 1 + O(weight>=1)
    r = sp.Integer(1); d = trunc(f - 1, W); term = sp.Integer(1)
    for n in range(1, W+1):
        term = trunc(-term*d, W); r += term
    return trunc(r, W)

def solve_by_weight(apply, rhs, wlist, name):
    """solve apply(f) = rhs weight by weight; returns (f, obstructions) where an obstruction
    is recorded when the weight-m linear system is singular (resonance)."""
    f = sp.Integer(0); obstructions = {}
    for m in wlist:
        ms = monos(m)
        cs = sp.symbols(f'{name}{m}_0:{len(ms)}')
        trial = sum(c*mo for c, mo in zip(cs, ms))
        res = part(apply(f + trial) - rhs, m)
        eqs = [e for e in sp.Poly(res, x, y).coeffs()] if res != 0 else []
        sol = sp.solve(eqs, cs, dict=True)
        if not sol:
            obstructions[m] = res
            continue
        sol = sol[0]
        trial = trial.subs(sol)
        free = [c for c in cs if c in trial.free_symbols]
        obstructions[m] = ('free', free) if free else None
        f = f + trial
    return f, obstructions

v = 1 + 2*x**2 + 6*y**2 + v30*x**3 + 10*g*x**2*y + v03*y**3 + v4*x**4 + v22*x**2*y**2

# ---- 0. fake superpotential w:  v = w^2 + |grad w|^2,  w = 1 + x^2/2 + y^2 + ... ----
w = 1 + x**2/2 + y**2
for m in range(3, WMAX+1):
    ms = monos(m); cs = sp.symbols(f'w{m}_0:{len(ms)}')
    trial = sum(c*mo for c, mo in zip(cs, ms))
    wt_ = w + trial
    res = part(wt_**2 + sp.diff(wt_, x)**2 + sp.diff(wt_, y)**2 - v, m)
    sol = sp.solve(sp.Poly(res, x, y).coeffs(), cs, dict=True)[0]
    w = w + trial.subs(sol)
w = sp.expand(w)
winv = inv_series(w)
print("w - 1 through weight 4:", sp.collect(trunc(w - 1, 4), [x, y]))
assert sp.simplify(part(w, 4).coeff(x, 2).coeff(y, 1) - g) == 0        # <y,Gamma(x,x)> = g x^2 y

def Z(f):
    return trunc((sp.diff(w, x)*sp.diff(f, x) + sp.diff(w, y)*sp.diff(f, y))*winv)

# ---- 1. normal-form coordinates ----
X, obsX = solve_by_weight(lambda f: Z(x + f) - (x + f), 0, range(2, 6), 'X')
X = x + X
dlt = sp.Symbol('delta')            # free coefficient of x^2 in Y (scheme freedom Y -> Y + C(X,X))
Yn, obsY = solve_by_weight(lambda f: Z(y + f) - 2*(y + f) - g*trunc(X**2), 0, range(2, 7), 'Y')
Y = y + Yn
free = [s for s in Y.free_symbols if s.name.startswith('Y')]
print("free parameters in Y (scheme):", free)
Y = Y.subs({free[0]: dlt}) if free else Y
eps, eta = sp.symbols('epsilon eta')
A = sp.expand(X.subs({x: eps, y: eta})); B = sp.expand(Y.subs({x: eps, y: eta}))
A0 = A.subs(v30, 0)
a3 = (3 - 2*v4 + 7*g**2)/10
print("A (v30=0) through weight 3:", sp.collect(trunc(X, 3).subs({x: eps, y: eta}).subs(v30, 0), [eps, eta]))
c1 = sp.simplify(A0.coeff(eps, 1).coeff(eta, 1) + g) == 0
c2 = sp.simplify(A0.coeff(eps, 3).coeff(eta, 0) - a3) == 0
c3 = sp.simplify(B.coeff(eps, 0).coeff(eta, 2) + 3*v03/28) == 0
print("  [eps eta]A = -gamma:", c1, "| [eps^3]A = a3 = (3-2v4+7g^2)/10:", c2, "| [eta^2]B = -3 v03/28:", c3)
ok = c1 and c2 and c3

# ---- 2. kappa_2, kappa_3 = 0, forcing of kappa_4 ----
k2, obs2 = solve_by_weight(lambda f: Z(f) - f, winv/2, range(0, WMAX+1), 'k')
print("kappa_2 obstructions (None = uniquely solvable):", {m: o for m, o in obs2.items() if o is not None})
grad2 = lambda a, b_: sp.diff(a, x)*sp.diff(b_, x) + sp.diff(a, y)*sp.diff(b_, y)
J4 = trunc(-(k2**2 + grad2(k2, k2))*winv/2)
# weight <= 2 part of kappa_4 (non-resonant), then the weight-3 residual
k4low, _ = solve_by_weight(lambda f: Z(f) - 3*f, J4, range(0, 3), 'k')
r3 = sp.simplify(part(Z(k4low) - 3*k4low - J4, 3))
print("resonant (weight-3) residual of the kappa_4 equation:", r3)
ok = ok and r3 == 0
# homogeneous weight-3 solution: c3 X^3 (the X*Yhat coefficient vanishes: K^(2) is block diagonal)
c3s = sp.Symbol('c3')
k4 = k4low + c3s*part(X**3, 3)
def apply4(f):
    return Z(f) - 3*f
k4hi, obs4 = solve_by_weight(lambda f: apply4(k4 + f), J4, range(4, WMAX+1), 'k')
k4 = sp.expand(k4 + k4hi)
# fix c3 from the cubic-order result K30 = (M0/2) v30 (1-k^4)/4  ->  beta^4 coefficient -9 v30/64
c3val = sp.solve(sp.Poly(k4, x, y).coeff_monomial(x**3) + sp.Rational(9, 64)*v30, c3s)[0]
k4 = sp.expand(k4.subs(c3s, c3val))
print("c3 (coefficient of X^3 in kappa_4) =", sp.simplify(c3val))

def co(f, i, j):
    return sp.simplify(sp.Poly(sp.expand(f), x, y).coeff_monomial(x**i*y**j))

# direct results of s4_direct_quartic.py (series in k; K = k0 + k2 beta^2 + k4 beta^4 + ..., beta^2 = k^2/(1-k^2))
K22_direct = {0: -2*g**2/7 - 3*g*v03/98 + v22/14 - sp.Rational(1, 14),
              2: -13*g**2/45 - 7*g*v03/300 + v22/60 - sp.Rational(1, 12),
              4: -12841*g**2/34020 - 20431*g*v03/529200 + 229*v22/15120 + sp.Rational(37, 1008)}
K40_direct = {0: -g**2/10 - 9*v30**2/640 + v4/10 - sp.Rational(1, 40),
              2: -77*g**2/540 - 39*v30**2/1280 + v4/20 - sp.Rational(13, 240),
              4: -2023*g**2/6480 + 273*v30**2/5120 + 3*v4/80 + sp.Rational(91, 960)}
for name, (i, j), Kd in [("K22", (2, 2), K22_direct), ("K40", (4, 0), K40_direct)]:
    p0 = co(w, i, j); p2 = co(k2, i, j); p4 = co(k4, i, j) + co(k2, i, j)   # beta^2 = k^2 + k^4 + ...
    r = [sp.simplify(p0 - Kd[0]), sp.simplify(p2 - Kd[2]), sp.simplify(p4 - Kd[4])]
    print(f"{name}: recursion - direct at k^0, k^2, k^4:", r)
    ok = ok and all(z == 0 for z in r)

# ---- 4. kappa_5 = q4 X^4 - (4/9) g X^2 (Y + g X^2 log beta) ----
q4 = sp.Symbol('q4')
X2Y = trunc(X**2*Y)
k5_nolog = q4*trunc(X**4) - sp.Rational(4, 9)*g*X2Y
k5_log = -sp.Rational(4, 9)*g**2*trunc(X**4)
p21 = co(k5_nolog, 2, 1); p22 = co(k5_nolog, 2, 2)
print("kappa_5 [x^2 y]   =", p21, " (direct: -4 gamma/9)")
print("kappa_5 [x^2 y^2] =", sp.factor(p22), " (direct: gamma (56 gamma + 3 v03)/63)")
ok = ok and sp.simplify(p21 + sp.Rational(4, 9)*g) == 0 and sp.simplify(p22 - g*(56*g + 3*v03)/63) == 0
K40_k5 = -(-572*g**2 + 320*g**2*sp.log(2) - 27*v30**2 + 72*v4 - 48)/720
q4val = sp.solve(co(k5_nolog, 4, 0) - K40_k5, q4)[0]
print("q4 (scheme delta = coefficient of x^2 in Y, log beta scheme) =", sp.collect(sp.expand(q4val), [g, dlt]))
# logarithmic coefficients at higher source orders, from the nonlinear amplitude (v30 = 0)
A4 = sp.expand((A0**4))
l40 = -sp.Rational(4, 9)*g**2*A4.coeff(eps, 4).coeff(eta, 0)
l41 = -sp.Rational(4, 9)*g**2*A4.coeff(eps, 4).coeff(eta, 1)
l60 = -sp.Rational(4, 9)*g**2*A4.coeff(eps, 6).coeff(eta, 0)
print("log coefficients: [eps^4] =", l40, "| [eps^4 eta] =", sp.simplify(l41), "| [eps^6] =", sp.factor(l60))
ok = ok and sp.simplify(l41 - sp.Rational(16, 9)*g**3) == 0 and sp.simplify(l60 + sp.Rational(16, 9)*g**2*a3) == 0
# exponential model of Eq. (C.31): gamma = 2 sqrt3/5, v4 = 4/3 -> -16/75, 128 sqrt3/375, -8864/28125
sub = {g: 2*sp.sqrt(3)/5, v4: sp.Rational(4, 3)}
print("exponential model:", sp.nsimplify(l40.subs(sub)), sp.nsimplify(sp.simplify(l41.subs(sub))), sp.nsimplify(sp.simplify(l60.subs(sub))))
ok = ok and sp.simplify(l60.subs(sub) + sp.Rational(8864, 28125)) == 0
print("ALL OK" if ok else "SOME CHECK FAILED")
