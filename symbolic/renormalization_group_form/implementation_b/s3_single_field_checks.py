"""
s3_single_field_checks.py -- single canonical scalar, v = 1 + c(c+1) y^2 + eta3 y^3 + ..., Q = 1.

(A) c = 2: the Hamilton-Jacobi recursion reproduces the paper's Eq. (C.5),
        [F_4]_{theta^9 log theta} = -(16/11025) eta3^2,
    from cubic-order data only: kappa_7 = c7 Y^3 with c7 = -(8/945) eta3 fixed by
    K^(3) = (M0/2) eta3 int_k^1 h_2^3 du, and the resonant (Y^4) forcing of kappa_9.
(B) half-integer exponents: the quadratic-order Riccati equation
        sqrt(1+beta^2) (kappa - beta kappa') + kappa^2 = c(c+1)
    forces kappa contains lambda beta^{2c+1} log beta; K^(2) = kappa/2 gives a_c = lambda/2:
        (a_{1/2}, a_{3/2}, a_{5/2}) = (1/8, 9/128, 225/8192)        [Eq. (G.32)]
    and for c = 1/2 the same number follows from the resonant weight-1 forcing -(1/2)(w-1) = -(c/4) X^2.
"""
import sympy as sp

y, k, u, e3 = sp.symbols('y k u eta3')
ok = True

# ---------------- (A) ----------------
N = 5                                    # powers of y kept (weight 2N)
def tr(f, n=N):
    return sum(sp.expand(f).coeff(y, i)*y**i for i in range(n+1))
v = 1 + 6*y**2 + e3*y**3
w = 1 + y**2
for m in range(3, N+1):
    c = sp.Symbol('c_')
    res = sp.expand((w + c*y**m)**2 + sp.diff(w + c*y**m, y)**2 - v).coeff(y, m)
    w = w + sp.solve(res, c)[0]*y**m
def inv(f):
    r = 1; d = tr(f - 1); t = 1
    for n in range(1, N+1):
        t = tr(-t*d); r += t
    return tr(r)
winv = inv(w)
Z = lambda f: tr(sp.diff(w, y)*sp.diff(f, y)*winv)
def solve(nm1, rhs, skip=None):
    """(Z - nm1) f = rhs power by power; returns f and the residual at the resonant power (if any)."""
    f = 0; resid = None
    for m in range(0, N+1):
        c = sp.Symbol('c_')
        r = sp.expand(Z(f + c*y**m) - nm1*(f + c*y**m) - rhs).coeff(y, m)
        if 2*m == nm1:                    # resonance: (Z_0 - nm1) y^m = 0
            resid = sp.simplify(r.subs(c, 0)); continue
        f = f + sp.solve(r, c)[0]*y**m
    return sp.expand(f), resid
k2, _ = solve(1, winv/2)
# linearizing coordinate Y(y): Z Y = 2 Y
Yc = y
for m in range(2, N+1):
    c = sp.Symbol('c_')
    r = sp.expand(Z(Yc + c*y**m) - 2*(Yc + c*y**m)).coeff(y, m)
    Yc = Yc + sp.solve(r, c)[0]*y**m
# cubic-order input: K^(3) = (M0/2) eta3 int_k^1 h2^3 du ; odd part starts at k^7
h2 = (3*u**2 - k**2)/(3 - k**2)
K3 = e3/2/sp.sqrt(1-k**2)*sp.integrate(sp.expand(h2**3), (u, k, 1))
ser = sp.series(K3, k, 0, 9).removeO()
print("(A) K^(3): odd coefficients k^1..k^7:", [sp.simplify(ser.coeff(k, j)) for j in (1, 3, 5, 7)])
c7 = sp.simplify(ser.coeff(k, 7))
ok = ok and sp.simplify(c7 + 8*e3/945) == 0 and all(ser.coeff(k, j) == 0 for j in (1, 3, 5))
k7 = tr(c7*Yc**3)
# kappa_9: (Z - 8 - d/dlog beta) kappa_9 = -(mu_2 mu_7 + kappa_2' kappa_7')/w,  mu_2 = -kappa_2, mu_7 = -6 kappa_7
rhs9 = tr(-(6*k2*k7 + sp.diff(k2, y)*sp.diff(k7, y))*winv)
_, resid = solve(8, rhs9)
# residual r = (Z-8)f - rhs at y^4 with no y^4 term in f; kappa_9 ∋ lam*log(beta)*Y^4 contributes -lam -> lam = r
lam9 = sp.simplify(resid)
print("    coefficient of beta^9 log(beta) y^4 :", lam9, "| paper Eq. (C.5): -16 eta3^2/11025 :",
      sp.simplify(lam9 + sp.Rational(16, 11025)*e3**2) == 0)
ok = ok and sp.simplify(lam9 + sp.Rational(16, 11025)*e3**2) == 0

# ---------------- (B) ----------------
beta, L = sp.symbols('beta L')           # L = log beta
print("(B) half-integer exponents, Riccati recursion")
for cval, apaper in [(sp.Rational(1, 2), sp.Rational(1, 8)), (sp.Rational(3, 2), sp.Rational(9, 128)),
                     (sp.Rational(5, 2), sp.Rational(225, 8192))]:
    nres = int(2*cval + 1)
    ks = sp.symbols('kap0:%d' % (nres+1)); lam = sp.Symbol('lam')
    kap = sum(ks[i]*beta**i for i in range(nres+1)) + lam*beta**nres*L
    dkap = sp.diff(kap, beta) + lam*beta**(nres-1)          # d/dbeta of the log term
    expr = sp.series(sp.sqrt(1+beta**2), beta, 0, nres+1).removeO()*(kap - beta*dkap) + kap**2 - cval*(cval+1)
    expr = sp.expand(expr)
    sol = {ks[0]: cval}
    for n in range(1, nres):
        eq = expr.coeff(beta, n).coeff(L, 0).subs(sol)
        sol[ks[n]] = sp.solve(eq, ks[n])[0]
    eq = expr.coeff(beta, nres).coeff(L, 0).subs(sol)       # kap_nres drops out at the resonance
    lamv = sp.solve(eq, lam)[0]
    print(f"    c = {cval}: a_c = lambda/2 = {lamv/2}  (paper: {apaper})", lamv/2 == apaper)
    ok = ok and lamv/2 == apaper
print("    c = 1/2 from the resonant forcing: (c/4)|X|^2 -> a = c/4 =", sp.Rational(1, 2)/4)
print("ALL OK" if ok else "SOME CHECK FAILED")
