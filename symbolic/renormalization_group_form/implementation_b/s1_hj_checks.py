"""
s1_hj_checks.py -- checks of the thermodynamic Hamilton-Jacobi equation

    (K - b K_b)^2 + |grad_xi K|^2 = V(xi) + b^2,      K(xi,b) = M - (b/2) log(S/S0),

in the conventions of App. A of the paper (Q = 1 here):
    M0 = 1/sqrt(1-k^2), B0 = sqrt(1-k^2), b = k*M0, S_RN = pi (1+k)/(1-k),
    dK = -Sigma.dxi - (1/2) log(S/S0) db,  Sigma = -B0 phi'(1).

(a) RN: exact.
(b) quadratic order in the sources: K2 = (1/2) kappa_c(k) |xi_c|^2, kappa_c = B0 h_c'(1).
    Riccati equation  M0 (kappa - b kappa_b) + kappa^2 = c(c+1)   [c = 1, 2 exact; c generic numeric]
    first law        (1/2) d kappa/db = - g_2(k)                  [c = 1, 2 exact]
(c) cubic order: K3 = (M0/2) v_{123} int_k^1 h_{c1} h_{c2} h_{c3} du must satisfy
    2 M0 (1 - b d/db) K3 + 2 (kappa_1+kappa_2+kappa_3) K3 = v_{123}.
(d) first-order equality of the perturbations of K (fixed b) and F (fixed T).
"""
import sympy as sp
import mpmath as mp

k, u, b = sp.symbols('k u b', positive=True)
M0 = 1/sp.sqrt(1-k**2)
B0 = sp.sqrt(1-k**2)
bk = k*M0                      # b(k)
def bdb(f):                    # b d/db acting on functions of k
    return sp.simplify(k*(1-k**2)*sp.diff(f, k))
def ddb(f):                    # d/db
    return sp.simplify((1-k**2)**sp.Rational(3, 2)*sp.diff(f, k))

ok = True
def report(name, val):
    global ok
    z = sp.simplify(val)
    print(f"  {name}: residual = {z}")
    ok = ok and (z == 0)

print("(a) RN")
K0 = M0 - (bk/2)*sp.log((1+k)/(1-k))          # S/S0 = (1+k)/(1-k)
report("HJ  (K-bK_b)^2 - 1 - b^2", (K0 - bdb(K0))**2 - 1 - bk**2)
report("M = K - b K_b = M0", K0 - bdb(K0) - M0)

print("(b) quadratic order, integer exponents")
h = {1: u, 2: (3*u**2-k**2)/(3-k**2)}
kap = {c: B0*sp.diff(h[c], u).subs(u, 1) for c in h}
g2k = {1: k*(1-k**2)/2, 2: 3*k*(1-k**4)/(3-k**2)**2}   # g_2(k) from focusing + constraint
for c in (1, 2):
    report(f"Riccati c={c}", M0*(kap[c]-bdb(kap[c])) + kap[c]**2 - c*(c+1))
    # derive g_2(k) independently: g'' = -h'^2, g(1)=0, g'(1) = ((1-k^2)h'(1)^2 - c(c+1))/2
    hp = sp.diff(h[c], u)
    g = -sp.integrate(sp.integrate(hp**2, u), u)
    a0, a1 = sp.symbols('a0 a1')
    g = g + a0 + a1*u
    sol = sp.solve([g.subs(u, 1), sp.diff(g, u).subs(u, 1) - ((1-k**2)*hp.subs(u, 1)**2 - c*(c+1))/2], [a0, a1])
    gk = sp.simplify(g.subs(sol).subs(u, k))
    report(f"g_2(k) c={c} vs closed form", gk - g2k[c])
    report(f"first law (1/2) dkappa/db + g_2(k), c={c}", ddb(kap[c])/2 + gk)

print("(b') quadratic order, generic exponent (numeric, 30 digits)")
mp.mp.dps = 30
def kappa_num(c, kk):
    t = 1/kk
    P = mp.legenp(c, 0, t, type=3)
    dP = mp.diff(lambda s: mp.legenp(c, 0, s, type=3), t)
    return mp.sqrt(1-kk**2)*t*dP/P
for c in (mp.mpf('0.3'), mp.mpf('0.5'), mp.mpf('0.8'), mp.mpf('1.7')):
    kk = mp.mpf('0.2')
    kp = kappa_num(c, kk)
    dk = mp.diff(lambda s: kappa_num(c, s), kk)
    res = (kp - kk*(1-kk**2)*dk)/mp.sqrt(1-kk**2) + kp**2 - c*(c+1)
    print(f"  Riccati c={c}: residual = {mp.nstr(res, 5)}")
    ok = ok and abs(res) < mp.mpf(10)**(-12)

print("(c) cubic order")
for cs in [(1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2)]:
    I = sp.integrate(sp.expand(h[cs[0]]*h[cs[1]]*h[cs[2]]), (u, k, 1))
    K3 = M0/2*I
    res = 2*M0*(K3 - bdb(K3)) + 2*sum(kap[c] for c in cs)*K3 - 1
    report(f"HJ at cubic order, modes {cs}", res)

print("(d) first-order equality  delta F|_T = delta K|_b  (generic K, symbolic)")
bb, eps = sp.symbols('b epsilon', positive=True)
K = sp.Function('K')(bb); d = sp.Function('delta')(bb)
# F = K - b K_b - b/2,  log(theta) = log b + 2 K_b  (theta = b exp(-sigma), sigma = -2 K_b)
Kt = K + eps*d
F = Kt - bb*sp.diff(Kt, bb) - bb/2
logth = sp.log(bb) + 2*sp.diff(Kt, bb)
dF_at_fixed_theta = sp.diff(F, eps) - sp.diff(F, bb)*sp.diff(logth, eps)/sp.diff(logth, bb)
report("dF/d(eps)|_theta - delta at eps=0", sp.simplify((dF_at_fixed_theta - d).subs(eps, 0).doit()))

print("ALL OK" if ok else "SOME CHECK FAILED")
