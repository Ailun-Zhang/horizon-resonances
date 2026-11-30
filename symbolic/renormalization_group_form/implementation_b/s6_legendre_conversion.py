"""
s6_legendre_conversion.py -- conversion of the fixed-b potential K(xi,b) to the free energy F(xi,theta)
at fixed physical temperature (Q = 1):
    F = K - beta K_beta - beta/2,   theta = beta exp(2 K_beta)     (S/S0 = exp(-2 K_beta), beta = theta S/S0).
(1) even part K_even = w + k2 beta^2 + k4 beta^4 -> analytic series in theta; E5 = [theta^5] coefficient.
    Check against the exact RN free energy (k2 = -1/2, k4 = 1/24).
(2) the odd term  k5(log beta) beta^5 = (p + r log beta) beta^5 shifts F by (p + r log theta) theta^5 + O(theta^6 log).
(3) non-integer exponent: K = w - beta^2/(2w) - rr beta^(2c+1) + Phi4c beta^(4c+1); F and S through theta^(4c+1), theta^(4c).
"""
import sympy as sp
th, be = sp.symbols('theta beta', positive=True)
w, k2, k4, p, r = sp.symbols('w kappa2 kappa4 p r')

def invert(logfac, order):
    """solve theta = beta*exp(logfac(beta)) for beta as a series in theta (logfac polynomial in beta, O(beta))."""
    b = th
    for _ in range(order+1):
        b = sp.series(th*sp.exp(-logfac.subs(be, b)), th, 0, order+1).removeO()
    return sp.expand(b)

# (1)
K = w + k2*be**2 + k4*be**4
F = K - be*sp.diff(K, be) - be/2
bser = invert(2*sp.diff(K, be), 6)
Fth = sp.expand(sp.series(F.subs(be, bser), th, 0, 6).removeO())
print("(1) F_even =", sp.collect(Fth, th))
E5 = sp.factor(Fth.coeff(th, 5))
print("    E5 =", E5)
kk = sp.symbols('k', positive=True)
F_RN = (1 - kk/2)/sp.sqrt(1-kk**2); th_RN = kk*sp.sqrt(1-kk**2)/(1+kk)**2
kser = kk
ks = th
for _ in range(7):
    ks = sp.series(th/(sp.sqrt(1-kk**2)/(1+kk)**2).subs(kk, ks), th, 0, 7).removeO()
F_RN_th = sp.expand(sp.series(F_RN.subs(kk, ks), th, 0, 6).removeO())
diff = sp.expand(F_RN_th - Fth.subs({w: 1, k2: -sp.Rational(1, 2), k4: sp.Rational(1, 24)}))
print("    RN exact - formula through theta^5:", diff)
# (2)
Lb = sp.Symbol('Lb')    # log beta
K2 = K + (p + r*Lb)*be**5
dK2 = sp.diff(K, be) + 5*(p + r*Lb)*be**4 + r*be**4
F2 = K2 - be*dK2 - be/2
# beta = theta*(1 + O(theta)) with log-free corrections through relative order theta^3; evaluate first-order shift
Lt = sp.Symbol('Lt')    # log theta
b1 = bser            # zeroth-order relation
# first-order shift of beta from the extra term in theta = beta exp(2 K_beta): d beta = -2 beta * (extra K_beta)/(1 + 2 beta K_beta')
dbe = -2*be*(5*(p + r*Lb)*be**4 + r*be**4)/(1 + 2*be*sp.diff(K, be, 2))
dF = (p + r*Lb)*be**5 - be*(5*(p + r*Lb)*be**4 + r*be**4) + sp.diff(F, be)*dbe
lead = sp.simplify(sp.series(sp.simplify(dF/be**5), be, 0, 1).removeO())
print("(2) delta F / beta^5 at leading order =", lead, "  (-> (p + r log theta) theta^5)")
# (3)
c, rr, Ph = sp.symbols('c rr Phi4c', positive=True)
s = 2*(2*c+1)*rr                        # S/S0 - 1 = s beta^(2c) + ...
x = sp.Symbol('x', positive=True)       # x = theta^(2c); keep only the anomalous tower (drop integer powers of theta)
# sigma_hat = -2 K_beta = s beta^(2c) - 2(4c+1) Phi beta^(4c);  beta = theta*exp(sigma_hat)
# write beta = theta*(1 + a1 x + a2 x^2)
a1, a2 = sp.symbols('a1 a2')
bb = 1 + a1*x + a2*x**2
sig = s*x*bb**(2*c) - 2*(4*c+1)*Ph*x**2*bb**(4*c)
eq = sp.series(bb - sp.exp(sig), x, 0, 3).removeO()
sol = sp.solve([sp.expand(eq).coeff(x, 1), sp.expand(eq).coeff(x, 2)], [a1, a2], dict=True)[0]
bbs = bb.subs(sol)
# F - w = -beta/2 + 2c rr beta^(2c+1) - 4c Phi beta^(4c+1)   (anomalous tower, per unit theta)
Fa = sp.series(-bbs/2 + 2*c*rr*x*bbs**(2*c+1) - 4*c*Ph*x**2*bbs**(4*c+1), x, 0, 3).removeO()
Fa = sp.expand(Fa)
print("(3) F/theta contains", sp.factor(Fa.coeff(x, 1)), "* theta^(2c) +", sp.factor(sp.simplify(Fa.coeff(x, 2))), "* theta^(4c)")
print("    check [theta^(4c+1)]F = Phi4c - s^2/4:", sp.simplify(Fa.coeff(x, 2) - (Ph - s**2/4)) == 0)
Sa = sp.expand(sp.series(sp.exp(sig.subs(sol)), x, 0, 3).removeO())
print("    S/S0 - 1 at fixed theta: ", sp.factor(Sa.coeff(x, 1)), "theta^(2c) + [", sp.simplify(Sa.coeff(x, 2)), "] theta^(4c)")
print("    S/S0 - 1 at fixed beta : ", s, "beta^(2c) + [", sp.simplify(s**2/2 - 2*(4*c+1)*Ph), "] beta^(4c)")
