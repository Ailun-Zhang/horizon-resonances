"""
s5_p2_checks.py -- non-integer exponent 0 < c < 1 (Q = 1).

(a) Legendre data:  P_c(t) = alpha_c t^c [S(t^-2) + R(c) t^{-2c-1} T(t^-2)],
        alpha_c = 2^c Gamma(c+1/2)/(sqrt(pi) Gamma(c+1)),
        R(c)    = Gamma(-c-1/2) Gamma(c+1) / (2^{2c+1} Gamma(-c) Gamma(c+1/2)),
    hence  h_c'(1) = c - (2c+1) R(c) k^{2c+1} + ...   and   phi_h = xi_c / P_c(1/k) -> N_c xi_c k^c,
        N_c = 1/alpha_c = sqrt(pi) Gamma(c+1) / (2^c Gamma(c+1/2)).
(b) nonlinear amplitude at cubic order.  Single field, w = 1 + (c/2) x^2 + w3 x^3,
    v3 = (2+6c) w3,  A_c = xi - (3 w3/c) xi^2.  Prediction of the all-order law
        K contains -(1/2)(2c+1) R(c) A_c(xi)^2 beta^{2c+1}:
        [xi^3 k^{2c+1}] K = 3 (2c+1) R(c) w3 / c.
    Direct: K^(3) = (M0/2) v3 I(k), I(k) = int_k^1 h_c(u)^3 du, so the prediction is
        [k^{2c+1}] I(k) = 3 (2c+1) R(c) / (c (3c+1)).
    I(k) is computed by quadrature and the coefficient extracted by a least-squares fit on the
    exact exponent set {a(2c+1)+2m} ∪ {3c+1+a(2c+1)+2m}.
"""
import mpmath as mp
mp.mp.dps = 40

def alpha(c): return 2**c*mp.gamma(c+mp.mpf(1)/2)/(mp.sqrt(mp.pi)*mp.gamma(c+1))
def R(c): return mp.gamma(-c-mp.mpf(1)/2)*mp.gamma(c+1)/(2**(2*c+1)*mp.gamma(-c)*mp.gamma(c+mp.mpf(1)/2))
def P(c, t): return mp.legenp(c, 0, t, type=3)

ok = True
print("(a) Legendre asymptotics")
for c in (mp.mpf('0.2367652143'), mp.mpf('0.3'), mp.mpf('0.8')):
    # two-term large-t form with hypergeometric tails
    def Pasym(t):
        x = t**-2
        S = mp.hyp2f1(-c/2, (1-c)/2, mp.mpf(1)/2-c, x)
        T = mp.hyp2f1((c+1)/2, (c+2)/2, c+mp.mpf(3)/2, x)
        return alpha(c)*t**c*(S + R(c)*t**(-2*c-1)*T)
    t = mp.mpf(7)
    d = abs(P(c, t)/Pasym(t) - 1)
    kk = mp.mpf('1e-6')
    Nc = 1/(P(c, 1/kk)*kk**c)
    print(f"  c={mp.nstr(c,10)}: |P/P_asym-1| at t=7: {mp.nstr(d,3)}   phi_h/(xi k^c) at k=1e-6: {mp.nstr(Nc,12)}"
          f"   N_c={mp.nstr(1/alpha(c),12)}")
    ok = ok and d < mp.mpf(10)**-30 and abs(Nc*alpha(c)-1) < 1e-6
print("  N_1 =", mp.nstr(1/alpha(mp.mpf(1)), 8), " N_2 =", mp.nstr(1/alpha(mp.mpf(2)), 8), "(= 1, 2/3: h_1(k)=k, h_2(k)=2k^2/(3-k^2))")

print("(b) cubic order: coefficient of k^(2c+1) in I(k) = int_k^1 h_c^3 du")
for c in (mp.mpf('0.3'), mp.mpf('0.7')):
    # geometric grid in L = 1/k, cumulative integral of P^3
    Ls = [mp.mpf(20)*mp.mpf(100)**(mp.mpf(i)/39) for i in range(40)]
    G = []; acc = mp.quad(lambda t: P(c, t)**3, mp.linspace(1, Ls[0], 9)); G.append(acc)
    for i in range(1, len(Ls)):
        acc += mp.quad(lambda t: P(c, t)**3, [Ls[i-1], Ls[i]]); G.append(acc)
    ks = [1/Lv for Lv in Ls]
    I = [k*Gv/P(c, 1/k)**3 for k, Gv in zip(ks, G)]
    e1 = 2*c+1; e3 = 3*c+1
    expo = sorted(set([a*e1+2*m for a in range(0, 5) for m in range(0, 4) if a*e1+2*m < 6.3] +
                      [e3+a*e1+2*m for a in range(0, 4) for m in range(0, 3) if e3+a*e1+2*m < 6.3]))
    A = mp.matrix(len(ks), len(expo))
    for i, k in enumerate(ks):
        for j, e in enumerate(expo):
            A[i, j] = k**e
    sol = mp.lu_solve(A, mp.matrix(I))        # least squares (overdetermined)
    c0 = sol[expo.index(0)]; c1 = sol[expo.index(e1)]
    pred = 3*(2*c+1)*R(c)/(c*(3*c+1))
    print(f"  c={mp.nstr(c,3)}: [k^0] = {mp.nstr(c0,14)} (exact 1/(3c+1) = {mp.nstr(1/(3*c+1),14)})")
    print(f"           [k^(2c+1)] fit = {mp.nstr(c1,12)}   prediction 3(2c+1)R/(c(3c+1)) = {mp.nstr(pred,12)}"
          f"   rel.diff = {mp.nstr(c1/pred-1,3)}")
    ok = ok and abs(c1/pred-1) < 1e-6 and abs(c0*(3*c+1)-1) < 1e-10
print("ALL OK" if ok else "SOME CHECK FAILED")
