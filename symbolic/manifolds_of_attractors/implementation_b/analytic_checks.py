"""Exact (sympy) checks of the resonance/parity rule behind the power counting.
Regular solution of L_c f = u^n on [k,1], L_c = d_u((u^2-k^2) d_u) - c(c+1):
  f = alpha_{c,n}(k) P_c(u;k) log(u+k) + polynomial,   P_0 = 1, P_1 = u, P_2 = 3u^2-k^2,
and  [ int_k^1 u^m f du ]_{log k} = -alpha * int_0^{2k} (w-k)^m P_c(w-k) dw."""
import sympy as sp
u, k, w = sp.symbols('u k w', positive=True)
Pc = {0: sp.Integer(1), 1: u, 2: 3*u**2 - k**2}

def Lc(f, c):
    return sp.expand(sp.diff((u**2 - k**2) * sp.diff(f, u), u) - c*(c+1)*f)

def alpha(c, n):
    """log coefficient of the regular particular solution of L_c f = u^n."""
    al = sp.Symbol('al')
    deg = n
    cs = sp.symbols(f'q0:{deg+1}')
    q = sum(ci * u**i for i, ci in enumerate(cs))
    # L_c(P log(u+k)) = L_c(P) log + 2(u-k)P' + P ,  L_c(P_c) = 0
    P = Pc[c]
    assert Lc(P, c) == 0
    eq = sp.expand(Lc(q, c) + al * (2*(u - k)*sp.diff(P, u) + P) - u**n)
    sol = sp.solve(sp.Poly(eq, u).all_coeffs(), [al, *cs], dict=True)
    assert sol, (c, n)
    return sp.factor(sol[0][al])

def logk_part(c, n, m):
    a = alpha(c, n)
    return sp.factor(-a * sp.integrate(((w - k)**m * Pc[c].subs(u, w - k)), (w, 0, 2*k)))

print('log coefficient alpha_{c,n} of the regular response to u^n (0 means: polynomial response)')
for c in (0, 1, 2):
    print(f'  c={c}:', {n: alpha(c, n) for n in range(0 if c else 1, 6)})
print('k^5 log k parts of int_k^1 u^m L_c^{-1}[u^n] du with n+m = 4:')
for c in (0, 1, 2):
    print(f'  c={c}:', {(n, 4 - n): logk_part(c, n, 4 - n) for n in range(1, 4)})
# paper's residue: L_2 Y = 2 u^2
print('check [int u^2 Y]_{log k}, L_2 Y = 2u^2 :', 2 * logk_part(2, 2, 2), ' (paper: -16/225 k^5)')
# fast exchange: F4 = (Q/2) * 25 Gamma^2 * (1/2) * (-16/225)
print('fast exchange coefficient  (1/2)*25*(1/2)*(-16/225) =', sp.Rational(1,2)*25*sp.Rational(1,2)*sp.Rational(-16,225), ' x Q ||Gamma(a,a)||^2')
# control: v contains 2 K s x^2 ; J_s = K a^2 u^2 ; F4 = (Q/2) int J_s L_0^{-1} J_s
print('flat exchange (control, v = ... + 2 K s x^2): (1/2) * [int u^2 L_0^{-1} u^2]_{log k} =',
      sp.Rational(1,2) * logk_part(0, 2, 2), ' x Q K^2 a^4')
# linear response function of App. G.3 at the integers, and the cubic inputs with a flat leg
c = sp.Symbol('c')
R = sp.gamma(-c - sp.Rational(1, 2)) * sp.gamma(c + 1) / (2**(2*c + 1) * sp.gamma(-c) * sp.gamma(c + sp.Rational(1, 2)))
print('R(c) at c = 0, 1, 2:', [sp.limit(R, c, n) for n in (0, 1, 2)], end='')
import mpmath as mp
mp.mp.dps = 30
Rn = lambda z: mp.gamma(-z - 0.5) * mp.gamma(z + 1) * mp.rgamma(-z) / (2**(2*z + 1) * mp.gamma(z + 0.5))
print("   R'(0), R'(1), R'(2) =", [mp.nstr(mp.diff(Rn, n), 12) for n in (0, 1, 2)])
h2 = (3*u**2 - k**2) / (3 - k**2)
I = sp.simplify(sp.integrate(u * h2, (u, k, 1)))
print('flat-slow-fast cubic input  int_k^1 u h2 du =', sp.factor(I), ' even in k:', sp.simplify(I - I.subs(k, -k)) == 0)
print('control at order sigma^2 a^2: slow exchange of J = 2 K sigma a u: (1/2)*4*[int u L_1^{-1} u]_{log} =',
      sp.Rational(1, 2) * 4 * logk_part(1, 1, 1), ' x Q K^2 sigma^2 a^2  (k^3 log k)')
