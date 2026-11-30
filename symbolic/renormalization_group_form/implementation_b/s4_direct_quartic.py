"""
s4_direct_quartic.py -- direct fixed-k perturbation theory in the two-field model of App. C,
    v = 1 + 2x^2 + 6y^2 + 10 g x^2 y + v4 x^4 + v22 x^2 y^2 + v03 y^3 + v30 x^3 + ...
(flat target, Q = 1), to test the RG form of the k^5 coefficient of K(xi,k):

    [K]_{k^5} = q4(A) - (4/9) <Gamma(A,A), B + Gamma(A,A) log k>,   Gamma(x,x) = g x^2.

No matching formula is used: fields are solved order by order in the sources at fixed k,
with horizon regularity and zero outer data, and K is obtained from scalar work at fixed k,
    dK/d(eps) = B0 x'(1),   dK/d(eta) = B0 y'(1).
Predictions tested (sources (x,y)_infty = (eps, eta)):
  K_21 (eps^2 eta)    : k^5 coefficient  -(4/9) g                         [input of the argument]
  K_22 (eps^2 eta^2)  : no k, k^3 terms; k^5 coefficient (8/9) g^2 + g v03/21, no k^5 log k,
                        independent of v22 and of the metric backreaction
  K_40 (eps^4)        : no k, k^3; k^5 log k coefficient -(4/9) g^2  [= Eq. (3.1)]; gives q4-tilde
  K_20, K_02, K_30, K_03, K_12 : even in k through k^6 (no k^3, k^5 terms)
"""
import sympy as sp

k, u = sp.symbols('k u', positive=True)
g, v4, v22, v03, v30 = sp.symbols('gamma v4 v22 v03 v30')
ell, logk = sp.symbols('ell logk')       # ell = log(2k/(1+k)),  Lu = log((u+k)/(1+k))

D = u**2 - k**2
H = {1: u, 2: 3*u**2 - k**2}

class Fld:
    """field = A(u) * Lu + B(u), A and B polynomial in u (coefficients rational in k)."""
    def __init__(self, A, B):
        self.A = sp.expand(A); self.B = sp.expand(B)
    def __add__(self, o):
        o = o if isinstance(o, Fld) else Fld(0, o)
        return Fld(self.A + o.A, self.B + o.B)
    __radd__ = __add__
    def __mul__(self, p):          # multiplication by a polynomial / scalar only
        return Fld(self.A*p, self.B*p)
    __rmul__ = __mul__
    def __sub__(self, o):
        return self + (-1)*o

def Lop(c, f):
    return sp.diff(D*sp.diff(f, u), u) - c*(c+1)*f

def inverse(c, f):
    """regular solution of L_c y = f (f polynomial in u), y(1) = 0, as a Fld."""
    f = sp.expand(f)
    deg = max(sp.degree(f, u), c)
    a = sp.Symbol('a_')
    qs = sp.symbols('q0:%d' % (deg+1))
    q = sum(qs[i]*u**i for i in range(deg+1))
    # L_c(a H_c Lu + q) = a (2 (u-k) H_c' + H_c) + L_c q
    res = sp.expand(a*(2*(u-k)*sp.diff(H[c], u) + H[c]) + Lop(c, q) - f)
    eqs = sp.Poly(res, u).all_coeffs() + [q.subs(u, 1)]
    sol = sp.solve(eqs, [a, *qs], dict=True)[0]
    # q is fixed up to a multiple of H_c only through y(1)=0; remaining freedom must be absent
    y = Fld(sp.simplify(a.subs(sol))*H[c], q.subs(sol))
    free = (y.A.free_symbols | y.B.free_symbols) & set([a, *qs])
    assert not free, free
    return y

def integral(F):
    """int_k^1 (A Lu + B) du  ->  rational(k) + rational(k)*ell."""
    F = F if isinstance(F, Fld) else Fld(0, F)
    PA = sp.integrate(F.A, (u, -k, u))                    # vanishes at u = -k
    quo = sp.cancel(PA/(u+k))
    assert sp.simplify(sp.Poly(sp.expand(sp.numer(sp.together(quo))), u).as_expr() - sp.numer(sp.together(quo))) == 0
    out = -PA.subs(u, k)*ell - sp.integrate(sp.expand(quo), (u, k, 1)) + sp.integrate(F.B, (u, k, 1))
    return sp.simplify(out)

def kseries(expr, n=7):
    """expand rational(k) + rational(k)*ell, ell = log 2 + log k - log(1+k), to O(k^n)."""
    expr = sp.expand(expr)
    r1 = sp.simplify(expr.coeff(ell, 1)); r0 = sp.simplify(expr.coeff(ell, 0))
    assert sp.simplify(expr - r0 - r1*ell) == 0
    s0 = sp.series(r0 + r1*(sp.log(2) - sp.log(1+k)), k, 0, n).removeO()
    s1 = sp.series(r1, k, 0, n).removeO()
    return sp.expand(s0), sp.expand(s1)                  # non-log part, coefficient of log k

M0 = 1/sp.sqrt(1-k**2)
h1 = u
h2 = (3*u**2-k**2)/(3-k**2)

# ---- first order: x10 = h1, y01 = h2.  second order ----
y20 = inverse(2, 5*g*u**2)                 # L2 y20 = 5 g x^2
x11 = inverse(1, 10*g*u*h2)                # L1 x11 = 10 g x y
y02 = inverse(2, sp.Rational(3, 2)*v03*h2**2)
x20 = inverse(1, sp.Rational(3, 2)*v30*u**2)   # L1 x20 = (3/2) v30 x^2
def metric2(hp, c):                         # g'' = -h'^2, g(1)=0, g'(1) = ((1-k^2) h'(1)^2 - c(c+1))/2
    G = -sp.integrate(sp.integrate(hp**2, u), u)
    a0, a1 = sp.symbols('a0 a1')
    G = G + a0 + a1*u
    sol = sp.solve([G.subs(u, 1), sp.diff(G, u).subs(u, 1) - ((1-k**2)*hp.subs(u, 1)**2 - c*(c+1))/2], [a0, a1])
    return sp.expand(sp.simplify(G.subs(sol)))
g20 = metric2(sp.diff(h1, u), 1)
g02 = metric2(sp.diff(h2, u), 2)
assert sp.simplify(g20 - (1-u)*(u+k**2)/2) == 0

# ---- K coefficients from scalar work at fixed k (Green identities against h1, h2) ----
# (1-k^2) x_n'(1) = int h1 * (forcing of x_n),  (1-k^2) y_n'(1) = int h2 * (forcing of y_n),  B0/(1-k^2) = M0
K20 = M0*(1-k**2)/2*1
K02 = M0*(1-k**2)/2*sp.diff(h2, u).subs(u, 1)
K30 = M0/3*integral(h1*sp.Rational(3, 2)*v30*u**2)                 # 3 K30 = B0 x20'(1)
K21 = M0/2*integral(h1*10*g*u*h2)                                   # 2 K21 = B0 x11'(1)
K21b = M0*integral(y20*h2)*0 + M0*integral(Fld(0, h2*5*g*u**2))     # K21 = B0 y20'(1)
K03 = M0/3*integral(h2*sp.Rational(3, 2)*v03*h2**2)
# quartic: forcing of x at order eps*eta^2 and eps^3; forcing of y at order eps^2*eta
f12 = 10*g*(u*y02 + h2*x11) + v22*u*h2**2 - 4*g02*u
f21y = 10*g*(u*x11) + v22*u**2*h2 + 3*v03*(h2*y20) - 12*g20*h2 + 10*g*u*x20*0
f30 = 10*g*(u*y20) + 2*v4*u**3 - 4*g20*u + 3*v30*(u*x20)
K22 = M0/2*integral(h1*f12)            # 2 K22 = B0 x12'(1)
K22b = M0/2*integral(h2*f21y)          # 2 K22 = B0 y21'(1)   (integrability check; v30 = 0 there)
K40 = M0/4*integral(h1*f30)            # 4 K40 = B0 x30'(1)

ok = True
def show(name, K, n=7):
    s0, s1 = kseries(K, n)
    print(f"{name}:")
    print("   non-log :", sp.collect(s0, k))
    print("   log k   :", sp.collect(s1, k))
    return s0, s1

print("== quadratic and cubic orders (inputs) ==")
for name, K in [("K20", K20), ("K02", K02), ("K30", K30), ("K03", K03)]:
    s0 = sp.series(K, k, 0, 7).removeO()
    odd = [sp.simplify(s0.coeff(k, j)) for j in (1, 3, 5)]
    print(f"{name}: odd coefficients k^1,k^3,k^5 =", odd)
    ok = ok and all(o == 0 for o in odd)
s0, s1 = show("K21", K21)
ok = ok and sp.simplify(s0.coeff(k, 5) + sp.Rational(4, 9)*g) == 0 and s0.coeff(k, 1) == 0 and s0.coeff(k, 3) == 0 and s1 == 0
print("   check K21 (two routes agree):", sp.simplify(K21 - K21b) == 0)
ok = ok and sp.simplify(K21 - K21b) == 0

print("== quartic order eps^2 eta^2 ==")
print("   integrability (x-route == y-route, v30=0):", sp.simplify((K22 - K22b).subs(v30, 0)) == 0)
ok = ok and sp.simplify((K22 - K22b).subs(v30, 0)) == 0
s0, s1 = show("K22", K22)
pred = sp.Rational(8, 9)*g**2 + g*v03/21
c5 = sp.simplify(s0.coeff(k, 5))
print("   k^5 coefficient:", c5, "| prediction (8/9) g^2 + g v03/21 :", sp.simplify(c5 - pred) == 0)
print("   k^1, k^3 coefficients:", sp.simplify(s0.coeff(k, 1)), sp.simplify(s0.coeff(k, 3)),
      "| k^5 log k coefficient:", sp.simplify(s1.coeff(k, 5)))
ok = ok and sp.simplify(c5 - pred) == 0 and s0.coeff(k, 1) == 0 and s0.coeff(k, 3) == 0 and s1.coeff(k, 5) == 0

print("== quartic order eps^4 ==")
s0, s1 = show("K40", K40)
c5log = sp.simplify(s1.coeff(k, 5))
print("   k^5 log k coefficient:", c5log, "| prediction -(4/9) g^2 :", sp.simplify(c5log + sp.Rational(4, 9)*g**2) == 0)
print("   k^1, k^3 coefficients:", sp.simplify(s0.coeff(k, 1)), sp.simplify(s0.coeff(k, 3)))
print("   k^5 non-log coefficient (= q4 - (4/9) g B_20 in the log k scheme):", sp.factor(sp.simplify(s0.coeff(k, 5))))
ok = ok and sp.simplify(c5log + sp.Rational(4, 9)*g**2) == 0 and s0.coeff(k, 1) == 0 and s0.coeff(k, 3) == 0
print("ALL OK" if ok else "SOME CHECK FAILED")
