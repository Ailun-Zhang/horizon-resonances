# Independent recomputation of the Appendix G.4 identities (SymPy, symbolic part; numerics in ref_real_num.py).
import sympy as sp
ok = []


def chk(name, cond, info=''):
    ok.append(bool(cond))
    print(('PASS ' if cond else 'FAIL ') + name + (('   ' + str(info)) if info != '' else ''))


def z(e):
    return sp.simplify(e) == 0


t, d, rho, nu, x, th, n, m = sp.symbols('t d rho nu x theta n m', real=True)
print('== symbolic')
# horizon recursion
s = sp.symbols('s')
N_ = 7
ys = sp.symbols('y0:%d' % (N_ + 2))
fs = sp.symbols('f0:%d' % (N_ + 2))
y = sum(ys[i] * s**i for i in range(N_ + 2))
f = sum(fs[i] * s**i for i in range(N_ + 2))
res = sp.expand(sp.diff(s * (s + 2) * sp.diff(y, s), s) - d * (d + 1) * y - f)
chk('horizon recursion 2(n+1)^2 y_{n+1} = f_n + {d(d+1)-n(n+1)} y_n, n=0..6',
    all(z(res.coeff(s, i) - (2 * (i + 1)**2 * ys[i + 1] - fs[i] - (d * (d + 1) - i * (i + 1)) * ys[i])) for i in range(N_)))
# Laplace integrand identity
b = sp.cosh(x) + sp.sinh(x) * sp.cos(th)
lhs = sp.diff(sp.sinh(x) * sp.diff(b**d, x), x) / sp.sinh(x) - d * (d + 1) * b**d
rhs = d * sp.diff(sp.sin(th) * b**(d - 1), th) / sp.sinh(x)
val = (lhs - rhs).subs({d: sp.Rational(7, 10), x: sp.Rational(6, 5), th: sp.Rational(4, 7)}).evalf(30)
val2 = (lhs - rhs).subs({d: sp.Rational(5, 2), x: sp.Rational(1, 3), th: sp.Rational(9, 4)}).evalf(30)
chk('L_d b^d = d d_theta(sin theta b^(d-1))/sinh x  (2 numeric points, 30 digits)',
    abs(val) < 1e-25 and abs(val2) < 1e-25, (val, val2))
# the same identity exactly, after division by d b^(d-2) (chain rule done by hand)
bx, bxx, bth = sp.diff(b, x), sp.diff(b, x, 2), sp.diff(b, th)
red = (d - 1) * bx**2 + b * (bxx + sp.cosh(x) / sp.sinh(x) * bx) - (d + 1) * b**2 - (sp.cos(th) * b + (d - 1) * sp.sin(th) * bth) / sp.sinh(x)
chk('same identity, exact, divided by d b^(d-2)', z(sp.expand(sp.simplify(sp.expand(red * sp.sinh(x)).rewrite(sp.exp)))))
# monomial action and infinity recursion
Ld = lambda yy: sp.diff((t**2 - 1) * sp.diff(yy, t), t) - d * (d + 1) * yy
chk('L_d t^rho', z(Ld(t**rho) - ((rho - d) * (rho + d + 1) * t**rho - rho * (rho - 1) * t**(rho - 2))))
chk('growing-ladder denominator (rho=d): -2n(2d+1-2n): zero iff 2d+1=2n',
    z(((rho - 2 * n - d) * (rho - 2 * n + d + 1)).subs(rho, d) - (-2 * n) * (2 * d + 1 - 2 * n)))
chk('decaying-ladder denominator (rho=-d-1): 2n(2d+1+2n) never zero',
    z(((rho - 2 * n - d) * (rho - 2 * n + d + 1)).subs(rho, -d - 1) - (2 * n) * (2 * d + 1 + 2 * n)))
# L_d(q log t)
q = sp.Function('q')(t)
chk('L_d(q log t) = (L_d q) log t + 2(t^2-1)q\'/t + (1+t^-2) q',
    z(Ld(q * sp.log(t)) - (Ld(q) * sp.log(t) + 2 * (t**2 - 1) * sp.diff(q, t) / t + (1 + t**-2) * q)))
sig = -d - 1
lead = sp.simplify((2 * (t**2 - 1) * sp.diff(t**sig, t) / t + (1 + t**-2) * t**sig) / t**sig)
chk('leading coefficient of L_d(t^sigma log t) non-log part = 2 sigma + 1', z(sp.limit(lead, t, sp.oo) - (2 * sig + 1)))
# log-polynomial operators
c = sp.Function('c')
l = sp.symbols('l')
expr = t**nu * c(sp.log(t))
diag = sp.simplify((sp.diff(t**2 * sp.diff(expr, t), t) - d * (d + 1) * expr) / t**nu)
tgt = (c(l).diff(l, 2) + (2 * nu + 1) * c(l).diff(l) + (nu - d) * (nu + d + 1) * c(l))
chk('diagonal scalar operator (d_l+nu-d)(d_l+nu+d+1)', z(diag.subs(sp.log(t), l).doit() - tgt) or
    z(sp.simplify(diag - tgt.subs(l, sp.log(t)).doit())))
e2 = sp.simplify(t**2 * sp.diff(expr, t, 2) / t**nu)
tgt2 = c(l).diff(l, 2) + (2 * nu - 1) * c(l).diff(l) + nu * (nu - 1) * c(l)
chk('Euler metric operator (d_l+nu)(d_l+nu-1)', z(sp.simplify(e2 - tgt2.subs(l, sp.log(t)).doit())))
# primitives
good = True
for p in range(0, 5):
    for mm in (sp.Rational(-7, 3), sp.Rational(1, 2), 2, -3):
        F = t**(mm + 1) * sum((-1)**h * sp.factorial(p) / (sp.factorial(p - h) * (mm + 1)**(h + 1)) * sp.log(t)**(p - h) for h in range(p + 1))
        good &= z(sp.diff(F, t) - t**mm * sp.log(t)**p)
    good &= z(sp.diff(sp.log(t)**(p + 1) / (p + 1), t) - sp.log(t)**p / t)
chk('Eq. (G.34d), p=0..4', good)
# Green formula
u, kk, a = sp.symbols('u k a', positive=True)
J = sp.integrate(sp.Symbol('v', positive=True) * sp.Symbol('v', positive=True)**-2, (sp.Symbol('v', positive=True), kk, u))
chk('sharpness example d=1,a=-2: J(s)=log(s/k)', z(sp.expand_log(J - sp.log(u / kk), force=True)))
dd = sp.symbols('dd', positive=True)
yext = (u**a - u**dd) / ((a - dd) * (a + dd + 1))
chk('extremal inverse (u^a-u^d)/((a-d)(a+d+1))', z(sp.diff(u**2 * sp.diff(yext, u), u) - dd * (dd + 1) * yext - u**a) and yext.subs(u, 1) == 0)
yres = u**dd * sp.log(u) / (2 * dd + 1)
chk('coincident inverse u^d log u/(2d+1)', z(sp.diff(u**2 * sp.diff(yres, u), u) - dd * (dd + 1) * yres - u**dd))
th0 = kk * sp.sqrt(1 - kk**2) / (1 + kk)**2
chk("k theta0'/theta0 = (1-2k)/(1-k^2) -> 1", z(kk * sp.diff(th0, kk) / th0 - (1 - 2 * kk) / (1 - kk**2)))
gam, gp = sp.symbols('gamma gp')
chk('horizon identity 2k g g\' = g^2-v  <=>  2gam-2k gam\' = (v-1)-gam^2+2k gam gam\'',
    z((2 * kk * (1 + gam) * gp - ((1 + gam)**2 - sp.Symbol('vv'))) + (2 * gam - 2 * kk * gp - ((sp.Symbol('vv') - 1) - gam**2 + 2 * kk * gam * gp))))

print(f'{sum(ok)}/{len(ok)} passed')
