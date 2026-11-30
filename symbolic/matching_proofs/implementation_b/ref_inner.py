# Independent recomputation of the L4/L5 identities (SymPy), written separately from implementation A.
import sympy as sp
t, k, s = sp.symbols('t k s', positive=True)
ell, lt = sp.symbols('ell l_t', real=True)
lam = sp.log(t + 1)
ok = []


def chk(name, expr):
    e = sp.simplify(expr)
    ok.append(e == 0)
    print(('PASS ' if e == 0 else 'FAIL ') + name + ('' if e == 0 else '  residual=' + str(e)))


def L(i, y):
    return sp.diff((t**2 - 1) * sp.diff(y, t), t) - i * (i + 1) * y


R = sp.Rational
H2 = t**2 - R(1, 3)
Ys = H2 * lam + R(7, 6) * t**2 - t - R(4, 9)
r = (t * lam - 1) / 3
print('== operators, table (Eqs. (B.7a), (B.7b), (B.7d))')
chk('L1 t=0', L(1, t))
chk('L2 H2=0', L(2, H2))
chk('L1(t^2-1)=4t^2', L(1, t**2 - 1) - 4 * t**2)
chk('L2 Y*=5t^2', L(2, Ys) - 5 * t**2)
chk('L1 r = t  (i.e. L1[(t log(t+1)-1)/3]=t)', L(1, r) - t)
b = sp.Function('b')(t)
for i in (1, 2):
    chk(f'product rule L{i}(b lam)', L(i, b * lam) - (L(i, b) * lam + b + 2 * (t - 1) * sp.diff(b, t)))
tab = {1: {t: r, t**2: (t**2 - 1) / 4, t**3: t**3 / 10 + 3 * r / 5, t * H2: t**3 / 10 + 4 * r / 15, sp.Integer(1): -R(1, 2)},
       2: {t: -t / 4, t**2: Ys / 5, t**3: t**3 / 6 - t / 4, t * H2: (t**3 - t) / 6, sp.Integer(1): -R(1, 6)}}
for i in tab:
    for f, y in tab[i].items():
        chk(f'I{i}({f})', L(i, y) - f)
w = t * (H2 * (ell + lam) - t - R(1, 18))
p1 = t**3 / 10
p2 = (t**3 - t) / 6
lam0 = lam - sp.log(2)
Li = sp.polylog(2, (1 - t) / 2)
chk('d/dt Li2((1-t)/2) = -lam0/(t-1)', sp.expand_log(sp.expand_func(sp.diff(Li, t)) + lam0 / (t - 1), force=True))
psi = sp.Function('psi')(t)


def psub(e):
    return e.subs(sp.Derivative(psi, (t, 2)), sp.diff(-lam0 / (t - 1), t)).subs(sp.Derivative(psi, t), -lam0 / (t - 1))


chk('L1[t Li2]= -(3t+2)lam0 - t', psub(L(1, t * psi)) + (3 * t + 2) * lam0 + t)


def lin(pol, base):
    pol = sp.Poly(sp.expand(pol), t)
    return sum(c * base[n] for (n,), c in pol.terms())


I1 = lambda pol: lin(pol, {0: -R(1, 2), 1: r, 2: (t**2 - 1) / 4, 3: t**3 / 10 + 3 * r / 5})
I2 = lambda pol: lin(pol, {0: -R(1, 6), 1: -t / 4, 2: Ys / 5, 3: t**3 / 6 - t / 4})
Dop = lambda p: p + 2 * (t - 1) * sp.diff(p, t)
V1 = (-t * psi + lam0 - I1(t + 1)) / 3 + sp.log(2) * r
chk('L1 V1 = t lam', psub(L(1, V1)) - t * lam)
I1w = ell * (t**3 / 10 + 4 * r / 15) + p1 * lam - I1(Dop(p1)) + R(4, 15) * V1 - (t**2 - 1) / 4 - r / 18
chk('L1 I1(w) = w', psub(L(1, I1w)) - w)
I2w = ell * p2 + p2 * lam - I2(Dop(p2)) - Ys / 5 + t / 72
chk('L2 I2(w) = w', L(2, I2w) - w)
chk('I2(w) closed form of proofs.tex', I2w - (p2 * (ell + lam) - R(7, 36) * t**3 + R(13, 72) * t + R(1, 18)))
chk('y2 identity 7t^2/6-4/9-7H2/6=-1/18', R(7, 6) * t**2 - R(4, 9) - R(7, 6) * H2 + R(1, 18))

print('== asymptotics at infinity (log t kept as the symbol l_t)')
eps = sp.symbols('epsilon', positive=True)


def asym(expr, n=8):
    e = expr.subs(lam, lt + sp.log(1 + eps)).subs(t, 1 / eps)
    return sp.expand(sp.series(e, eps, 0, n).removeO())


def coef(expr, pw, n=8):
    return sp.simplify(asym(expr, n).coeff(eps, -pw))


core = H2 * (ell + lam) - t - R(1, 18)
chk('[t^-3] fast core = 4/45, log-free', coef(core, -3) - R(4, 45))
print('    [t^-1],[t^-2] of fast core:', coef(core, -1), coef(core, -2))
print('    fast core at horizon t=1:', sp.expand(core.subs(t, 1)), ' (coefficient of ell = 2/3)')
chk('[t^2] Y* = l_t+7/6', coef(Ys, 2) - (lt + R(7, 6)))
chk('[t^2] w = 0', coef(w, 2))
for f, val in [(t, R(1, 9)), (t**2, 0), (t**3, R(1, 15)), (t * H2, R(4, 135))]:
    chk(f'[t^-2] I1({f}) = {val}', coef(tab[1][f], -2) - val)
chk('[t^2] p2*lam = 1/6', coef(p2 * lam, 2) - R(1, 6))
chk('[t^2] I2(w) = 1/6 (=> beta3=-Pi2 K P/6)', coef(I2w, 2) - R(1, 6))

print('== L5 reduction of order')
B1 = t**5 / 5 - t**3 / 9
D1 = (9 * t**4 - 9 * t**3 + 4 * t**2 - 4 * t + 4) / 45
D0 = t**5 / 25 - t**4 / 20 + 4 * t**3 / 135 - 2 * t**2 / 45 + 4 * t / 45
chk("B1'=t^2 H2", sp.diff(B1, t) - t**2 * H2)
chk('B1(1)=4/45', B1.subs(t, 1) - R(4, 45))
q_, rem = sp.div(sp.Poly(B1, t), sp.Poly(t + 1, t))
chk('division quotient D1', q_.as_expr() - D1)
chk('division remainder -4/45', rem.as_expr() + R(4, 45))
chk("D0'=D1", sp.diff(D0, t) - D1)
f1 = 10 * w  # per unit C
Jprim = 10 * (B1 * (ell + lam) + R(4, 45) * lam - D0 - t**4 / 4 - t**3 / 54)
chk("J'(t)=t f(t)", sp.diff(Jprim, t) - t * f1)
J = Jprim - Jprim.subs(t, 1)
Jdir = sp.integrate(sp.expand(s * f1.subs(t, s)), (s, 1, t))
chk('J agrees with direct sympy integration', sp.simplify(sp.expand_log(sp.expand(J - Jdir), force=True)))
Ja = asym(J, 10)
c0 = sp.expand(Ja.coeff(eps, 0))
print('    [t^0] J =', c0)
chk('constant-power log t of J = 8/9', c0.coeff(lt, 1) - R(8, 9))
chk('constant-power ell of J = -8/9', c0.coeff(ell, 1) + R(8, 9))
integ = asym(J / ((t**2 - 1) * t**2), 12)
c4 = sp.expand(integ.coeff(eps, 4))
print('    [t^-4] integrand =', c4)
chk('[t^-4] integrand logs = (8/9)(l_t-ell)', c4 - c4.subs({lt: 0, ell: 0}) - R(8, 9) * (lt - ell))
for pw in (-1, 0, 1, 2, 3, 5, 6):
    c = sp.expand(integ.coeff(eps, pw))
    print(f'    [t^{-pw}] integrand log part:', sp.expand(c - c.subs({lt: 0, ell: 0})))
a_, b_ = sp.symbols('a_ b_')
prim = sp.integrate(s**-4 * (a_ * sp.log(s) + b_), s)
tail = sp.expand((t * prim.subs(s, t)).subs(sp.log(t), lt) * t**2)
tailX = sp.expand(tail.subs({a_: c4.coeff(lt, 1), b_: c4.subs(lt, 0)}))
print('    [t^-2] X per unit C =', tailX)
chk('log part of [t^-2]X = (8/27)(ell-l_t)', tailX - tailX.subs({lt: 0, ell: 0}) - R(8, 27) * (ell - lt))
u = sp.symbols('u', positive=True)
fin = sp.expand(tailX.subs(lt, sp.log(u) - ell))
print('    k^5 u^-2 tail per unit C =', fin)
chk('coefficient of log k in k^5 u^-2 tail = 16/27', fin.coeff(ell, 1) - R(16, 27))
chk('no ell^2 in tail', fin.coeff(ell, 2))
chk('homogeneous fast log alone: 10*(4/135) = 8/27', 10 * R(4, 135) - R(8, 27))
v = sp.Function('v')(t)
vv = J / ((t**2 - 1) * t**2)
e = L(1, t * v).subs(sp.Derivative(v, (t, 2)), sp.diff(vv, t)).subs(sp.Derivative(v, t), vv)
chk('L1[t*int J/((t^2-1)t^2)] = f', e - f1)
chk('J(1)=0 (removable horizon singularity)', J.subs(t, 1))
X10 = 10 * I1w
e = psub((t**2 - 1) * (t * sp.diff(X10, t) - X10))
chk('closed inverse 10*I1(w) has first integral J', sp.simplify(sp.expand_log(sp.expand(e - J), force=True)))
# growing-power squared log: t * primitive of t^-1 (a log t + b ell)
c1 = sp.expand(integ.coeff(eps, 1))
print('    [t^-1] integrand =', c1, ' -> k^3 t * (.) gives k^2 u terms with log^2: absorbed by a_3(ell)')

print('== main-text cross-check: [int_k^1 u^2 Y du]_{log k} = -16/225 k^5 with L2 Y = 2u^2, Y(1)=0')
Lk = sp.symbols('L', positive=True)
prim2 = B1 * lam + R(4, 45) * lam - D0 + R(7, 6) * t**5 / 5 - t**4 / 4 - R(4, 27) * t**3
chk('primitive of t^2 Y*', sp.diff(prim2, t) - t**2 * Ys)
cL = (Ys / H2).subs(t, Lk)
tot = (prim2.subs(t, Lk) - prim2.subs(t, 1)) - cL * (B1.subs(t, Lk) - R(4, 45))
ta = sp.series(tot.subs(sp.log(Lk + 1), lt + sp.log(1 + eps)).subs(Lk, 1 / eps), eps, 0, 3).removeO()
c = sp.expand(ta).coeff(eps, 0).coeff(lt, 1)
print('    L^0 log L coefficient:', c)
chk('residue -16/225', -R(2, 5) * c + R(16, 225))
chk('F coefficient (1/2)*5*(5/2)*(-16/225) = -4/9', R(1, 2) * 5 * R(5, 2) * (-R(16, 225)) + R(4, 9))
chk('L7 pairing 3*(16/27) = 4*(4/9)', 3 * R(16, 27) - 4 * R(4, 9))
print(f'\n{sum(ok)}/{len(ok)} passed')
