# Independent check of the inner hierarchy of L4 (degrees 0..3) on an explicit model:
# two scalars (x slow, y fast), curved target in Riemann normal coordinates with Gauss curvature kap,
# general cubic and quartic potential jets.  The exact equations (Eq. (A.12) in t=u/k) are expanded
# in k and compared with Eqs. (B.7a), (B.7c) and the cubic focusing equation after (B.7c).
import sympy as sp
t, k = sp.symbols('t k', positive=True)
A, Ds, kap, ell = sp.symbols('A D_s kappa ell', real=True)
c30, c21, c12, c03, c40, c31, c22 = sp.symbols('c30 c21 c12 c03 c40 c31 c22', real=True)
a, E, Bt, E3 = sp.symbols('a E Btilde E3', real=True)
R = sp.Rational
lam = sp.log(t + 1)
X, Y = sp.symbols('X Y')
# potential v = V/Q^2 and target metric (RNC to the order needed)
v = 1 + 2 * X**2 + 6 * Y**2 + c30 * X**3 + c21 * X**2 * Y + c12 * X * Y**2 + c03 * Y**3 + c40 * X**4 + c31 * X**3 * Y + c22 * X**2 * Y**2
G = sp.Matrix([[1 - kap * Y**2 / 3, kap * X * Y / 3], [kap * X * Y / 3, 1 - kap * X**2 / 3]])
Ginv = G.inv()
q = [X, Y]
Gam = [[[sum(Ginv[i, l] * (sp.diff(G[l, j], q[m]) + sp.diff(G[l, m], q[j]) - sp.diff(G[j, m], q[l])) for l in range(2)) / 2
         for m in range(2)] for j in range(2)] for i in range(2)]
gradv = [sum(Ginv[i, j] * sp.diff(v, q[j]) for j in range(2)) for i in range(2)]

# proof's data for this model
sA = A**2
P = c21 * A**2 / 10                      # Pi_2 T(A,A)=5P
T = lambda v1, v2: sp.Matrix([(3 * c30 * v1[0] * v2[0] + c21 * (v1[0] * v2[1] + v1[1] * v2[0]) + c12 * v1[1] * v2[1]) / 2,
                              (c21 * v1[0] * v2[0] + c12 * (v1[0] * v2[1] + v1[1] * v2[0]) + 3 * c03 * v1[1] * v2[1]) / 2])
Hm = sp.diag(2, 6)
Av = sp.Matrix([A, 0])
Z = (T(Av, Av)[0] - 4 * Ds * A) / 4
H2 = t**2 - R(1, 3)
Ys = H2 * lam + R(7, 6) * t**2 - t - R(4, 9)
beta = Bt + P * (ell - R(7, 6))
h = (Ds**2 + sA) / 2
X1, Y1, G1 = A * t, 0, Ds * t
X2 = Z * (t**2 - 1) + a * t
Y2 = P * Ys + beta * H2
G2 = -sA * t**2 / 2 + E * t + h
m = Ds * sA + 4 * A * Z
G3 = -m * t**3 / 6 - A * a * t**2 + E3 * t + Ds * E + A * a
X3 = sp.Function('X3')(t)
Y3 = sp.Function('Y3')(t)
G4 = sp.Function('G4')(t)
xs = k * X1 + k**2 * X2 + k**3 * X3
ys = k * Y1 + k**2 * Y2 + k**3 * Y3
g = 1 + k * G1 + k**2 * G2 + k**3 * G3 + k**4 * G4
qs = [xs, ys]
sub = {X: xs, Y: ys}
dq = [sp.diff(z, t) for z in qs]


def ser(e, n):
    e = sp.expand(sp.series(e, k, 0, n + 1).removeO())
    return [sp.simplify(e.coeff(k, j)) for j in range(n + 1)]


ok = []


def chk(name, e):
    e = sp.simplify(e)
    ok.append(e == 0)
    print(('PASS ' if e == 0 else 'FAIL ') + name + ('' if e == 0 else '   residual=' + str(e)))


# scalar equations
K = lambda vec: 2 * T(Av, vec) - 2 * Ds * Hm * vec
UA = sp.Matrix([2 * c40 * A**3, c31 * A**3 / 2])
q2 = sp.Matrix([X2, Y2])
F3 = t * K(q2) + t**3 * (UA - 2 * Ds * T(Av, Av)) + (3 * Ds**2 * t**2 - 2 * G2) * t * (Hm * Av)
for i in range(2):
    lhs = sp.diff((t**2 - 1) * dq[i], t) + (t**2 - 1) * sum(Gam[i][j][l].subs(sub) * dq[j] * dq[l] for j in range(2) for l in range(2)) \
        - gradv[i].subs(sub) / (2 * g**2)
    cs = ser(lhs, 3)
    for n in (0, 1, 2):
        chk(f'scalar eq component {i+1}, degree {n}', cs[n])
    cc = (i + 1) * (i + 2)
    L3 = sp.diff((t**2 - 1) * sp.diff([X3, Y3][i], t), t) - cc * [X3, Y3][i]
    chk(f'scalar eq component {i+1}, degree 3:  L q3 - Pi F3 (curvature kappa must drop out)', cs[3] - (L3 - F3[i]))
# decomposition of F3
w = t * (H2 * (ell + lam) - t - R(1, 18))
b3 = K(sp.Matrix([Z, 0])) + UA - 2 * Ds * T(Av, Av) + (3 * Ds**2 + sA) * (Hm * Av)
b2 = K(sp.Matrix([a, 0])) - 2 * E * (Hm * Av)
b1 = -K(sp.Matrix([Z, 0])) - 2 * h * (Hm * Av)
F3b = b3 * t**3 + b2 * t**2 + b1 * t + K(sp.Matrix([0, Bt])) * t * H2 + K(sp.Matrix([0, P])) * w
for i in range(2):
    chk(f'F3 decomposition, component {i+1}', sp.expand(F3[i] - F3b[i]))
chk('Pi_1 K P = 10 Gamma_A^* P  (model: Gamma_A^* y = c21 A y/10)', K(sp.Matrix([0, P]))[0] - 10 * (c21 * A / 10) * P)
# focusing and constraint
kin = sum(G[i, j].subs(sub) * dq[i] * dq[j] for i in range(2) for j in range(2))
foc = ser(sp.diff(g, t, 2) + g * kin, 3)
for n in range(4):
    chk(f'focusing, degree {n}', foc[n])
con = ser(v.subs(sub) - (g**2 - 2 * t * g * sp.diff(g, t) + (t**2 - 1) * (sp.diff(g, t)**2 + g**2 * kin)), 3)
for n in range(4):
    chk(f'constraint, degree {n}', con[n])
print(f'\n{sum(ok)}/{len(ok)} passed')
