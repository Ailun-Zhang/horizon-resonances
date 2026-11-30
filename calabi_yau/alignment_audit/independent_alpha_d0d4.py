"""Independent check of the alpha'-corrected D0-D4 spectrum of the bicubic.

Built directly from the prepotential F = -(1/6) k_abc X^a X^b X^c / X^0 + i eps (X^0)^2, without the survey code:
  e^{-K} = i (Xbar^L F_L - X^L Fbar_L),  W = q_L X^L - p^L F_L,  D_a W = d_a W + (d_a K) W,
  V = e^K ( |W|^2 + g^{a bbar} D_aW conj(D_bW) ),  g_{a bbar} = d_a d_bbar K.
Exponents: c(c+1) in spec( G^{-1} Hess V / (2V) ) at the critical point, G = g (+) g on (x, y).
Expected (survey table): classical D=100 -> c = (0.005758, 1.003834, 1.009654, 2.005751).
"""
import sympy as sp
import mpmath as mp

mp.mp.dps = 40
x1, x2, y1, y2 = sp.symbols("x1 x2 y1 y2", real=True)
t = [x1 + sp.I * y1, x2 + sp.I * y2]
tb = [x1 - sp.I * y1, x2 - sp.I * y2]
kap = {(0, 0, 0): 0, (0, 0, 1): 3, (0, 1, 1): 3, (1, 1, 1): 0}
def k(a, b, c):
    return kap[tuple(sorted((a, b, c)))]
chi = -162
eps = sp.Float(chi) * sp.zeta(3) / (16 * sp.pi**3)

# prepotential derivatives in special coordinates (X^0 = 1)
def Dcub(z):
    return sp.Rational(1, 6) * sum(k(a, b, c) * z[a] * z[b] * z[c] for a in range(2) for b in range(2) for c in range(2))
def Da(z, a):
    return sp.Rational(1, 2) * sum(k(a, b, c) * z[b] * z[c] for b in range(2) for c in range(2))
F0 = Dcub(t) + 2 * sp.I * eps          # dF/dX^0 at X^0 = 1
Fa = [-Da(t, a) for a in range(2)]      # dF/dX^a
F0b = sp.conjugate(F0)
Fab = [sp.conjugate(f) for f in Fa]
eK_inv = sp.I * ((F0 - F0b) + sum(tb[a] * Fa[a] - t[a] * Fab[a] for a in range(2)))
eK_inv = sp.simplify(sp.expand(eK_inv))
print("e^{-K} =", sp.simplify(eK_inv))
K = -sp.log(eK_inv)

# holomorphic derivatives d/dt = (d/dx - i d/dy)/2
def dt(f, a):
    xs, ys = (x1, x2), (y1, y2)
    return (sp.diff(f, xs[a]) - sp.I * sp.diff(f, ys[a])) / 2
def dtb(f, a):
    xs, ys = (x1, x2), (y1, y2)
    return (sp.diff(f, xs[a]) + sp.I * sp.diff(f, ys[a])) / 2

g = sp.Matrix(2, 2, lambda a, b: sp.simplify(dt(dtb(K, b), a)))
ginv = g.inv()

def potential(charges):
    q0, q1, q2, p0, p1, p2 = [sp.nsimplify(c) for c in charges]
    q, p = [q1, q2], [p1, p2]
    W = q0 + q[0] * t[0] + q[1] * t[1] - p0 * F0 - (p[0] * Fa[0] + p[1] * Fa[1])
    DW = [dt(W, a) + dt(K, a) * W for a in range(2)]
    DWb = [sp.conjugate(d) for d in DW]
    V = sp.exp(K) * (W * sp.conjugate(W) + sum(ginv[a, b] * DW[a] * DWb[b] for a in range(2) for b in range(2)))
    return sp.simplify(sp.expand(V))  # real expression

s = (sp.Rational(100, 3)) ** sp.Rational(1, 3)       # classical point y = (s, s), D(y) = 3 s^3 = 100
charges = [100, 0, 0, 0, s, s]                        # aligned chart: p = y, q0 = D (v = 0, a = 1)
V = potential(charges)
coords = (x1, x2, y1, y2)
grad = [sp.diff(V, c) for c in coords]
hess = sp.hessian(V, coords)
fV = sp.lambdify(coords, V, "mpmath")
fgrad = sp.lambdify(coords, grad, "mpmath")
fhess = sp.lambdify(coords, hess, "mpmath")
fg = sp.lambdify(coords, g, "mpmath")

sv = mp.mpf(100) ** (mp.mpf(1) / 3) / mp.mpf(3) ** (mp.mpf(1) / 3)
start = [mp.mpf(0), mp.mpf(0), sv, sv]
sol = mp.findroot(lambda a, b, c, d: [mp.re(v) for v in fgrad(a, b, c, d)], start)
pt = [sol[i] for i in range(4)]
Vs = mp.re(fV(*pt))
H = mp.matrix([[mp.re(fhess(*pt)[i, j]) for j in range(4)] for i in range(4)])
gm = fg(*pt)
G = mp.zeros(4, 4)
for i in range(2):
    for j in range(2):
        G[i, j] = mp.re(gm[i, j]); G[i + 2, j + 2] = mp.re(gm[i, j])
L = mp.cholesky(G); Li = L ** -1
h = mp.eigsy(Li * H * Li.T / (2 * Vs), eigvals_only=True)
h = sorted([h[i] for i in range(4)])
c = [(mp.sqrt(1 + 4 * x) - 1) / 2 for x in h]
print("corrected critical point:", [mp.nstr(v, 12) for v in pt])
print("V* =", mp.nstr(Vs, 15), " eps =", mp.nstr(mp.mpf(sp.N(eps, 30)), 12))
print("h =", [mp.nstr(x, 10) for x in h])
print("c =", [mp.nstr(x, 8) for x in c])
