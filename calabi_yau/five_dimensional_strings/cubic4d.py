"""Common tools for five-dimensional string checks: 4D N=2 black-hole potential of a cubic prepotential
F = -d_abc X^a X^b X^c/(6 X^0) in the conventions of the paper (D.1)-(D.3):
  K = -log(8 D(y)),  W = q0 + q_a t^a + p^a D_a(t) - p^0 D(t),  Z = e^{K/2} W,
  V = |Z|^2 + g^{a bbar} D_a Z conj(D_b Z),  g_{a bbar} = d_a d_bbar K.
Everything is built by direct differentiation of K and W (no derived formulas).
"""
import itertools
import sympy as sp
import mpmath as mp


def cubic_from_kappa(kappa, n):
    """kappa: dict {(a,b,c) sorted: value}.  Returns function D(vec) (sympy)."""
    def D(v):
        tot = 0
        for a, b, c in itertools.product(range(n), repeat=3):
            key = tuple(sorted((a, b, c)))
            tot += sp.Rational(1, 6) * kappa.get(key, 0) * v[a] * v[b] * v[c]
        return sp.expand(tot)
    return D


BICUBIC = cubic_from_kappa({(0, 0, 1): 3, (0, 1, 1): 3}, 2)             # 3/2 y1 y2 (y1+y2)
DEG18 = cubic_from_kappa({(0, 0, 0): 9, (0, 0, 1): 3, (0, 1, 1): 1}, 2)  # 1/2 y1 (3y1^2+3y1y2+y2^2)


class Model:
    def __init__(self, Dfun, n=2, simplify=True):
        self.n = n
        self.Dfun = Dfun
        self.x = sp.symbols('x1:%d' % (n + 1), real=True)
        self.y = sp.symbols('y1:%d' % (n + 1), positive=True)
        self.q0, self.p0 = sp.symbols('q0 p0', real=True)
        self.q = sp.symbols('q1:%d' % (n + 1), real=True)
        self.p = sp.symbols('p1:%d' % (n + 1), real=True)
        T = sp.symbols('T1:%d' % (n + 1))
        x, y = self.x, self.y
        Dt = Dfun(T)
        W = self.q0 + sum(self.q[a] * T[a] for a in range(n)) \
            + sum(self.p[a] * sp.diff(Dt, T[a]) for a in range(n)) - self.p0 * Dt
        Dy = Dfun(y)
        K = -sp.log(8 * Dy)
        g = sp.Matrix(n, n, lambda i, j: sp.diff(K, y[i], y[j]) / 4)
        Ka = [-sp.I / 2 * sp.diff(K, y[a]) for a in range(n)]      # dK/dt^a
        sub = {T[a]: x[a] + sp.I * y[a] for a in range(n)}
        Wv = sp.expand(W.subs(sub))
        DW = [sp.expand(sp.diff(W, T[a]).subs(sub)) + Ka[a] * Wv for a in range(n)]
        ginv = g.inv()
        Wr, Wi = sp.re(Wv), sp.im(Wv)
        DWr = [sp.re(sp.expand(d)) for d in DW]
        DWi = [sp.im(sp.expand(d)) for d in DW]
        V = sp.exp(K) * (Wr**2 + Wi**2 + sum(ginv[i, j] * (DWr[i] * DWr[j] + DWi[i] * DWi[j])
                                              for i in range(n) for j in range(n)))
        self.V = sp.simplify(V) if simplify else V
        self.g = g
        self.Z2 = sp.exp(K) * (Wr**2 + Wi**2)
        self.Wexpr = Wv
        self.K = K
        self.vars = list(x) + list(y)
        self.chs = [self.q0] + list(self.q) + [self.p0] + list(self.p)
        self._grad = [sp.diff(self.V, v) for v in self.vars]
        self._hess = sp.Matrix(2 * n, 2 * n, lambda i, j: sp.diff(self._grad[i], self.vars[j]))

    def numeric(self, charges, backend='mpmath'):
        """charges ordered (q0,q_1..q_n; p0,p^1..p^n). Returns dict of callables of (x..., y...)."""
        sub = dict(zip(self.chs, charges))
        f = lambda e: sp.lambdify(self.vars, e.subs(sub), backend)
        return dict(V=f(self.V), grad=f(sp.Matrix(self._grad)), hess=f(self._hess), g=f(self.g),
                    Z2=f(self.Z2), W=f(self.Wexpr), eK=f(sp.exp(self.K)))

    def spectrum(self, charges, pt):
        """normalized Hessian eigenvalues h of H = (2V)^-1 G^-1 d^2V, G = g(+)g; exponents c(c+1)=h."""
        n = self.n
        F = self.numeric(charges)
        Vs = F['V'](*pt)
        H = mp.matrix(F['hess'](*pt))
        gn = mp.matrix(F['g'](*pt))
        G = mp.zeros(2 * n)
        for i in range(n):
            for j in range(n):
                G[i, j] = gn[i, j]
                G[i + n, j + n] = gn[i, j]
        Hn = mp.inverse(G) * H / (2 * Vs)
        ev, evec = mp.eig(Hn)
        ev = [mp.re(e) for e in ev]
        gradn = mp.matrix(F['grad'](*pt))
        res = mp.sqrt((gradn.T * mp.inverse(G) * gradn)[0]) / Vs
        return dict(V=Vs, h=sorted(ev), Hn=Hn, residual=res, Z2overV=F['Z2'](*pt) / Vs)

    def refine(self, charges, guess, tol=1e-30):
        F = self.numeric(charges)
        sol = mp.findroot(lambda *a: list(F['grad'](*a)), guess, tol=tol, maxsteps=200,
                          J=lambda *a: F['hess'](*a))
        return [sol[i] for i in range(2 * self.n)]


def c_of_h(h):
    return (-1 + mp.sqrt(1 + 4 * h)) / 2 if h > -mp.mpf(1) / 4 else mp.nan
