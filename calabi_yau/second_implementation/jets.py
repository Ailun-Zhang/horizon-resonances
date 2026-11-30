# jets.py -- independent implementation (verify2).
# Truncated multivariate Taylor polynomials ("jets") over a generic coefficient field,
# exact arithmetic in Q(sqrt2, sqrt33) and its complexification, and the N=2 cubic
# special-geometry black-hole potential built from these primitives.
from fractions import Fraction
import itertools


# ----------------------------------------------------------------------------- jets
class JetSpace:
    """Monomials in nvar real variables of total degree <= deg, with a product table."""
    level = 0

    def __init__(self, nvar, deg):
        self.nvar, self.deg = nvar, deg
        monos = []
        for d in range(deg + 1):
            for combo in itertools.combinations_with_replacement(range(nvar), d):
                e = [0] * nvar
                for k in combo:
                    e[k] += 1
                monos.append(tuple(e))
        self.monos = monos
        self.n = len(monos)
        self.index = {m: i for i, m in enumerate(monos)}
        self.degs = [sum(m) for m in monos]
        self.table = []
        for i, mi in enumerate(monos):
            row = []
            for j, mj in enumerate(monos):
                if self.degs[i] + self.degs[j] <= deg:
                    row.append((j, self.index[tuple(a + b for a, b in zip(mi, mj))]))
            self.table.append(row)
        self.var_index = [self.index.get(tuple(1 if k == v else 0 for k in range(nvar)))
                          for v in range(nvar)]

    def const(self, c):
        cs = [0] * self.n
        cs[0] = c
        return Jet(self, cs)

    def var(self, v, c0):
        """jet of  c0 + delta_v"""
        cs = [0] * self.n
        cs[0] = c0
        if self.deg >= 1:
            cs[self.var_index[v]] = 1
        return Jet(self, cs)

    def factorial_weight(self, mono):
        w = 1
        for a in mono:
            for k in range(2, a + 1):
                w *= k
        return w

    def deriv(self, jet, orders):
        """partial derivative at 0; orders = tuple of variable indices, e.g. (0,3,3)"""
        e = [0] * self.nvar
        for v in orders:
            e[v] += 1
        e = tuple(e)
        return jet.c[self.index[e]] * self.factorial_weight(e)


def _iszero(a):
    return (not isinstance(a, Jet)) and a == 0


def _lvl(o):
    # nesting level: plain scalars -1, ordinary jets 0, series-of-jets 1
    return o.sp.level if isinstance(o, Jet) else -1


class Jet:
    __slots__ = ('sp', 'c')

    def __init__(self, sp, c):
        self.sp, self.c = sp, c

    def __add__(self, o):
        lo = _lvl(o)
        if lo == self.sp.level:
            return Jet(self.sp, [a + b for a, b in zip(self.c, o.c)])
        if lo > self.sp.level:
            return NotImplemented
        c = list(self.c)
        c[0] = c[0] + o
        return Jet(self.sp, c)

    __radd__ = __add__

    def __neg__(self):
        return Jet(self.sp, [-a for a in self.c])

    def __sub__(self, o):
        return self + (-o)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        lo = _lvl(o)
        if lo > self.sp.level:
            return NotImplemented
        if lo == self.sp.level:
            res = [0] * self.sp.n
            oc = o.c
            for i, a in enumerate(self.c):
                if _iszero(a):
                    continue
                for j, k in self.sp.table[i]:
                    b = oc[j]
                    if _iszero(b):
                        continue
                    res[k] = res[k] + a * b
            return Jet(self.sp, res)
        return Jet(self.sp, [a * o for a in self.c])

    __rmul__ = __mul__

    def inv(self):
        f0 = self.c[0]
        r0 = 1 / f0
        g = Jet(self.sp, [0] + [-(a * r0) for a in self.c[1:]])  # -(f - f0)/f0
        res = self.sp.const(1)
        term = self.sp.const(1)
        for _ in range(self.sp.deg):
            term = term * g
            res = res + term
        return res * r0

    def __truediv__(self, o):
        lo = _lvl(o)
        if lo > self.sp.level:
            return NotImplemented
        if lo == self.sp.level:
            return self * o.inv()
        return self * (1 / o)

    def __rtruediv__(self, o):
        return self.inv() * o

    def conj(self):
        return Jet(self.sp, [a.conjugate() if not isinstance(a, int) else a for a in self.c])

    conjugate = conj

    def map(self, f):
        return Jet(self.sp, [f(a) for a in self.c])


def jet_matinv(A):
    """Gauss-Jordan inverse of a small square matrix of Jets (no pivoting needed here:
    the matrices are positive definite metrics)."""
    n = len(A)
    sp = A[0][0].sp
    M = [[A[i][j] for j in range(n)] + [sp.const(1 if i == j else 0) for j in range(n)]
         for i in range(n)]
    for col in range(n):
        piv = M[col][col].inv()
        M[col] = [e * piv for e in M[col]]
        for r in range(n):
            if r != col:
                f = M[r][col]
                M[r] = [M[r][j] - f * M[col][j] for j in range(2 * n)]
    return [[M[i][n + j] for j in range(n)] for i in range(n)]


# ----------------------------------------------------------------- exact field Q(s2,s33)
class QF:
    """a + b*sqrt2 + c*sqrt33 + d*sqrt66,  a,b,c,d rational."""
    __slots__ = ('a', 'b', 'c', 'd')

    def __init__(self, a=0, b=0, c=0, d=0):
        self.a, self.b, self.c, self.d = Fraction(a), Fraction(b), Fraction(c), Fraction(d)

    @staticmethod
    def _co(o):
        if isinstance(o, QF):
            return o
        if isinstance(o, (int, Fraction)):
            return QF(o)
        return None

    def __add__(self, o):
        o = QF._co(o)
        if o is None:
            return NotImplemented
        return QF(self.a + o.a, self.b + o.b, self.c + o.c, self.d + o.d)

    __radd__ = __add__

    def __neg__(self):
        return QF(-self.a, -self.b, -self.c, -self.d)

    def __sub__(self, o):
        o = QF._co(o)
        if o is None:
            return NotImplemented
        return QF(self.a - o.a, self.b - o.b, self.c - o.c, self.d - o.d)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        o = QF._co(o)
        if o is None:
            return NotImplemented
        a1, b1, c1, d1 = self.a, self.b, self.c, self.d
        a2, b2, c2, d2 = o.a, o.b, o.c, o.d
        return QF(a1 * a2 + 2 * b1 * b2 + 33 * c1 * c2 + 66 * d1 * d2,
                  a1 * b2 + b1 * a2 + 33 * (c1 * d2 + d1 * c2),
                  a1 * c2 + c1 * a2 + 2 * (b1 * d2 + d1 * b2),
                  a1 * d2 + d1 * a2 + b1 * c2 + c1 * b2)

    __rmul__ = __mul__

    def inv(self):
        c33 = QF(self.a, self.b, -self.c, -self.d)       # sqrt33 -> -sqrt33
        N = self * c33                                     # in Q(sqrt2)
        assert N.c == 0 and N.d == 0
        c2 = QF(N.a, -N.b, 0, 0)
        den = N.a * N.a - 2 * N.b * N.b
        r = c33 * c2
        return QF(r.a / den, r.b / den, r.c / den, r.d / den)

    def __truediv__(self, o):
        o = QF._co(o)
        if o is None:
            return NotImplemented
        return self * o.inv()

    def __rtruediv__(self, o):
        return QF._co(o) * self.inv()

    def __eq__(self, o):
        o = QF._co(o)
        if o is None:
            return NotImplemented
        return self.a == o.a and self.b == o.b and self.c == o.c and self.d == o.d

    def __hash__(self):
        return hash((self.a, self.b, self.c, self.d))

    def conjugate(self):
        return self

    def to_mp(self, mp):
        s2, s33, s66 = mp.sqrt(2), mp.sqrt(33), mp.sqrt(66)
        f = lambda q: mp.mpf(q.numerator) / q.denominator
        return f(self.a) + f(self.b) * s2 + f(self.c) * s33 + f(self.d) * s66

    def __repr__(self):
        return f"({self.a}) + ({self.b})s2 + ({self.c})s33 + ({self.d})s66"


class Cplx:
    """complex numbers over a real field type (here QF)."""
    __slots__ = ('re', 'im')

    def __init__(self, re, im=0):
        self.re, self.im = re, im

    @staticmethod
    def _co(o):
        if isinstance(o, Cplx):
            return o
        if isinstance(o, (int, Fraction, QF)):
            return Cplx(o, 0)
        return None

    def __add__(self, o):
        o = Cplx._co(o)
        return Cplx(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __neg__(self):
        return Cplx(-self.re, -self.im)

    def __sub__(self, o):
        o = Cplx._co(o)
        return Cplx(self.re - o.re, self.im - o.im)

    def __rsub__(self, o):
        return (-self) + o

    def __mul__(self, o):
        o = Cplx._co(o)
        return Cplx(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def inv(self):
        den = self.re * self.re + self.im * self.im
        if not isinstance(den, QF):
            den = QF(den)
        r = den.inv()
        return Cplx(self.re * r, -(self.im * r))

    def __truediv__(self, o):
        return self * Cplx._co(o).inv()

    def __rtruediv__(self, o):
        return Cplx._co(o) * self.inv()

    def __eq__(self, o):
        o = Cplx._co(o)
        return self.re == o.re and self.im == o.im

    def conjugate(self):
        return Cplx(self.re, -self.im)

    def __repr__(self):
        return f"[{self.re}] + i[{self.im}]"


# -------------------------------------------------------- N=2 cubic black-hole potential
def cubic_parts(v, d, n):
    """for a vector of jets v: N = (1/6) d vvv, N_a = (1/2) d_abc v^b v^c, N_ab = d_abc v^c"""
    Nab = [[None] * n for _ in range(n)]
    for a in range(n):
        for b in range(n):
            acc = 0
            for c in range(n):
                if d[a][b][c] != 0:
                    acc = v[c] * d[a][b][c] + acc
            Nab[a][b] = acc
    Na = []
    for a in range(n):
        acc = 0
        for b in range(n):
            if not (isinstance(Nab[a][b], int) and Nab[a][b] == 0):
                acc = Nab[a][b] * v[b] + acc
        Na.append(acc * Fraction(1, 2))
    N = 0
    for a in range(n):
        if not (isinstance(Na[a], int) and Na[a] == 0):
            N = Na[a] * v[a] + N
    N = N * Fraction(1, 3)
    return N, Na, Nab


def bh_potential(sp, n, d, charges, x0, y0, I, half, deg_ok=True):
    """Jets (around (x0,y0); variable order x_1..x_n, y_1..y_n) of
         V = |Z|^2 + g^{ab} D_aZ conj(D_bZ),  F = -(1/6) d X^3/X^0, K = -log(8 vol).
    charges = (q0, [q_a], p0, [p^a]).  I = imaginary unit in the coefficient field,
    half = 1/2 in the field.  Returns dict with V, g (jets), Z, DZ (as e^{K/2}-free W's) etc."""
    xs = [sp.var(a, x0[a]) for a in range(n)]
    ys = [sp.var(n + a, y0[a]) for a in range(n)]
    return bh_from_coords(xs, ys, n, d, charges, I, half)


def bh_from_coords(xs, ys, n, d, charges, I, half):
    """same as bh_potential but for given coordinate jets xs, ys (possibly nested)"""
    q0, q, p0, p = charges
    ts = [xs[a] + ys[a] * I for a in range(n)]
    Nt, Nat, Nabt = cubic_parts(ts, d, n)
    Ny, Nay, Naby = cubic_parts(ys, d, n)
    # W = q_L X^L - p^L F_L ;  F_0 = N(t), F_a = -N_a(t)
    W = Nt * (-p0) + q0
    for a in range(n):
        W = W + ts[a] * q[a] + Nat[a] * p[a]
    dW = []
    for a in range(n):
        acc = Nat[a] * (-p0) + q[a]
        for b in range(n):
            if p[b] != 0:
                acc = acc + Nabt[a][b] * p[b]
        dW.append(acc)
    invN = Ny.inv()
    eK = invN * Fraction(1, 8)
    Ka = [Nay[a] * invN * (I * half) for a in range(n)]          # dK/dt^a
    g = [[(Naby[a][b] * invN * (-1) + Nay[a] * Nay[b] * invN * invN) * Fraction(1, 4)
          for b in range(n)] for a in range(n)]
    ginv = jet_matinv(g)
    DW = [dW[a] + Ka[a] * W for a in range(n)]
    S = W * W.conj()
    for a in range(n):
        for b in range(n):
            S = S + ginv[a][b] * DW[a] * DW[b].conj()
    V = eK * S
    return dict(V=V, g=g, ginv=ginv, W=W, DW=DW, eK=eK, Ny=Ny)
