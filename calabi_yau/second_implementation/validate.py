# validate.py -- cross-checks of the jet implementation of V (verify2)
#  (1) V from  |Z|^2 + g^{ab} D_aZ conj(D_bZ)  (jets, degree 0)  vs  -1/2 Q^T M(N) Q
#      (period-matrix formula, completely separate code path)
#  (2) jet derivatives (orders 1..3) vs mpmath finite differences
import sys, os, random, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from jets import JetSpace, bh_potential

mp.mp.dps = 40


class _Tee:
    def __init__(self, path):
        self.f, self.o = open(path, 'w'), sys.stdout

    def write(self, s):
        self.o.write(s)
        self.f.write(s)
        self.f.flush()

    def flush(self):
        self.o.flush()


sys.stdout = _Tee(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'validate.log'))


def dtens(n, ent):
    d = [[[0] * n for _ in range(n)] for _ in range(n)]
    for (a, b, c), v in ent.items():
        for p in set(itertools.permutations((a, b, c))):
            d[p[0]][p[1]][p[2]] = v
    return d


def V_jet(d, ch, x, y, deg=0):
    n = len(x)
    sp = JetSpace(2 * n, deg)
    out = bh_potential(sp, n, d, ch, x, y, mp.mpc(0, 1), mp.mpf(1) / 2)
    return sp, out['V'].map(lambda a: mp.re(a))


def V_period(d, ch, x, y):
    n = len(x)
    t = [mp.mpc(x[a], y[a]) for a in range(n)]
    Nab = [[mp.fsum(d[a][b][c] * t[c] for c in range(n)) for b in range(n)] for a in range(n)]
    Na = [mp.fsum(Nab[a][b] * t[b] for b in range(n)) / 2 for a in range(n)]
    N = mp.fsum(Na[a] * t[a] for a in range(n)) / 3
    F = mp.matrix(n + 1, n + 1)
    F[0, 0] = -2 * N
    for a in range(n):
        F[0, a + 1] = F[a + 1, 0] = Na[a]
        for b in range(n):
            F[a + 1, b + 1] = -Nab[a][b]
    X = mp.matrix([1] + t)
    ImF = mp.matrix(n + 1, n + 1)
    for i in range(n + 1):
        for j in range(n + 1):
            ImF[i, j] = mp.im(F[i, j])
    ImFX = ImF * X
    XImFX = (X.T * ImF * X)[0, 0]
    NN = mp.matrix(n + 1, n + 1)
    for i in range(n + 1):
        for j in range(n + 1):
            NN[i, j] = mp.conj(F[i, j]) + 2j * ImFX[i] * ImFX[j] / XImFX
    R = mp.matrix(n + 1, n + 1)
    Im = mp.matrix(n + 1, n + 1)
    for i in range(n + 1):
        for j in range(n + 1):
            R[i, j], Im[i, j] = mp.re(NN[i, j]), mp.im(NN[i, j])
    Ii = Im ** -1
    A = Im + R * Ii * R
    B = -R * Ii
    C = -Ii * R
    D = Ii
    q0, q, p0, p = ch
    P = mp.matrix([p0] + list(p))
    Qv = mp.matrix([q0] + list(q))
    val = (P.T * A * P + P.T * B * Qv + Qv.T * C * P + Qv.T * D * Qv)[0, 0]
    return -val / 2


models = {}
s2, s66 = mp.sqrt(2), mp.sqrt(66)
models['chunk1'] = (dtens(3, {(0, 0, 0): 6, (0, 1, 1): -2, (0, 2, 2): -2,
                              (1, 1, 1): -2 * s66 / 3, (1, 2, 2): (s66 - 9 * s2) / 6}),
                    (mp.mpf(0), [s66 / 8, 1, 0], 3 * s2 / 8, [0, 0, 0]))
models['bicubic'] = (dtens(2, {(0, 0, 1): 3, (0, 1, 1): 3}),
                     (mp.mpf(-5000), [600, -400], mp.mpf(6), [30, -20]))

random.seed(7)
for name, (d, ch) in models.items():
    n = len(d)
    for trial in range(3):
        x = [mp.mpf(random.uniform(-2, 2)) for _ in range(n)]
        if name == 'chunk1':
            y = [mp.mpf(random.uniform(0.9, 1.4)), mp.mpf(random.uniform(-0.15, 0.15)),
                 mp.mpf(random.uniform(-0.15, 0.15))]
        else:
            y = [mp.mpf(random.uniform(0.5, 5)) for _ in range(n)]
        sp, Vj = V_jet(d, ch, x, y)
        Vp = V_period(d, ch, x, y)
        print(f"{name} trial {trial}: V_jet = {mp.nstr(Vj.c[0], 25)}   V_period = "
              f"{mp.nstr(mp.re(Vp), 25)}   rel.diff = {mp.nstr(abs(Vj.c[0] - Vp) / abs(Vp), 3)}")

# finite-difference check of jet derivatives (bicubic, random point)
d, ch = models['bicubic']
x0 = [mp.mpf('4.3'), mp.mpf('-5.1')]
y0 = [mp.mpf('4.7'), mp.mpf('3.2')]
sp, Vj = V_jet(d, ch, x0, y0, deg=3)


def Vplain(*z):
    return V_jet(d, ch, [z[0], z[1]], [z[2], z[3]], deg=0)[1].c[0]


worst = 0
for orders in [(0,), (3,), (0, 2), (1, 1), (2, 3), (0, 1, 2), (3, 3, 3), (0, 0, 3), (1, 2, 2)]:
    e = [0] * 4
    for v in orders:
        e[v] += 1
    fd = mp.diff(Vplain, (x0[0], x0[1], y0[0], y0[1]), tuple(e))
    jd = sp.deriv(Vj, orders)
    rel = abs(fd - jd) / max(abs(jd), mp.mpf(1e-30))
    worst = max(worst, rel)
    print(f"bicubic d{orders}: jet = {mp.nstr(jd, 20)}  finite-diff = {mp.nstr(fd, 20)}  rel = {mp.nstr(rel, 3)}")
print("worst relative difference jet vs finite differences:", mp.nstr(worst, 3))
