"""Numerical core (numpy / mpmath), independent of the sympy code in cubic4d.py.
Conventions as in the paper: D(y) = d_abc y^a y^b y^c / 6, K = -log 8D(y),
W = q0 + q_a t^a + p^a D_a(t) - p^0 D(t), V = e^K (|W|^2 + g^{ab} D_aW conj(D_bW)).
Charges are ordered (q0, q_1..q_n ; p^0, p^1..p^n).
"""
import itertools
import numpy as np
import mpmath as mp


def dtensor(kappa, n):
    d = np.zeros((n, n, n))
    for (a, b, c), v in kappa.items():
        for perm in set(itertools.permutations((a, b, c))):
            d[perm] = v
    return d


D_BIC = dtensor({(0, 0, 1): 3, (0, 1, 1): 3}, 2)
D_18 = dtensor({(0, 0, 0): 9, (0, 0, 1): 3, (0, 1, 1): 1}, 2)

# generators of the cone of effective divisors, in the same basis as p^a (and y^a)
# bicubic: Eff = Nef = cone(J1, J2) (both walls are elliptic-fibration walls, J_a^3 = 0)
# degree 18 (elliptic fibration over P^2, basis (H, L) with H = E + 3L): Eff = cone(L, E), E = H - 3L
EFF = {'bicubic': np.array([[1.0, 0.0], [0.0, 1.0]]), 'deg18': np.array([[0.0, 1.0], [1.0, -3.0]])}
NAMES = {'bicubic': ('J1', 'J2'), 'deg18': ('L', 'E')}
DT = {'bicubic': D_BIC, 'deg18': D_18}


def Dc(d, t):
    return np.einsum('abc,a,b,c', d, t, t, t) / 6


def Da(d, t):
    return np.einsum('abc,b,c', d, t, t) / 2


def Dab(d, t):
    return np.einsum('abc,c', d, t)


def metric(d, y):
    Dv = Dc(d, y)
    da = Da(d, y)
    return (np.outer(da, da) / Dv**2 - Dab(d, y) / Dv) / 4


def W_of(d, ch, t):
    n = d.shape[0]
    q0, q, p0, p = ch[0], np.asarray(ch[1:n + 1], float), ch[n + 1], np.asarray(ch[n + 2:], float)
    return q0 + q @ t + p @ Da(d, t) - p0 * Dc(d, t)


def Z_abs(d, ch, x, y):
    """|Z| = e^{K/2} |W|."""
    t = np.asarray(x, float) + 1j * np.asarray(y, float)
    return abs(W_of(d, ch, t)) / np.sqrt(8 * Dc(d, np.asarray(y, float)))


def V_of(d, ch, x, y):
    n = d.shape[0]
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    t = x + 1j * y
    q, p0, p = np.asarray(ch[1:n + 1], float), ch[n + 1], np.asarray(ch[n + 2:], float)
    Wv = W_of(d, ch, t)
    dW = q + Dab(d, t) @ p - p0 * Da(d, t)
    Dv = Dc(d, y)
    Ka = 0.5j * Da(d, y) / Dv
    DW = dW + Ka * Wv
    ginv = np.linalg.inv(metric(d, y))
    return float((abs(Wv)**2 + np.real(DW @ ginv @ np.conj(DW))) / (8 * Dv))


# ---- mpmath version for accurate Hessians by numerical differentiation
def V_mp(d, ch, vec):
    n = d.shape[0]
    x = [vec[i] for i in range(n)]
    y = [vec[n + i] for i in range(n)]
    t = [mp.mpc(x[i], y[i]) for i in range(n)]
    q0, q, p0, p = ch[0], ch[1:n + 1], ch[n + 1], ch[n + 2:]
    def D_(v):
        return sum(mp.mpf(d[a, b, c]) * v[a] * v[b] * v[c] for a in range(n) for b in range(n) for c in range(n)) / 6
    def Da_(v):
        return [sum(mp.mpf(d[a, b, c]) * v[b] * v[c] for b in range(n) for c in range(n)) / 2 for a in range(n)]
    def Dab_(v):
        return [[sum(mp.mpf(d[a, b, c]) * v[c] for c in range(n)) for b in range(n)] for a in range(n)]
    Dt, Dat, Dabt = D_(t), Da_(t), Dab_(t)
    Wv = q0 + sum(q[a] * t[a] for a in range(n)) + sum(p[a] * Dat[a] for a in range(n)) - p0 * Dt
    dW = [q[a] + sum(Dabt[a][b] * p[b] for b in range(n)) - p0 * Dat[a] for a in range(n)]
    Dy, Day, Daby = D_(y), Da_(y), Dab_(y)
    DW = [dW[a] + mp.mpc(0, 0.5) * Day[a] / Dy * Wv for a in range(n)]
    g = mp.matrix(n, n)
    for a in range(n):
        for b in range(n):
            g[a, b] = (Day[a] * Day[b] / Dy**2 - Daby[a][b] / Dy) / 4
    gi = mp.inverse(g)
    s = abs(Wv)**2
    for a in range(n):
        for b in range(n):
            s += mp.re(DW[a] * gi[a, b] * mp.conj(DW[b]))
    return s / (8 * Dy), g


def spectrum_mp(d, ch, pt, dps=30):
    """normalized Hessian eigenvalues (sorted), V*, relative gradient norm; numerical differentiation."""
    mp.mp.dps = dps
    n = d.shape[0]
    pt = [mp.mpf(v) for v in pt]
    f = lambda *a: V_mp(d, ch, a)[0]
    Vs, g = V_mp(d, ch, pt)
    N = 2 * n
    H = mp.matrix(N, N)
    gr = mp.matrix(N, 1)
    for i in range(N):
        o = [0] * N
        o[i] = 1
        gr[i] = mp.diff(f, pt, tuple(o))
        for j in range(i, N):
            o2 = [0] * N
            o2[i] += 1
            o2[j] += 1
            H[i, j] = H[j, i] = mp.diff(f, pt, tuple(o2))
    G = mp.zeros(N)
    for a in range(n):
        for b in range(n):
            G[a, b] = g[a, b]
            G[a + n, b + n] = g[a, b]
    Gi = mp.inverse(G)
    Hn = Gi * H / (2 * Vs)
    ev = sorted(mp.re(e) for e in mp.eig(Hn)[0])
    res = mp.sqrt((gr.T * Gi * gr)[0]) / Vs
    return [float(e) for e in ev], float(Vs), float(res), Hn


def c_of_h(h):
    return (-1 + np.sqrt(1 + 4 * h)) / 2 if h > -0.25 else float('nan')


def refine_mp(d, ch, guess, dps=30, iters=12):
    """Newton iteration on grad V = 0 with numerical derivatives (mpmath); returns point as floats (mp strings too)."""
    mp.mp.dps = dps
    N = 2 * d.shape[0]
    pt = [mp.mpf(v) for v in guess]
    f = lambda *a: V_mp(d, ch, a)[0]
    for _ in range(iters):
        gr = mp.matrix(N, 1)
        H = mp.matrix(N, N)
        for i in range(N):
            o = [0] * N
            o[i] = 1
            gr[i] = mp.diff(f, pt, tuple(o))
            for j in range(i, N):
                o2 = [0] * N
                o2[i] += 1
                o2[j] += 1
                H[i, j] = H[j, i] = mp.diff(f, pt, tuple(o2))
        step = mp.lu_solve(H, -gr)
        pt = [pt[i] + step[i] for i in range(N)]
        if max(abs(step[i]) for i in range(N)) < mp.mpf(10)**(-(dps - 8)):
            break
    return pt
