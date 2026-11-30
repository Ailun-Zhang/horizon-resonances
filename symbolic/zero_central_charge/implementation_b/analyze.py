"""Numeric (mpmath) spectral analysis of a jet: spectrum of H, unit eigenvectors,
resonance tensor in the eigenbasis."""
import itertools
import mpmath as mp
import sympy as sp
from engine import covariant

def analyze(J, subs, digits=40, tol=None):
    mp.mp.dps = digits
    tol = tol or mp.mpf(10) ** (-(digits - 12))
    Cv = covariant(J, subs=subs, numeric=digits + 10)
    N = 2 * J['n']
    tom = lambda z: mp.mpf(sp.N(z, digits + 10))
    G = mp.matrix(N, N); H = mp.matrix(N, N)
    for i in range(N):
        for j in range(N):
            G[i, j] = tom(Cv['G'][i, j]); H[i, j] = tom(Cv['H'][i, j])
    Q2 = tom(Cv['V0'])
    grad = max(abs(tom(z)) for z in Cv['grad'])
    Lc = mp.cholesky(G)            # G = Lc Lc^T  (also proves positivity)
    Li = mp.inverse(Lc)
    M = Li * H * Li.T / (2 * Q2)
    ev, W = mp.eigsy(M)
    E = Li.T * W                   # columns: G-unit eigenvectors in coordinates
    T = {}
    for key, val in Cv['T3'].items():
        T[key] = tom(val)
    def t3(a, b, c):
        tot = mp.mpf(0)
        for i in range(N):
            if abs(E[i, a]) < tol: continue
            for j in range(N):
                if abs(E[j, b]) < tol: continue
                for k in range(N):
                    if abs(E[k, c]) < tol: continue
                    tot += E[i, a] * E[j, b] * E[k, c] * T[tuple(sorted((i, j, k)))]
        return tot / (20 * Q2)
    return dict(Q2=Q2, grad=grad, ev=[ev[i] for i in range(N)], E=E, t3=t3, T=T, G=G, H=H, N=N)

def classes(ev, tol=1e-20):
    cl = {}
    for i, e in enumerate(ev):
        key = int(mp.nint(e)) if abs(e - mp.nint(e)) < tol else float(e)
        cl.setdefault(key, []).append(i)
    return cl
