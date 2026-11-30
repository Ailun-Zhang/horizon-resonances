# chunk1.py -- three-modulus counterexample: independent check (verify2)
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
import mpmath as mp
from jets import JetSpace, Jet, QF, Cplx, bh_potential

mp.mp.dps = 60
n = 3
NV = 2 * n          # real coords: x1,x2,x3,y1,y2,y3


def dtensor(entries, zero=0):
    d = [[[zero] * n for _ in range(n)] for _ in range(n)]
    import itertools
    for (a, b, c), val in entries.items():
        for perm in set(itertools.permutations((a, b, c))):
            d[perm[0]][perm[1]][perm[2]] = val
    return d


def setup(mode):
    if mode == 'mp':
        s2, s66 = mp.sqrt(2), mp.sqrt(66)
        ent = {(0, 0, 0): mp.mpf(6), (0, 1, 1): mp.mpf(-2), (0, 2, 2): mp.mpf(-2),
               (1, 1, 1): -2 * s66 / 3, (1, 2, 2): (s66 - 9 * s2) / 6}
        charges = (mp.mpf(0), [s66 / 8, mp.mpf(1), mp.mpf(0)], 3 * s2 / 8,
                   [mp.mpf(0)] * 3)
        x0 = [mp.mpf(0)] * 3
        y0 = [mp.mpf(1), mp.mpf(0), mp.mpf(0)]
        I = mp.mpc(0, 1)
        half = mp.mpf(1) / 2
    else:
        ent = {(0, 0, 0): QF(6), (0, 1, 1): QF(-2), (0, 2, 2): QF(-2),
               (1, 1, 1): QF(0, 0, 0, Fraction(-2, 3)),
               (1, 2, 2): QF(0, Fraction(-3, 2), 0, Fraction(1, 6))}
        charges = (QF(0), [QF(0, 0, 0, Fraction(1, 8)), QF(1), QF(0)],
                   QF(0, Fraction(3, 8), 0, 0), [QF(0)] * 3)
        x0 = [QF(0)] * 3
        y0 = [QF(1), QF(0), QF(0)]
        I = Cplx(QF(0), QF(1))
        half = QF(Fraction(1, 2))
    d = dtensor(ent, zero=0)
    return d, charges, x0, y0, I, half


def realpart(a, mode):
    if mode == 'mp':
        return mp.re(a) if isinstance(a, mp.mpc) else a
    if isinstance(a, Cplx):
        assert (a.im == 0), "imaginary part nonzero!"
        return a.re
    return a


def scal_matinv(A, one):
    m = len(A)
    M = [list(A[i]) + [one if i == j else 0 * one for j in range(m)] for i in range(m)]
    for col in range(m):
        p = M[col][col]
        assert not (p == 0)
        M[col] = [e / p for e in M[col]]
        for r in range(m):
            if r != col:
                f = M[r][col]
                if not (f == 0):
                    M[r] = [M[r][j] - f * M[col][j] for j in range(2 * m)]
    return [[M[i][m + j] for j in range(m)] for i in range(m)]


def compute(mode, deg=3):
    t0 = time.time()
    d, charges, x0, y0, I, half = setup(mode)
    sp = JetSpace(NV, deg)
    out = bh_potential(sp, n, d, charges, x0, y0, I, half)
    Vj = out['V'].map(lambda a: realpart(a, mode))
    if mode == 'mp':
        im_max = max(abs(mp.im(a)) if isinstance(a, mp.mpc) else 0 for a in out['V'].c)
    else:
        im_max = 0
    g = out['g']
    one = mp.mpf(1) if mode == 'mp' else QF(1)

    def G_jet(i, j):
        if (i < n) != (j < n):
            return None
        return g[i % n][j % n]

    V0 = Vj.c[0]
    grad = [sp.deriv(Vj, (i,)) for i in range(NV)]
    H = [[sp.deriv(Vj, (i, j)) for j in range(NV)] for i in range(NV)]
    T = [[[sp.deriv(Vj, (i, j, k)) for k in range(NV)] for j in range(NV)] for i in range(NV)]
    G = [[(G_jet(i, j).c[0] if G_jet(i, j) is not None else 0 * one) for j in range(NV)]
         for i in range(NV)]
    dG = [[[(sp.deriv(G_jet(i, j), (k,)) if G_jet(i, j) is not None else 0 * one)
            for k in range(NV)] for j in range(NV)] for i in range(NV)]   # dG[i][j][k] = d_k G_ij
    Ginv = scal_matinv(G, one)
    # Christoffel C^l_jk
    C = [[[sum((Ginv[l][m] * (dG[m][k][j] + dG[m][j][k] - dG[j][k][m]) for m in range(NV)),
               0 * one) * Fraction(1, 2)
           for k in range(NV)] for j in range(NV)] for l in range(NV)]
    nab3 = [[[T[i][j][k]
              - sum((C[l][j][k] * H[i][l] + C[l][i][j] * H[l][k] + C[l][i][k] * H[j][l]
                     for l in range(NV)), 0 * one)
              for k in range(NV)] for j in range(NV)] for i in range(NV)]
    M = [[sum((Ginv[i][m] * H[m][j] for m in range(NV)), 0 * one) / (2 * V0)
          for j in range(NV)] for i in range(NV)]
    return dict(V0=V0, grad=grad, H=H, T=T, G=G, Ginv=Ginv, C=C, nab3=nab3, M=M,
                im_max=im_max, time=time.time() - t0, sp=sp, Vj=Vj, out=out)


def charpoly_FL(M, one):
    """Faddeev-LeVerrier: returns coefficients c[0..m] of det(hI - M) = sum c_k h^k."""
    m = len(M)
    c = [0 * one] * (m + 1)
    c[m] = one
    Mk = [[0 * one] * m for _ in range(m)]
    for k in range(1, m + 1):
        # Mk = M * M_{k-1} + c_{m-k+1} I
        prod = [[sum((M[i][l] * Mk[l][j] for l in range(m)), 0 * one) for j in range(m)]
                for i in range(m)]
        Mk = [[prod[i][j] + (c[m - k + 1] if i == j else 0 * one) for j in range(m)]
              for i in range(m)]
        MMk = [[sum((M[i][l] * Mk[l][j] for l in range(m)), 0 * one) for j in range(m)]
               for i in range(m)]
        tr = sum((MMk[i][i] for i in range(m)), 0 * one)
        c[m - k] = -tr * Fraction(1, k)
    return c


def polymul(a, b, zero):
    r = [zero] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] = r[i + j] + x * y
    return r


if __name__ == '__main__':
    log = []

    def P(*a):
        s = ' '.join(str(x) for x in a)
        print(s, flush=True)
        log.append(s)

    # ---------------------------------------------------------------- 60-digit numerics
    R = compute('mp')
    P(f"[mp] jets built in {R['time']:.1f}s ; max |Im V coeff| = {mp.nstr(R['im_max'], 5)}")
    V0 = R['V0']
    P("[mp] V* =", mp.nstr(V0, 55), " ; V* - 9/16 =", mp.nstr(V0 - mp.mpf(9) / 16, 5))
    P("[mp] max |grad V| =", mp.nstr(max(abs(x) for x in R['grad']), 5))
    P("[mp] G diag =", [mp.nstr(R['G'][i][i], 20) for i in range(NV)])
    Mm = mp.matrix(R['M'])
    ev, er = mp.eig(Mm)
    ev = sorted([mp.re(e) for e in ev])
    s33 = mp.sqrt(33)
    hm = (15 + s33 - mp.sqrt(282 + 22 * s33)) / 6
    hp = (15 + s33 + mp.sqrt(282 + 22 * s33)) / 6
    claim = sorted([mp.mpf(2), mp.mpf(2), mp.mpf(6), (7 - s33) / 3, hm, hp])
    P("[mp] eigenvalues of G^-1 ddV/(2V)  vs claimed:")
    for a, b in zip(ev, claim):
        P("   ", mp.nstr(a, 50), "  claimed", mp.nstr(b, 25), "  diff", mp.nstr(a - b, 3),
          "  c =", mp.nstr((-1 + mp.sqrt(1 + 4 * a)) / 2, 20))
    # which eigenvectors are u1, u2, w ?
    s2, s3 = mp.sqrt(2), mp.sqrt(3)
    G = R['G']

    def unit(idx, fac):
        v = [mp.mpf(0)] * NV
        v[idx] = fac
        return v

    u1, u2, w = unit(3, 2 / s3), unit(2, s2), unit(4, s2)
    for name, v in (('u1', u1), ('u2', u2), ('w', w)):
        nrm = mp.fsum(G[i][j] * v[i] * v[j] for i in range(NV) for j in range(NV))
        Mv = [mp.fsum(R['M'][i][j] * v[j] for j in range(NV)) for i in range(NV)]
        lam = mp.fsum(Mv[i] * G[i][j] * v[j] for i in range(NV) for j in range(NV)) / nrm
        resid = max(abs(Mv[i] - lam * v[i]) for i in range(NV))
        P(f"[mp] {name}: |{name}|_G^2 = {mp.nstr(nrm, 30)} ; Rayleigh quotient = "
          f"{mp.nstr(lam, 40)} ; |M v - lam v|_inf = {mp.nstr(resid, 3)}")
    nab3 = R['nab3']

    def tri(a, b, c):
        return mp.fsum(nab3[i][j][k] * a[i] * b[j] * c[k]
                       for i in range(NV) for j in range(NV) for k in range(NV))

    us = [u1, u2]
    Rm = [[tri(w, us[i], us[j]) / (20 * V0) for j in range(2)] for i in range(2)]
    P("[mp] <w, Gamma(u_i,u_j)> = nabla^3V(w,u_i,u_j)/(20V):")
    for i in range(2):
        P("    ", [mp.nstr(Rm[i][j], 50) for j in range(2)])
    target = (9 - s33) / 15
    P("[mp] (9-sqrt33)/15 =", mp.nstr(target, 50), " diff(2,2) =", mp.nstr(Rm[1][1] - target, 3))
    # symmetry check of nabla^3 V and size of Christoffel contribution
    asym = max(abs(nab3[i][j][k] - nab3[j][i][k]) for i in range(NV) for j in range(NV)
               for k in range(NV))
    P("[mp] max |nab3_ijk - nab3_jik| =", mp.nstr(asym, 3))
    P("[mp] raw third derivatives:  V_{y2 y1 y1} =", mp.nstr(R['T'][4][3][3], 30),
      " V_{y2 x3 x3} =", mp.nstr(R['T'][4][2][2], 30), " V_{y2 y1 x3} =",
      mp.nstr(R['T'][4][3][2], 5))
    P("[mp] covariant:  nab3_{y2 y1 y1} =", mp.nstr(nab3[4][3][3], 30),
      " nab3_{y2 x3 x3} =", mp.nstr(nab3[4][2][2], 30), " nab3_{y2 y1 x3} =",
      mp.nstr(nab3[4][3][2], 5))
    # all eigenvectors (G-normalised) for the record
    P("[mp] eigen-decomposition (eigenvalue: G-normalised eigenvector in (x1,x2,x3,y1,y2,y3)):")
    evs, ers = mp.eig(Mm)
    for k in range(NV):
        v = [mp.re(ers[i, k]) for i in range(NV)]
        nrm = mp.sqrt(mp.fsum(G[i][j] * v[i] * v[j] for i in range(NV) for j in range(NV)))
        v = [x / nrm for x in v]
        P("    ", mp.nstr(mp.re(evs[k]), 15), ":", [mp.nstr(x, 12) for x in v])

    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'chunk1_mp.log'), 'w') as f:
        f.write('\n'.join(log) + '\n')

    # ----------------------------------------------------------------- exact arithmetic
    E = compute('exact')
    P(f"[exact] jets built in {E['time']:.1f}s")
    P("[exact] V* =", E['V0'])
    P("[exact] gradient components:", [str(x) for x in E['grad']])
    P("[exact] all grad == 0 :", all(x == 0 for x in E['grad']))
    cp = charpoly_FL(E['M'], QF(1))
    # claimed: (h-2)^2 (h-6) (h-(7-s33)/3) (h^2 - (15+s33)/3 h + (2 s33 - 6)/9)
    f1 = [QF(-2), QF(1)]
    f2 = [QF(-6), QF(1)]
    f3 = [QF(Fraction(-7, 3), 0, Fraction(1, 3), 0), QF(1)]
    f4 = [QF(Fraction(-6, 9), 0, Fraction(2, 9), 0), QF(-5, 0, Fraction(-1, 3), 0), QF(1)]
    cl = [QF(1)]
    for fac in (f1, f1, f2, f3, f4):
        cl = polymul(cl, fac, QF(0))
    P("[exact] char poly det(h - M) coefficients (h^0..h^6):")
    for k in range(7):
        P(f"    h^{k}: computed {cp[k]}   claimed {cl[k]}   equal: {cp[k] == cl[k]}")
    P("[exact] char poly == claimed product:", all(cp[k] == cl[k] for k in range(7)))
    n3 = E['nab3']
    V0e = E['V0']
    R11 = n3[4][3][3] * QF(0, Fraction(4, 3), 0, 0) / (V0e * 20)      # sqrt2 * (2/sqrt3)^2
    R22 = n3[4][2][2] * QF(0, 2, 0, 0) / (V0e * 20)                   # (sqrt2)^3
    P("[exact] nab3_{y2,y1,y1} =", n3[4][3][3], " nab3_{y2,y1,x3} =", n3[4][3][2],
      " nab3_{y2,x3,x3} =", n3[4][2][2])
    P("[exact] <w,Gamma(u1,u1)> =", R11)
    P("[exact] <w,Gamma(u1,u2)> = (4/sqrt3)*nab3_{y2,y1,x3}/(20V), nab3 entry =", n3[4][3][2])
    P("[exact] <w,Gamma(u2,u2)> =", R22, " == (9-sqrt33)/15 :",
      R22 == QF(Fraction(9, 15), 0, Fraction(-1, 15), 0))
    # exact eigen-relations for u1,u2,w (coordinate eigenvectors?)
    Me = E['M']
    for name, idx in (('u1 ~ d/dy1', 3), ('u2 ~ d/dx3', 2), ('w ~ d/dy2', 4)):
        col = [Me[i][idx] for i in range(NV)]
        offdiag_zero = all(col[i] == 0 for i in range(NV) if i != idx)
        P(f"[exact] {name}: M e = lambda e ? {offdiag_zero} ; lambda = {col[idx]}")
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'chunk1_full.log'), 'w') as f:
        f.write('\n'.join(log) + '\n')
