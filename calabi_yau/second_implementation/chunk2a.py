# chunk2a.py -- bicubic CY (d112=d122=3): attractor + spectrum (verify2)
import sys, os, itertools, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from jets import JetSpace, bh_potential

mp.mp.dps = 70
HERE = os.path.dirname(os.path.abspath(__file__))
n = 2


class _Tee:
    def __init__(self, path):
        self.f = open(path, 'w')
        self.o = sys.stdout

    def write(self, s):
        self.o.write(s)
        self.f.write(s)
        self.f.flush()

    def flush(self):
        self.o.flush()


def model():
    d = [[[mp.mpf(0)] * n for _ in range(n)] for _ in range(n)]
    for (a, b, c), v in {(0, 0, 1): 3, (0, 1, 1): 3}.items():
        for p in set(itertools.permutations((a, b, c))):
            d[p[0]][p[1]][p[2]] = mp.mpf(v)
    charges = (mp.mpf(-5000), [mp.mpf(600), mp.mpf(-400)], mp.mpf(6), [mp.mpf(30), mp.mpf(-20)])
    return d, charges


def jets_at(phi, deg):
    d, ch = model()
    sp = JetSpace(4, deg)
    out = bh_potential(sp, n, d, ch, [phi[0], phi[1]], [phi[2], phi[3]], mp.mpc(0, 1),
                       mp.mpf(1) / 2)
    V = out['V'].map(lambda a: mp.re(a))
    return sp, V, out


def grad_hess(phi):
    sp, V, out = jets_at(phi, 2)
    g = [sp.deriv(V, (i,)) for i in range(4)]
    H = [[sp.deriv(V, (i, j)) for j in range(4)] for i in range(4)]
    return V.c[0], g, H, out, sp


if __name__ == '__main__':
    sys.stdout = _Tee(os.path.join(HERE, 'chunk2a.log'))
    phi = [mp.mpf('5.007982'), mp.mpf('-5.608327'), mp.mpf('4.911028'), mp.mpf('3.425326')]
    print("start  |grad V| =", mp.nstr(max(abs(x) for x in grad_hess(phi)[1]), 5))
    for it in range(30):
        V0, g, H, out, sp = grad_hess(phi)
        step = mp.lu_solve(mp.matrix(H), mp.matrix(g))
        phi = [phi[i] - step[i] for i in range(4)]
        gn = max(abs(x) for x in grad_hess(phi)[1])
        print(f"Newton {it}: |step| = {mp.nstr(max(abs(step[i]) for i in range(4)), 5)}  "
              f"|grad V| = {mp.nstr(gn, 5)}")
        if gn < mp.mpf(10) ** (-62):
            break
    V0, g, H, out, sp = grad_hess(phi)
    print("attractor (x1,x2;y1,y2):")
    for nm, v in zip(('x1', 'x2', 'y1', 'y2'), phi):
        print("   ", nm, "=", mp.nstr(v, 50))
    print("V* = Q^2 =", mp.nstr(V0, 50), "   S/pi = V*")
    W = out['W'].c[0]
    eK = out['eK'].c[0]
    Z2 = mp.re(eK * W * mp.conj(W))
    print("|Z|^2 =", mp.nstr(Z2, 30), "  |DZ|^2 = V*-|Z|^2 =", mp.nstr(V0 - Z2, 30))
    gm = [[mp.re(out['g'][a][b].c[0]) for b in range(2)] for a in range(2)]
    G = mp.matrix(4, 4)
    for a in range(2):
        for b in range(2):
            G[a, b] = G[a + 2, b + 2] = gm[a][b]
    M = G ** -1 * mp.matrix(H) / (2 * V0)
    ev, er = mp.eig(M)
    order = sorted(range(4), key=lambda k: mp.re(ev[k]))
    mus = [mp.re(ev[k]) for k in order]
    cs = [(-1 + mp.sqrt(1 + 4 * mu)) / 2 for mu in mus]
    print("eigenvalues mu of G^-1 ddV/(2V) and c = (-1+sqrt(1+4mu))/2 :")
    expected = ['0.2367652143', '0.5325677192', '1', '1.7612480620']
    vecs = []
    for k, mu, c, ex in zip(order, mus, cs, expected):
        v = [mp.re(er[i, k]) for i in range(4)]
        nrm = mp.sqrt(mp.fsum(G[i, j] * v[i] * v[j] for i in range(4) for j in range(4)))
        v = [x / nrm for x in v]
        imax = max(range(4), key=lambda i: abs(v[i]))
        if v[imax] < 0:
            v = [-x for x in v]
        vecs.append(v)
        print(f"   mu = {mp.nstr(mu, 40)}   c = {mp.nstr(c, 40)}   (expected {ex}; "
              f"diff {mp.nstr(c - mp.mpf(ex), 3)})")
        print("        G-unit eigenvector (x1,x2,y1,y2):", [mp.nstr(x, 15) for x in v])
    print("mu_3 - 2 =", mp.nstr(mus[2] - 2, 5), "  (c_3 - 1 =", mp.nstr(cs[2] - 1, 5), ")")
    orth = max(abs(mp.fsum(G[i, j] * vecs[a][i] * vecs[b][j] for i in range(4) for j in range(4))
                   - (1 if a == b else 0)) for a in range(4) for b in range(4))
    print("max |<v_a,v_b>_G - delta_ab| =", mp.nstr(orth, 3))
    print("Hessian of V positive definite? eigenvalues of H:",
          [mp.nstr(mp.re(e), 10) for e in mp.eig(mp.matrix(H))[0]])
    print("metric g at attractor:", [[mp.nstr(gm[a][b], 15) for b in range(2)] for a in range(2)])
    data = dict(phi=[mp.nstr(x, 65) for x in phi], V=mp.nstr(V0, 65),
                mu=[mp.nstr(x, 65) for x in mus], c=[mp.nstr(x, 65) for x in cs],
                vecs=[[mp.nstr(x, 65) for x in v] for v in vecs])
    with open(os.path.join(HERE, 'attractor.json'), 'w') as f:
        json.dump(data, f, indent=1)
