# radial.py -- static extremal radial equations for the bicubic model (verify2)
#   s = -log(r/Q), w = log(b/Q), Q^2 = V*
#   D_s phi_s - phi_s = e^{-2w} G^{-1} dV /(2 Q^2)
#   w_ss = 1 + w_s - e^{-2w} V/Q^2
#   constraint  C = (1+w_s)^2 + |phi_s|_G^2 - e^{-2w} V/Q^2 = 0
# metric ansatz  ds^2 = -e^{2U}dt^2 + e^{-2U}(dr^2 + r^2 dOmega^2),  b = e^{-U} r
import sys, os, itertools, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from jets import JetSpace, bh_potential

HERE = os.path.dirname(os.path.abspath(__file__))


class Model:
    def __init__(self, dps=60):
        mp.mp.dps = dps
        d = [[[mp.mpf(0)] * 2 for _ in range(2)] for _ in range(2)]
        for (a, b, c), v in {(0, 0, 1): 3, (0, 1, 1): 3}.items():
            for p in set(itertools.permutations((a, b, c))):
                d[p[0]][p[1]][p[2]] = mp.mpf(v)
        self.d = d
        self.ch = (mp.mpf(-5000), [mp.mpf(600), mp.mpf(-400)], mp.mpf(6), [mp.mpf(30), mp.mpf(-20)])
        self.sp = JetSpace(4, 1)
        self.I = mp.mpc(0, 1)
        self.half = mp.mpf(1) / 2
        with open(os.path.join(HERE, 'attractor.json')) as f:
            A = json.load(f)
        self.phis = [mp.mpf(x) for x in A['phi']]
        self.Q2 = mp.mpf(A['V'])
        self.mu = [mp.mpf(x) for x in A['mu']]
        self.c = [mp.mpf(x) for x in A['c']]
        self.v = [[mp.mpf(x) for x in vv] for vv in A['vecs']]
        V, dV, G, Ginv, Gam = self.fields(self.phis)
        self.Gs = G
        self.nevals = 0

    def fields(self, phi):
        sp = self.sp
        out = bh_potential(sp, 2, self.d, self.ch, [phi[0], phi[1]], [phi[2], phi[3]],
                           self.I, self.half)
        Vj = out['V']
        vi = sp.var_index
        V = mp.re(Vj.c[0])
        dV = [mp.re(Vj.c[vi[i]]) for i in range(4)]
        gj = out['g']
        g = [[mp.re(gj[a][b].c[0]) for b in range(2)] for a in range(2)]
        dg = [[[mp.re(gj[a][b].c[vi[2 + c]]) for c in range(2)] for b in range(2)] for a in range(2)]
        G = [[g[i % 2][j % 2] if (i < 2) == (j < 2) else mp.mpf(0) for j in range(4)] for i in range(4)]

        def dG(i, j, k):          # d_k G_ij
            if (i < 2) != (j < 2) or k < 2:
                return mp.mpf(0)
            return dg[i % 2][j % 2][k - 2]
        det = g[0][0] * g[1][1] - g[0][1] * g[1][0]
        gi = [[g[1][1] / det, -g[0][1] / det], [-g[1][0] / det, g[0][0] / det]]
        Ginv = [[gi[i % 2][j % 2] if (i < 2) == (j < 2) else mp.mpf(0) for j in range(4)]
                for i in range(4)]
        Gam = [[[mp.fsum(Ginv[l][m] * (dG(m, k, j) + dG(m, j, k) - dG(j, k, m)) for m in range(4)) / 2
                 for k in range(4)] for j in range(4)] for l in range(4)]
        return V, dV, G, Ginv, Gam

    def rhs(self, Y):
        self.nevals += 1
        dphi, ps, w, ws = Y[0:4], Y[4:8], Y[8], Y[9]
        phi = [self.phis[i] + dphi[i] for i in range(4)]
        V, dV, G, Ginv, Gam = self.fields(phi)
        e2w = mp.exp(-2 * w)
        acc = []
        for l in range(4):
            force = e2w * mp.fsum(Ginv[l][j] * dV[j] for j in range(4)) / (2 * self.Q2)
            geo = mp.fsum(Gam[l][j][k] * ps[j] * ps[k] for j in range(4) for k in range(4))
            acc.append(ps[l] - geo + force)
        wss = 1 + ws - e2w * V / self.Q2
        return list(ps) + acc + [ws, wss]

    def diagnostics(self, s, Y):
        """constraint residual, tidal b''/b (two ways), w_ss, |phi_s|^2"""
        dphi, ps, w, ws = Y[0:4], Y[4:8], Y[8], Y[9]
        phi = [self.phis[i] + dphi[i] for i in range(4)]
        V, dV, G, Ginv, Gam = self.fields(phi)
        e2w = mp.exp(-2 * w)
        ps2 = mp.fsum(G[i][j] * ps[i] * ps[j] for i in range(4) for j in range(4))
        C = (1 + ws) ** 2 + ps2 - e2w * V / self.Q2
        wss = 1 + ws - e2w * V / self.Q2
        pref = mp.exp(2 * s) / self.Q2
        tid_w = pref * (wss + ws + ws ** 2)      # b''/b from the w equation (no constraint used)
        tid_c = -pref * ps2                      # b''/b = -|d phi/dr|_G^2 (constraint form)
        return dict(C=C, ps2=ps2, wss=wss, tid_w=tid_w, tid_c=tid_c, V=V, phi=phi)

    def gproj(self, k, vec):
        Gs, v = self.Gs, self.v[k]
        return mp.fsum(Gs[i][j] * v[i] * vec[j] for i in range(4) for j in range(4))


def gbs_step(f, y, H, seq):
    """Gragg-Bulirsch-Stoer step of size H (modified midpoint + Aitken-Neville in h^2)."""
    f0 = f(y)
    T = []
    m = len(y)
    for j, nj in enumerate(seq):
        h = H / nj
        z0 = y
        z1 = [y[i] + h * f0[i] for i in range(m)]
        for _ in range(1, nj):
            fz = f(z1)
            z2 = [z0[i] + 2 * h * fz[i] for i in range(m)]
            z0, z1 = z1, z2
        fz = f(z1)
        row = [[(z0[i] + z1[i] + h * fz[i]) / 2 for i in range(m)]]
        for k in range(1, j + 1):
            ratio = (mp.mpf(seq[j]) / seq[j - k]) ** 2
            a, b = row[k - 1], T[j - 1][k - 1]
            row.append([a[i] + (a[i] - b[i]) / (ratio - 1) for i in range(m)])
        T.append(row)
    best, prev = T[-1][-1], T[-1][-2]
    err = max(abs(best[i] - prev[i]) / (abs(best[i]) + mp.mpf(10) ** (-mp.mp.dps + 5))
              for i in range(m))
    return best, err


def initial_data(M, s0, amps, B):
    """linearised stable-manifold data at s0:
       dphi = sum a_k v_k e^{-c_k s}, w = log(1+B e^{-s}) + sum a_k^2 c_k e^{-2c_k s}/(2(1-2c_k)),
       w_s from the constraint (exactly)."""
    dphi = [mp.mpf(0)] * 4
    ps = [mp.mpf(0)] * 4
    w = mp.log(1 + B * mp.exp(-s0))
    for k in range(4):
        e = amps[k] * mp.exp(-M.c[k] * s0)
        for i in range(4):
            dphi[i] += e * M.v[k][i]
            ps[i] += -M.c[k] * e * M.v[k][i]
        w += amps[k] ** 2 * M.c[k] * mp.exp(-2 * M.c[k] * s0) / (2 * (1 - 2 * M.c[k]))
    phi = [M.phis[i] + dphi[i] for i in range(4)]
    V, dV, G, Ginv, Gam = M.fields(phi)
    ps2 = mp.fsum(G[i][j] * ps[i] * ps[j] for i in range(4) for j in range(4))
    ws = -1 + mp.sqrt(mp.exp(-2 * w) * V / M.Q2 - ps2)
    return dphi + ps + [w, ws]


if __name__ == '__main__':
    import time
    M = Model(60)
    Y = initial_data(M, mp.mpf(50), [mp.mpf('0.03'), mp.mpf('-0.02'), mp.mpf('0.015'), mp.mpf('0.01')],
                     mp.mpf(1))
    t0 = time.time()
    for _ in range(20):
        M.rhs(Y)
    print("time per rhs eval: %.2f ms" % ((time.time() - t0) / 20 * 1e3))
    print("rhs at attractor (should be ~0):", [mp.nstr(x, 3) for x in M.rhs([mp.mpf(0)] * 10)])
