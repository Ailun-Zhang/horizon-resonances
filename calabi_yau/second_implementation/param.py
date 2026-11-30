# param.py -- high-order parameterisation of the extremal stable manifold (verify2)
#
# On the stable manifold of the near-horizon fixed point the solution is a convergent
# multivariate power series in   xi_k = a_k e^{-c_k s}  (k=1..4, scalar modes)  and
# eta = B e^{-s}  (metric mode  b = Q + B r):
#     dphi(s) = sum_m Phi_m xi^m ,   w(s) = sum_m W_m xi^m ,   d/ds xi^m = -lambda_m xi^m,
#     lambda_m = sum_k m_k c_k + m_eta.
# Inserting into  phi_ss - phi_s + Gamma(phi_s,phi_s) = e^{-2w} G^{-1}dV/(2Q^2)  and
# w_ss - w_s = 1 - e^{-2w} V/Q^2  gives, monomial by monomial,
#     (lambda^2 + lambda - M) Phi_m = R_m ,   (lambda^2 + lambda - 2) W_m = R^w_m
# with R, R^w the nonlinear remainders (they only involve lower-order coefficients).
# Solved by Picard iteration on a weighted-degree truncated series (weight <= Lam).
# The constraint is not imposed: for a decaying series it is implied (C ~ e^{2s} otherwise).
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from jets import Jet, JetSpace, jet_matinv, bh_from_coords


class WJetSpace:
    """monomials in nvar variables with weighted degree sum m_k w_k <= Lam"""
    level = 1

    def __init__(self, weights, Lam, tol=1e-9):
        self.nvar = len(weights)
        wf = [float(w) for w in weights]
        monos = []

        def rec(k, cur, ws):
            if k == self.nvar:
                monos.append(tuple(cur))
                return
            m = 0
            while ws + m * wf[k] <= Lam + tol:
                rec(k + 1, cur + [m], ws + m * wf[k])
                m += 1
        rec(0, [], 0.0)
        monos.sort(key=lambda m: (sum(a * w for a, w in zip(m, wf)), m))
        assert monos[0] == (0,) * self.nvar
        self.monos = monos
        self.n = len(monos)
        self.index = {m: i for i, m in enumerate(monos)}
        self.degs = [sum(m) for m in monos]
        self.deg = max(self.degs)
        self.table = []
        for i, mi in enumerate(monos):
            row = []
            for j, mj in enumerate(monos):
                k = self.index.get(tuple(a + b for a, b in zip(mi, mj)))
                if k is not None:
                    row.append((j, k))
            self.table.append(row)

    def const(self, c):
        cs = [0] * self.n
        cs[0] = c
        return Jet(self, cs)


def sexp(u):
    """exp of an outer series with zero constant term"""
    sp = u.sp
    res = sp.const(mp.mpf(1))
    term = sp.const(mp.mpf(1))
    for k in range(1, sp.deg + 1):
        term = term * u * (mp.mpf(1) / k)
        res = res + term
    return res


class StableManifold:
    def __init__(self, Mo, Lam):
        self.Mo = Mo
        self.wts = [Mo.c[0], Mo.c[1], Mo.c[2], Mo.c[3], mp.mpf(1)]
        self.S = S = WJetSpace(self.wts, Lam)
        self.lam = [mp.fsum(m[k] * self.wts[k] for k in range(5)) for m in S.monos]
        self.inner = JetSpace(4, 1)
        n = S.n
        self.Phi = [[mp.mpf(0)] * 4 for _ in range(n)]
        self.Wc = [mp.mpf(0)] * n
        self.lin = set()
        for k in range(5):
            idx = S.index[tuple(1 if j == k else 0 for j in range(5))]
            self.lin.add(idx)
            if k < 4:
                self.Phi[idx] = list(Mo.v[k])
            else:
                self.Wc[idx] = mp.mpf(1)
        # M = sum_k mu_k v_k (G* v_k)^T
        Gs = Mo.Gs
        Gv = [[mp.fsum(Gs[i][j] * Mo.v[k][j] for j in range(4)) for i in range(4)] for k in range(4)]
        self.M = mp.matrix(4, 4)
        for i in range(4):
            for j in range(4):
                self.M[i, j] = mp.fsum(Mo.mu[k] * Mo.v[k][i] * Gv[k][j] for k in range(4))

    # -- helpers on outer series
    def _scal(self, coeffs):
        return Jet(self.S, coeffs)

    def remainders(self):
        S, inner, Mo = self.S, self.inner, self.Mo
        n = S.n
        X = []
        for i in range(4):
            cs = [inner.var(i, Mo.phis[i])] + [inner.const(self.Phi[idx][i]) for idx in range(1, n)]
            X.append(Jet(S, cs))
        out = bh_from_coords(X[0:2], X[2:4], 2, Mo.d, Mo.ch, Mo.I, Mo.half)
        vi = inner.var_index

        def part(jet, which):
            res = []
            for a in jet.c:
                if isinstance(a, Jet):
                    x = a.c[0] if which is None else a.c[vi[which]]
                    res.append(mp.re(x) if isinstance(x, mp.mpc) else mp.mpf(x))
                else:
                    res.append(mp.mpf(0) if which is not None else mp.re(mp.mpc(a)))
            return self._scal(res)
        Vval = part(out['V'], None)
        dV = [part(out['V'], j) for j in range(4)]
        gval = [[part(out['g'][a][b], None) for b in range(2)] for a in range(2)]
        dg = [[[part(out['g'][a][b], 2 + c) for c in range(2)] for b in range(2)] for a in range(2)]
        ginv = jet_matinv(gval)
        Q2 = Mo.Q2
        # dphi series, phi_s series, w series
        dphi = [self._scal([self.Phi[idx][i] for idx in range(n)]) for i in range(4)]
        p = [self._scal([-self.lam[idx] * self.Phi[idx][i] for idx in range(n)]) for i in range(4)]
        w = self._scal(list(self.Wc))
        e2w = sexp(w * (-2))
        # force F = G^{-1} dV/(2Q^2)
        F = []
        for l in range(4):
            blk = 0 if l < 2 else 2
            F.append((ginv[l % 2][0] * dV[blk] + ginv[l % 2][1] * dV[blk + 1]) * (1 / (2 * Q2)))
        # Gamma(p,p)^l = G^{lm}(A_m - B_m/2), A_m = d_j G_mk p^j p^k, B_m = d_m G_jk p^j p^k
        pp = {}
        for j in range(4):
            for k in range(j, 4):
                pp[(j, k)] = pp[(k, j)] = p[j] * p[k]

        def dG(i, j, k):            # d_k G_ij  (series or None)
            if (i < 2) != (j < 2) or k < 2:
                return None
            return dg[i % 2][j % 2][k - 2]
        A, Bm = [], []
        for m in range(4):
            acc = S.const(mp.mpf(0))
            for j in range(4):
                for k in range(4):
                    t = dG(m, k, j)
                    if t is not None:
                        acc = acc + t * pp[(j, k)]
            A.append(acc)
            acc = S.const(mp.mpf(0))
            for j in range(4):
                for k in range(4):
                    t = dG(j, k, m)
                    if t is not None:
                        acc = acc + t * pp[(j, k)]
            Bm.append(acc)
        Gam = []
        for l in range(4):
            blk = 0 if l < 2 else 2
            Gam.append(ginv[l % 2][0] * (A[blk] - Bm[blk] * mp.mpf(0.5))
                       + ginv[l % 2][1] * (A[blk + 1] - Bm[blk + 1] * mp.mpf(0.5)))
        R = []
        for l in range(4):
            lin = S.const(mp.mpf(0))
            for j in range(4):
                lin = lin + dphi[j] * self.M[l, j]
            R.append(e2w * F[l] - Gam[l] - lin)
        Rw = (e2w * Vval) * (-1 / Q2) + 1 - w * 2
        return R, Rw

    def iterate(self, maxit=40, tol=None, verbose=True):
        tol = tol or mp.mpf(10) ** (-mp.mp.dps + 8)
        n = self.S.n
        I4 = mp.eye(4)
        for it in range(maxit):
            R, Rw = self.remainders()
            lin_res = max(max(abs(R[l].c[idx]) for l in range(4)) for idx in self.lin)
            lin_res = max(lin_res, max(abs(R[l].c[0]) for l in range(4)), abs(Rw.c[0]),
                          max(abs(Rw.c[idx]) for idx in self.lin))
            change = mp.mpf(0)
            for idx in range(1, n):
                if idx in self.lin:
                    continue
                lam = self.lam[idx]
                A = (lam ** 2 + lam) * I4 - self.M
                rhs = mp.matrix([R[l].c[idx] for l in range(4)])
                sol = mp.lu_solve(A, rhs)
                new = [sol[i] for i in range(4)]
                neww = Rw.c[idx] / (lam ** 2 + lam - 2)
                scale = 1 + max(abs(x) for x in new) + abs(neww)
                change = max(change, max(abs(new[i] - self.Phi[idx][i]) for i in range(4)) / scale,
                             abs(neww - self.Wc[idx]) / scale)
                self.Phi[idx] = new
                self.Wc[idx] = neww
            if verbose:
                print(f"  Picard it {it}: max coefficient change {mp.nstr(change, 3)}; "
                      f"residual at orders 0,1: {mp.nstr(lin_res, 3)}", flush=True)
            if change < tol:
                break
        return change

    def monomial_values(self, s, amps, B):
        xi = [amps[k] * mp.exp(-self.Mo.c[k] * s) for k in range(4)] + [B * mp.exp(-s)]
        vals = []
        for m in self.S.monos:
            v = mp.mpf(1)
            for k in range(5):
                if m[k]:
                    v *= xi[k] ** m[k]
            vals.append(v)
        return vals

    def evaluate(self, s, amps, B):
        vals = self.monomial_values(s, amps, B)
        n = self.S.n
        dphi = [mp.fsum(self.Phi[i][c] * vals[i] for i in range(n)) for c in range(4)]
        ps = [mp.fsum(-self.lam[i] * self.Phi[i][c] * vals[i] for i in range(n)) for c in range(4)]
        w = mp.fsum(self.Wc[i] * vals[i] for i in range(n))
        ws = mp.fsum(-self.lam[i] * self.Wc[i] * vals[i] for i in range(n))
        return dphi + ps + [w, ws]

    def tail_size(self, s, amps, B, band=0.25):
        """size of the highest-weight band of terms (truncation-error proxy)"""
        vals = self.monomial_values(s, amps, B)
        lmax = max(self.lam)
        t = mp.mpf(0)
        for i in range(self.S.n):
            if self.lam[i] > lmax - band:
                t = max(t, max(abs(self.Phi[i][c] * vals[i]) for c in range(4)), abs(self.Wc[i] * vals[i]))
        return t

    def save(self, path):
        import json
        data = dict(monos=self.S.monos, lam=[mp.nstr(x, 60) for x in self.lam],
                    Phi=[[mp.nstr(x, 60) for x in row] for row in self.Phi],
                    W=[mp.nstr(x, 60) for x in self.Wc])
        with open(path, 'w') as f:
            json.dump(data, f)


if __name__ == '__main__':
    import time
    from radial import Model, HERE
    Lam = float(sys.argv[1]) if len(sys.argv) > 1 else 2.5
    Mo = Model(60)
    t0 = time.time()
    SM = StableManifold(Mo, Lam)
    print(f"Lam = {Lam}: {SM.S.n} monomials, max total degree {SM.S.deg}, "
          f"table size {sum(len(r) for r in SM.S.table)}")
    SM.iterate()
    print(f"time {time.time() - t0:.0f}s")
    # near-resonance report: smallest |lambda_m - c_j| over nonlinear monomials, and coefficient sizes
    small = []
    for idx in range(1, SM.S.n):
        if idx in SM.lin:
            continue
        for j in range(4):
            small.append((abs(SM.lam[idx] - Mo.c[j]), SM.S.monos[idx], f"c{j + 1}"))
        small.append((abs(SM.lam[idx] - 1), SM.S.monos[idx], "w-sector(1)"))
    small.sort(key=lambda t: t[0])
    print("closest near-resonances |lambda_m - c_j| (monomial exponents in xi1..xi4,eta):")
    for t in small[:6]:
        print("   ", mp.nstr(t[0], 6), t[1], t[2])
    big = max(max(abs(x) for x in SM.Phi[i]) for i in range(SM.S.n))
    print("largest |Phi_m| =", mp.nstr(big, 5), "  largest |W_m| =", mp.nstr(max(abs(x) for x in SM.Wc), 5))
    SM.save(os.path.join(HERE, f'manifold_L{Lam}.json'))
