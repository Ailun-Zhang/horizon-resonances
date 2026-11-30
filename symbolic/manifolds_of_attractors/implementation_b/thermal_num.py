"""Thermal hierarchy, numerically, at fixed k (paper App. A coordinates, Q = 1).
Chebyshev collocation in t = log(u+k) (the profiles are entire in t), mpmath precision.
For each k returns phi'_n(1) (all fields, n = 1..nmax), g'_n(1), g_n(horizon), constraint residuals.
Usage: python thermal_num.py <config-name>
"""
import sys, json, os, time
import mpmath as mp
import sympy as sp
import numpy as np
import symgen

HERE = os.path.dirname(os.path.abspath(__file__))

CONFIGS = {
    # name: (model builder, kwargs, direction xi-hat, nmax)
    'flatA': ('flat', dict(gamma0=2, g1=3, mu=1), ('7/10', '1', '3/5'), 5),
    'flatB': ('flat', dict(gamma0=2, g1=3, mu=1, lam3='1/2'), ('-2/5', '1', '1'), 5),
    'flat0': ('flat', dict(gamma0=2, g1=0, mu=0), ('7/10', '1', '3/5'), 5),
    'ctrlK': ('flat', dict(gamma0=2, g1=3, mu=1, K='3/2'), ('0', '1', '3/5'), 3),
    'ctrlKs': ('flat', dict(gamma0=2, g1=3, mu=1, K='3/2'), ('7/10', '1', '3/5'), 3),
    'circ': ('circ', dict(R0='3/2', gamma0=2, g1=3, mu=1), ('7/10', '1', '3/5'), 5),
    'delayed': ('delayed', dict(gam='1/2', lam='1/3'), ('1', '1', '0'), 5),
}


def get_model(name):
    kind, kw, xi, nmax = CONFIGS[name]
    kw = {a: sp.Rational(b) for a, b in kw.items()}
    v, fields = dict(flat=symgen.model_flat, delayed=symgen.model_delayed, circ=symgen.model_circ)[kind](**kw)
    xi = [sp.Rational(q) for q in xi]
    return v, fields, xi, nmax


_state = {}


def init_worker(name, dps):
    mp.mp.dps = dps
    v, fields, xi, nmax = get_model(name)
    B = symgen.build(v, fields, nmax)
    nf = len(fields)
    funcs = {}
    for n in range(2, nmax + 1):
        args = [B['fs'][i][m] for i in range(nf) for m in range(1, n)] + [B['gs'][m] for m in range(2, n)]
        exprs = [B['J'][i][n] for i in range(nf)] + [B['vser'][n]]
        funcs[n] = sp.lambdify(args, exprs, modules='mpmath', cse=True)
    vx = [None] + [symgen.vhom(B['vT'], fields, xi, n) for n in range(1, nmax + 1)]
    _state.update(B=B, nf=nf, funcs=funcs, xi=xi, nmax=nmax, vx=vx, name=name)


def cheb(N):
    tau = [mp.cos(mp.pi * j / N) for j in range(N + 1)]
    c = [2 if j in (0, N) else 1 for j in range(N + 1)]
    D = mp.zeros(N + 1, N + 1)
    for i in range(N + 1):
        for j in range(N + 1):
            if i != j:
                D[i, j] = mp.mpf(c[i]) / c[j] * (-1) ** (i + j) / (tau[i] - tau[j])
    for i in range(N + 1):
        D[i, i] = -sum(D[i, j] for j in range(N + 1) if j != i)
    return tau, D


def solve_k(arg):
    kstr, N = arg
    st = _state
    nf, nmax, B = st['nf'], st['nmax'], st['B']
    k = mp.mpf(kstr)
    th, t1 = mp.log(2 * k), mp.log(1 + k)
    tau, Dtau = cheb(N)
    Dt = Dtau * (2 / (t1 - th))
    t = [th + (x + 1) / 2 * (t1 - th) for x in tau]
    et = [mp.exp(x) for x in t]
    u = [e - k for e in et]
    w = [e - 2 * k for e in et]
    w[N] = mp.mpf(0)
    Du = mp.zeros(N + 1, N + 1)
    for i in range(N + 1):
        for j in range(N + 1):
            Du[i, j] = Dt[i, j] / et[i]
    # operators  L = d_u (D d_u) - m2 ,  D d_u = w d_t
    WD = mp.zeros(N + 1, N + 1)
    for i in range(N + 1):
        for j in range(N + 1):
            WD[i, j] = w[i] * Dt[i, j]
    L0 = Du * WD
    m2s = sorted(set(B['m2']))
    LU = {}
    for m2 in m2s:
        A = L0.copy()
        for i in range(N + 1):
            A[i, i] -= mp.mpf(m2.p) / m2.q
        for j in range(N + 1):
            A[0, j] = 0
        A[0, 0] = 1
        LU[m2] = mp.mp.LU_decomp(A)
    Ag = Du * Du
    for j in range(N + 1):
        Ag[0, j] = 0
        Ag[N, j] = Du[0, j]
    Ag[0, 0] = 1
    LUg = mp.mp.LU_decomp(Ag)

    def lusolve(lu, rhs):
        A, p = lu
        b = mp.matrix(rhs)
        b = mp.mp.L_solve(A, b, p)
        return mp.mp.U_solve(A, b)

    def tovec(M):
        return np.array([M[i] for i in range(N + 1)], dtype=object)

    def dmul(vec):
        return tovec(Du * mp.matrix(list(vec)))

    xi = [mp.mpf(q.p) / q.q for q in st['xi']]
    f = [[None] * (nmax + 1) for _ in range(nf)]
    df = [[None] * (nmax + 1) for _ in range(nf)]
    g = [None] * (nmax + 1)
    dg = [None] * (nmax + 1)
    zero = np.array([mp.mpf(0)] * (N + 1), dtype=object)
    g[0] = zero + 1
    g[1] = zero.copy()
    dg[0] = zero.copy()
    dg[1] = zero.copy()
    uu = np.array(u, dtype=object)
    DD = uu * uu - k * k
    cres = [None] * (nmax + 1)
    for n in range(1, nmax + 1):
        if n == 1:
            Js = [zero.copy() for _ in range(nf)]
            vn = None
        else:
            args = [f[i][m] for i in range(nf) for m in range(1, n)] + [g[m] for m in range(2, n)]
            out = st['funcs'][n](*args)
            Js = [o + zero for o in out[:nf]]
            vn = out[nf] + zero
        for i in range(nf):
            rhs = list(Js[i])
            rhs[0] = xi[i] if n == 1 else mp.mpf(0)
            f[i][n] = tovec(lusolve(LU[B['m2'][i]], rhs))
            df[i][n] = dmul(f[i][n])
        if n >= 2:
            # |phi'|^2 series up to order n (needs orders < n only)
            def p2(q):
                tot = zero.copy()
                for i in range(nf):
                    for a in range(1, q):
                        tot = tot + df[i][a] * df[i][q - a]
                return tot
            rhs = zero.copy()
            for m in range(0, n - 1):
                rhs = rhs - g[m] * p2(n - m)
            # g'_n(1) from the constraint at u = 1
            vxn = st['vx'][n]
            vxn = mp.mpf(sp.Rational(vxn).p) / sp.Rational(vxn).q
            quad = sum(dg[a][0] * dg[n - a][0] for a in range(2, n - 1)) + p2(n)[0]
            dgn1 = (-vxn + (1 - k * k) * quad) / 2
            rhs = list(rhs)
            rhs[0] = mp.mpf(0)
            rhs[N] = dgn1
            g[n] = tovec(lusolve(LUg, rhs))
            dg[n] = dmul(g[n])
            # constraint residual on the whole grid at order n:
            # [g^2 - 2 u g g' + D (g'^2 + g^2 phi'^2) - v]_n
            def ser(a_, b_, q):
                return sum((a_[i] * b_[q - i] for i in range(q + 1)), zero.copy())
            gg = [ser(g, g, q) for q in range(n + 1)]
            ggp = ser(g, dg, n)
            gpgp = ser(dg, dg, n)
            pp = [zero.copy(), zero.copy()] + [p2(q) for q in range(2, n + 1)]
            ggpp = ser(gg, pp, n)
            res = gg[n] - 2 * uu * ggp + DD * (gpgp + ggpp) - vn
            cres[n] = max(abs(r) for r in res)
    out = dict(k=kstr, N=N,
               dphi1=[[mp.nstr(df[i][n][0], 58) for n in range(1, nmax + 1)] for i in range(nf)],
               dg1=[mp.nstr(dg[n][0], 58) for n in range(2, nmax + 1)],
               gh=[mp.nstr(g[n][N], 58) for n in range(2, nmax + 1)],
               phih=[[mp.nstr(f[i][n][N], 58) for n in range(1, nmax + 1)] for i in range(nf)],
               cres=[mp.nstr(c, 5) for c in cres[2:]])
    return out


def kgrid(kmin, kmax, nk):
    mp.mp.dps = 30
    r = (mp.mpf(kmax) / mp.mpf(kmin)) ** (mp.mpf(1) / (nk - 1))
    return [mp.nstr(mp.mpf(kmin) * r ** j, 25) for j in range(nk)]


if __name__ == '__main__':
    from multiprocessing import Pool
    name = sys.argv[1]
    N = int(sys.argv[2]) if len(sys.argv) > 2 else 90
    nk = int(sys.argv[3]) if len(sys.argv) > 3 else 64
    kmin = sys.argv[4] if len(sys.argv) > 4 else '5e-4'
    kmax = sys.argv[5] if len(sys.argv) > 5 else '2e-2'
    dps = 75
    ks = kgrid(kmin, kmax, nk)
    t0 = time.time()
    with Pool(14, initializer=init_worker, initargs=(name, dps)) as pool:
        res = pool.map(solve_k, [(q, N) for q in ks], chunksize=1)
    tag = f'{name}_N{N}_nk{nk}_{kmin}_{kmax}'
    with open(os.path.join(HERE, f'data_{tag}.json'), 'w') as fh:
        json.dump(dict(config=name, N=N, res=res), fh, indent=0)
    print(tag, 'done in', round(time.time() - t0), 's; max constraint residuals per order:',
          [max(float(r['cres'][j]) for r in res) for j in range(len(res[0]['cres']))])
