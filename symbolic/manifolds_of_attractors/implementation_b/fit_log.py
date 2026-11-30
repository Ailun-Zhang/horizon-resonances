"""Fit W_n(k) = [eps^n] of the fixed-charge scalar work  F - F_RN = -int Sigma.dxi
   (W_n = (B0/n) xi-hat . phi'_{n-1}(1), Q = 1; its k^5 log k coefficient is the
   theta^5 log theta coefficient of F at fixed physical temperature, see NOTES.md) to
     sum_{j<=J} p_j k^j + sum_j l_j k^j log k + sum_j q_j k^j log^2 k + sum_{j>=6} c_j k^j log^3 k.
   'full' basis: logs and log^2 allowed from k^1 (tests for absence of earlier non-analytic terms);
   'restricted': log from k^5, log^2 from k^6, log^3 from k^7.
Usage: python fit_log.py data_file.json [J ...]"""
import sys, json
import mpmath as mp
import thermal_num as T
mp.mp.dps = 110

def load(fn):
    d = json.load(open(fn))
    v, fields, xi, nmax = T.get_model(d['config'])
    xi = [mp.mpf(q.p) / q.q for q in xi]
    ks = [mp.mpf(r['k']) for r in d['res']]
    W = {}
    for n in range(2, nmax + 2):
        W[n] = [mp.sqrt(1 - k * k) / n * sum(xi[i] * mp.mpf(r['dphi1'][i][n - 2]) for i in range(len(xi)))
                for k, r in zip(ks, d['res'])]
    return ks, W, d

def fit(ks, vals, J, jmin=(1, 1, 6)):
    pts = list(zip(ks, vals))
    sc = max(ks)
    labels = [('p', j) for j in range(J + 1)] + [('l', j) for j in range(jmin[0], J + 1)] \
        + [('q', j) for j in range(jmin[1], J + 1)] + [('c', j) for j in range(jmin[2], J + 1)]
    pw = dict(p=0, l=1, q=2, c=3)
    A = mp.matrix(len(pts), len(labels))
    b = mp.matrix(len(pts), 1)
    for r, (k, y) in enumerate(pts):
        L = mp.log(k)
        for c, (ty, j) in enumerate(labels):
            A[r, c] = (k / sc) ** j * L ** pw[ty]
        b[r] = y
    x, res = mp.qr_solve(A, b)
    return {lab: x[c] / sc ** lab[1] for c, lab in enumerate(labels)}, res

if __name__ == '__main__':
    fn = sys.argv[1]
    Js = [int(a) for a in sys.argv[2:]] or [14, 16]
    ks, W, d = load(fn)
    print('file', fn, ' config', d['config'], T.CONFIGS[d['config']])
    for n in sorted(W):
        print(f'--- order eps^{n}')
        for J in Js:
            co, res = fit(ks, W[n], J)
            print(f'  full J={J}: l_1..l_5 (k^j log k) =', [mp.nstr(co[("l", j)], 12) for j in range(1, 6)])
            print(f'            q_1..q_5 (k^j log^2 k) =', [mp.nstr(co[("q", j)], 3) for j in range(1, 6)], ' resid', mp.nstr(res, 3))
            co, res = fit(ks, W[n], J, jmin=(5, 6, 7))
            print(f'  restricted J={J}: k^5 log k =', mp.nstr(co[('l', 5)], 16), ' resid', mp.nstr(res, 3))
