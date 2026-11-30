"""Horizon value of the flat coordinate, s_h(k) = sum_n eps^n s_{h,n}(k): fit in k and compare the
k -> 0 limit with the extremal endpoint p(xi) of extremal_sym.py."""
import sys, json
import mpmath as mp
import fit_log as F
fn = sys.argv[1]
ks, W, d = F.load(fn)
for n in (2, 3, 4):
    vals = [mp.mpf(r['phih'][0][n - 1]) for r in d['res']]
    co, res = F.fit(ks, vals, 16)
    print(f'order eps^{n}: s_h = ', ' + '.join(f'({mp.nstr(co[("p", j)], 14)}) k^{j}' for j in range(4)), '+ ...')
    print('     logs: l_1..l_5 =', [mp.nstr(co[('l', j)], 8) for j in range(1, 6)], ' resid', mp.nstr(res, 3))
