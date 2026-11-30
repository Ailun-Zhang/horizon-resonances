"""Consistency of the scalar-work potential with M and S (Q = 1):
   Psi = M - (b/2) log(S/S0),  M = M0 - B0 g'(1),  S/S0 = M0^2 (1+k)^2 g_h^2,  b = k M0,
   and [eps^n] Psi must equal W_n = (B0/n) xi-hat . phi'_{n-1}(1)  (first law at fixed k).
   Also fits the logs of g_h^2 (entropy) order by order."""
import sys, json
import mpmath as mp
import fit_log as F
fn = sys.argv[1]
ks, W, d = F.load(fn)
nmax = len(d['res'][0]['gh']) + 1
worst = {n: mp.mpf(0) for n in range(2, nmax + 1)}
lg = {n: [] for n in range(2, nmax + 1)}
for idx, (k, r) in enumerate(zip(ks, d['res'])):
    M0 = 1 / mp.sqrt(1 - k * k); B0 = mp.sqrt(1 - k * k); b = k * M0
    gh = [mp.mpf(1), mp.mpf(0)] + [mp.mpf(x) for x in r['gh']]
    dg1 = [mp.mpf(0), mp.mpf(0)] + [mp.mpf(x) for x in r['dg1']]
    # series of log(g_h^2) = 2 log(1 + G),  G = sum_{n>=2} gh_n eps^n
    G = [mp.mpf(0)] * 2 + gh[2:]
    logg = [mp.mpf(0)] * (nmax + 1)
    Gp = [mp.mpf(1)] + [mp.mpf(0)] * nmax
    for m in range(1, nmax // 2 + 1):
        Gp = [sum(Gp[i] * G[n - i] for i in range(n + 1)) for n in range(nmax + 1)]
        for n in range(nmax + 1):
            logg[n] += 2 * (-1) ** (m + 1) * Gp[n] / m
    for n in range(2, nmax + 1):
        psi = -B0 * dg1[n] - b / 2 * logg[n]
        worst[n] = max(worst[n], abs(psi - W[n][idx]))
        lg[n].append(logg[n])
print('max |[eps^n]Psi(M,S) - W_n(scalar work)| over all k:', {n: mp.nstr(v, 3) for n, v in worst.items()})
for n in range(2, nmax + 1):
    co, res = F.fit(ks, lg[n], 16)
    print(f'log(S/S0) at eps^{n}: l_1..l_5 =', [mp.nstr(co[("l", j)], 10) for j in range(1, 6)])
