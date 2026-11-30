# chunk2c.py -- near-horizon exponent fits from a stored trajectory (verify2)
# usage: python -I chunk2c.py TAG [TAG2 for integrator comparison]
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from radial import Model, HERE

tag = sys.argv[1]
M = Model(60)
mp.mp.dps = 55
c1, c2 = M.c[0], M.c[1]
logf = open(os.path.join(HERE, f'fits_{tag}.log'), 'w')
TID_SLOPE = "slope log|b''/b|"
TID_LOC = "p_loc(b''/b)"


def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    logf.write(s + '\n')


def load(t):
    L = open(os.path.join(HERE, f'traj_{t}.jsonl')).read().splitlines()
    meta = json.loads(L[0])
    rows = []
    for l in L[1:]:
        r = json.loads(l)
        rows.append((mp.mpf(r[0]), [mp.mpf(x) for x in r[2:]]))
    return meta, rows


meta, rows = load(tag)
P(f"=== fits for run {tag}: {meta}")
# slowest scalar mode actually present (first nonzero amplitude); 'c1' below refers to it
ks = next(k for k in range(4) if mp.mpf(meta['amps'][k]) != 0)
c1 = M.c[ks]
c2 = M.c[ks + 1]
P(f"slowest excited scalar mode: k = {ks + 1}, c = {mp.nstr(c1, 15)}")
Gs = M.Gs


def gip(a, b):
    return mp.fsum(Gs[i][j] * a[i] * b[j] for i in range(4) for j in range(4))


data = []
for s, Y in rows:
    dphi, ps, w, ws = Y[0:4], Y[4:8], Y[8], Y[9]
    phi = [M.phis[i] + dphi[i] for i in range(4)]
    V, dV, G, Ginv, Gam = M.fields(phi)
    e2w = mp.exp(-2 * w)
    ps2 = mp.fsum(G[i][j] * ps[i] * ps[j] for i in range(4) for j in range(4))
    C = (1 + ws) ** 2 + ps2 - e2w * V / M.Q2
    wss = 1 + ws - e2w * V / M.Q2
    pref = mp.exp(2 * s) / M.Q2
    tid_w = pref * (wss + ws + ws ** 2)          # b''/b, from w equation only
    tid_c = -pref * ps2                          # b''/b = -|dphi/dr|^2 (constraint form)
    p_loc = -4 - e2w * mp.fsum(ps[i] * dV[i] for i in range(4)) / (M.Q2 * ps2)  # d log|b''/b| / d log r
    P1, P1s = gip(M.v[ks], dphi), gip(M.v[ks], ps)
    P2, P2s = gip(M.v[ks + 1], dphi), gip(M.v[ks + 1], ps)
    n2 = gip(dphi, dphi)
    data.append(dict(s=s, x=-s, P1=P1, cl1=-P1s / P1, P2=P2, cl2=-P2s / P2 if P2 != 0 else mp.nan,
                     nrm=mp.sqrt(n2), cln=-gip(dphi, ps) / n2, C=C, ps2=ps2, tid_w=tid_w,
                     tid_c=tid_c, p_loc=p_loc, w=w, ws=ws, V=V))

# ---------------------------------------------------------------- residual / consistency
maxC = max(abs(d['C']) for d in data)
maxCrel = max(abs(d['C']) / d['ps2'] for d in data if d['ps2'] > 0)
maxCrel2 = max(abs(d['C']) / (mp.exp(-2 * d['w']) * d['V'] / M.Q2) for d in data)
tdiff = max(abs(d['tid_w'] - d['tid_c']) / abs(d['tid_c']) for d in data)
P(f"constraint residual over the whole run: max|C| = {mp.nstr(maxC, 3)}; max|C|/|phi_s|^2_G = "
  f"{mp.nstr(maxCrel, 3)}; max|C|/(e^-2w V/Q^2) = {mp.nstr(maxCrel2, 3)}")
P(f"b''/b from w-equation vs -|dphi/dr|^2 (constraint form): max relative difference = {mp.nstr(tdiff, 3)}")
# regularity of the exterior
ymin = min(min(M.phis[2] + Y[2], M.phis[3] + Y[3]) for s, Y in rows)
wsmax = max(Y[9] for s, Y in rows)
send, Yend = rows[-1]
P(f"regularity: min(y1,y2) along the flow = {mp.nstr(ymin, 6)} (Kahler cone y>0); max w_s = {mp.nstr(wsmax, 4)} "
  f"(w_s<0  <=>  db/dr>0, area radius monotonic)")
P(f"outer end s = {mp.nstr(send, 5)} (r/Q = {mp.nstr(mp.exp(-send), 4)}): phi = "
  f"{[mp.nstr(M.phis[i] + Yend[i], 10) for i in range(4)]}, b/r = e^(w+s) = {mp.nstr(mp.exp(Yend[8] + send), 10)}, "
  f"|phi_s|_inf = {mp.nstr(max(abs(x) for x in Yend[4:8]), 3)}")


def window(lo, hi):
    return [d for d in data if lo - mp.mpf('1e-9') <= d['s'] <= hi + mp.mpf('1e-9')]


def linfit(xs, ys):
    n = len(xs)
    xb, yb = mp.fsum(xs) / n, mp.fsum(ys) / n
    sxx = mp.fsum((x - xb) ** 2 for x in xs)
    sxy = mp.fsum((x - xb) * (y - yb) for x, y in zip(xs, ys))
    b = sxy / sxx
    a = yb - b * xb
    res = [y - a - b * x for x, y in zip(xs, ys)]
    se = mp.sqrt(mp.fsum(r ** 2 for r in res) / (n - 2) / sxx)
    return b, se, max(abs(r) for r in res)


wins = [(40, 47), (35, 45), (30, 40), (25, 35), (20, 30), (15, 25), (10, 20), (5, 15)]
s0 = mp.mpf(meta['s0'])
P("")
P("log-log fits, x = log(r/Q) = -s  (least squares over the window; 'se' = formal standard error):")
P(f"{'window s':>10} | {'slope log|P1| (slow-mode proj.)':>34} | {'slope log|dphi|_G*':>24} | "
  f"{TID_SLOPE:>24} | {'2*slope_P1 - 2':>14}")
for lo, hi in wins:
    if hi > s0:
        continue
    W = window(lo, hi)
    xs = [d['x'] for d in W]
    b1, se1, _ = linfit(xs, [mp.log(abs(d['P1'])) for d in W])
    bn, sen, _ = linfit(xs, [mp.log(d['nrm']) for d in W])
    bt, set_, _ = linfit(xs, [mp.log(abs(d['tid_w'])) for d in W])
    P(f"  [{lo:>2},{hi:>2}]  | {mp.nstr(b1, 13):>17} +- {mp.nstr(se1, 2):<8} | {mp.nstr(bn, 11):>14} +- "
      f"{mp.nstr(sen, 2):<7} | {mp.nstr(bt, 11):>14} +- {mp.nstr(set_, 2):<7} | {mp.nstr(2 * b1 - 2, 11)}")
P(f"  eigenvalue prediction: c1 = {mp.nstr(c1, 13)},   2c1 - 2 = {mp.nstr(2 * c1 - 2, 13)};   "
  f"(next mode: c = {mp.nstr(c2, 10)}, 2c - 2 = {mp.nstr(2 * c2 - 2, 10)})")

P("")
P("local exponents (exact log-derivatives from the state):")
P(f"{'s':>6} {'r/Q':>10} | {'c_loc(P1)':>18} {'-c1':>9} | {'c_loc(|dphi|)':>16} {'-c1':>9} | "
  f"{TID_LOC:>18} {'-(2c1-2)':>9} | {'C/|phi_s|^2':>10}")
for d in data:
    if (d['s'] % 5 == 0) and d['s'] <= s0 - 1:
        P(f"{mp.nstr(d['s'], 4):>6} {mp.nstr(mp.exp(-d['s']), 3):>10} | {mp.nstr(d['cl1'], 14):>18} "
          f"{mp.nstr(d['cl1'] - c1, 2):>9} | {mp.nstr(d['cln'], 12):>16} {mp.nstr(d['cln'] - c1, 2):>9} | "
          f"{mp.nstr(d['p_loc'], 14):>18} {mp.nstr(d['p_loc'] - (2 * c1 - 2), 2):>9} | "
          f"{mp.nstr(d['C'] / d['ps2'], 2):>10}")

# finite-difference check of the tidal exponent from the sampled b''/b (w-equation form)
P("")
P("tidal exponent by 4th-order finite differences of log|b''/b| on the s-grid (no use of phi eqn):")
for k in range(2, len(data) - 2):
    d = data[k]
    if (d['s'] % 5 == 0) and d['s'] <= s0 - 1:
        f = [mp.log(abs(data[k + j]['tid_w'])) for j in (-2, -1, 1, 2)]
        h = data[k + 1]['x'] - data[k]['x']
        der = (f[0] - 8 * f[1] + 8 * f[2] - f[3]) / (12 * h)
        P(f"   s = {mp.nstr(d['s'], 4):>5}: d log|b''/b| / d log r = {mp.nstr(der, 12)}  (2c1-2 = "
          f"{mp.nstr(2 * c1 - 2, 12)}, diff {mp.nstr(der - (2 * c1 - 2), 2)})")

# extrapolated slow exponent: fit c_loc(s) = c + A xi + B xi^2 with xi = e^{-c1 s} over s in [20,45]
P("")
for lo, hi in ((20, 45), (25, 45), (15, 40)):
    W = window(lo, min(hi, s0 - 3))
    A = mp.matrix([[1, mp.exp(-c1 * d['s']), mp.exp(-2 * c1 * d['s'])] for d in W])
    bvec = mp.matrix([d['cl1'] for d in W])
    sol = mp.lu_solve(A.T * A, A.T * bvec)
    P(f"extrapolated slow exponent (fit c_loc = c + A e^(-c1 s) + B e^(-2c1 s), s in [{lo},{min(hi, s0 - 3)}]): "
      f"c = {mp.nstr(sol[0], 15)}  (c1 - c = {mp.nstr(c1 - sol[0], 2)})")
    At = mp.matrix([[1, mp.exp(-c1 * d['s']), mp.exp(-2 * c1 * d['s'])] for d in W])
    bt = mp.matrix([d['p_loc'] for d in W])
    st = mp.lu_solve(At.T * At, At.T * bt)
    P(f"   same model for tidal exponent: p = {mp.nstr(st[0], 15)}  ((2c1-2) - p = {mp.nstr(2 * c1 - 2 - st[0], 2)})")

if len(sys.argv) > 2:
    tag2 = sys.argv[2]
    meta2, rows2 = load(tag2)
    m2 = {mp.nstr(s, 8): Y for s, Y in rows2}
    P("")
    P(f"integrator comparison {tag} vs {tag2} at common s:")
    for s, Y in rows:
        key = mp.nstr(s, 8)
        if key in m2 and s % 5 == 0:
            Y2 = m2[key]
            r = max(abs(Y[i] - Y2[i]) for i in range(4)) / max(abs(Y[i]) for i in range(4))
            rw = abs(Y[8] - Y2[8]) / abs(Y[8])
            P(f"   s = {mp.nstr(s, 4):>5}: rel. diff dphi {mp.nstr(r, 3)}, w {mp.nstr(rw, 3)}")
logf.close()
