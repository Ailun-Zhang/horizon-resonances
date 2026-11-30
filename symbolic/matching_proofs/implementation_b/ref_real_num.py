# Independent recomputation of the Appendix G.4 numerics (mpmath). Symbolic part: ref_real.py.
import mpmath as mp
ok = []


def chk(name, cond, info=''):
    ok.append(bool(cond))
    print(('PASS ' if cond else 'FAIL ') + name + (('   ' + str(info)) if info != '' else ''), flush=True)


mp.mp.dps = 25
P = lambda dv, tv: mp.legenp(dv, 0, tv, type=3)
Qs = lambda dv, tv: mp.legenq(dv, 0, tv, type=3)
Nd = lambda dv: mp.sqrt(mp.pi) * mp.gamma(dv + 1) / (2**dv * mp.gamma(dv + mp.mpf(1) / 2))
degs = [mp.mpf(1) / 3, mp.mpf(1) / 2, mp.mpf(3) / 4, mp.mpf(2), mp.mpf(5) / 2, mp.sqrt(2), mp.mpf('0.1')]
worst = 0
for dv in degs:
    for tv in (mp.mpf('1.3'), mp.mpf(4), mp.mpf(40)):
        xv = mp.acosh(tv)
        lap = mp.quad(lambda th_: (mp.cosh(xv) + mp.sinh(xv) * mp.cos(th_))**dv, [0, mp.pi]) / mp.pi
        worst = max(worst, abs(lap / P(dv, tv) - 1))
chk('Laplace integral = P_d(t) (type-3 Legendre), 7 degrees x 3 points', worst < mp.mpf(10)**-18, mp.nstr(worst, 3))
worst = 0
for dv in degs:
    tv = mp.mpf(10)**8
    # the relative deviation is O(t^-2) or O(t^(-2d-1)) (decaying branch), with a logarithm at half-integer d
    worst = max(worst, abs(P(dv, tv) * Nd(dv) / tv**dv - 1) / (tv**(-min(2, 2 * dv + 1)) * (1 + mp.log(tv))))
chk('t^-d P_d -> 1/N_d: |N_d P_d t^-d - 1| / (t^-min(2,2d+1) (1+log t)) = O(1) at t=1e8', worst < 5, mp.nstr(worst, 3))
worst = wl = wh = 0
for dv in degs:
    for tv in (mp.mpf('1.5'), mp.mpf(6)):
        W = (tv**2 - 1) * (P(dv, tv) * mp.diff(lambda z_: Qs(dv, z_), tv) - mp.diff(lambda z_: P(dv, z_), tv) * Qs(dv, tv))
        worst = max(worst, abs(W + 1))
    tv = mp.mpf(3)
    qint = P(dv, tv) * mp.quad(lambda sv: 1 / ((sv**2 - 1) * P(dv, sv)**2), [tv, 10, 100, mp.inf])
    wl = max(wl, abs(qint / Qs(dv, tv) - 1))
    tv = mp.mpf(10)**6
    wh = max(wh, abs(Qs(dv, tv) * (2 * dv + 1) * tv**(dv + 1) / Nd(dv) - 1))
chk("Wronskian (t^2-1)(P Q'-P' Q) = -1 for standard type-3 P,Q", worst < mp.mpf(10)**-12, mp.nstr(worst, 3))
chk('Q_d of the proof (P int_t^inf ds/((s^2-1)P^2)) = standard Q_d', wl < mp.mpf(10)**-10, mp.nstr(wl, 3))
chk('Q_d ~ N_d t^(-d-1)/(2d+1)', wh < mp.mpf(10)**-9, mp.nstr(wh, 3))
dv = mp.mpf(3) / 4
e1, e2_ = mp.mpf(10)**-8, mp.mpf(10)**-12
slope = (Qs(dv, 1 + e1) - Qs(dv, 1 + e2_)) / (mp.log(e1) - mp.log(e2_))
chk('Q_d horizon singularity -1/2 log(t-1)', abs(slope + mp.mpf(1) / 2) < mp.mpf(10)**-6, mp.nstr(slope, 10))


def grow_coeffs(dv, nmax):
    a_ = [mp.mpf(1)]
    for nn in range(1, nmax + 1):
        den = (-2 * nn) * (2 * dv + 1 - 2 * nn)
        a_.append((dv - 2 * nn + 2) * (dv - 2 * nn + 1) * a_[-1] / den)
    return a_


mp.mp.dps = 40
for Nn, dv in ((1, mp.mpf(1) / 2), (2, mp.mpf(3) / 2), (3, mp.mpf(5) / 2)):
    a_ = grow_coeffs(dv, Nn - 1)
    sg = -dv - 1
    kap = (sg + 2) * (sg + 1) * a_[Nn - 1] / (2 * sg + 1)
    gfun = lambda tv: (Nd(dv) * P(dv, tv) / tv**dv - sum(a_[j] * tv**(-2 * j) for j in range(Nn))) * tv**(2 * Nn)
    T0 = mp.mpf(10)**4
    num = (gfun(2 * T0) - gfun(T0)) / mp.log(2)
    chk(f'half-integer d={mp.nstr(dv,3)}: log coefficient kappa={mp.nstr(kap,12)} vs numeric', abs(num - kap) < mp.mpf(10)**-6, mp.nstr(num, 12))
kap12 = (mp.mpf(-3) / 2 + 2) * (mp.mpf(-3) / 2 + 1) / (2 * mp.mpf(-3) / 2 + 1)
chk('kappa(d=1/2) = 1/8 (paper: (1/8) t^-3/2 log t in N P_1/2)', kap12 == mp.mpf(1) / 8)
good = True
for di in range(1, 7):
    a_ = grow_coeffs(mp.mpf(di), di // 2)
    tv = mp.mpf('2.7')
    good &= abs(sum(a_[j] * tv**(di - 2 * j) for j in range(di // 2 + 1)) / Nd(mp.mpf(di)) - mp.legendre(di, tv)) < mp.mpf(10)**-30
chk('integer d: growing series terminates and equals P_d (d=1..6), no log', good)
dv = mp.mpf(1) / 3
a_ = grow_coeffs(dv, 60)
dec = [Nd(dv) * P(dv, tv) - sum(a_[j] * tv**(dv - 2 * j) for j in range(61)) for tv in (mp.mpf(30), mp.mpf(60))]
sl = mp.log(dec[0] / dec[1]) / mp.log(2)
chk('d=1/3: P_d minus growing ladder scales as t^(-d-1)', abs(sl - (dv + 1)) < mp.mpf(10)**-3, mp.nstr(sl, 8))

print('== Green estimate (Eq. (G.34g)); order of integration exchanged, kernel Q_d/P_d', flush=True)
mp.mp.dps = 30


def green(dv, av, kv, uv):
    # y(u) = -h(u) int_k^1 h(v) f(v) G(max(u,v)) dv,
    # G(s) = int_s^1 ds/((s^2-k^2)h^2) = [q(s/k)-q(1/k)]/(N^2 k^(2d+1)), q = Q_d/P_d
    N = Nd(dv)
    h = lambda z_: N * kv**dv * P(dv, z_ / kv)
    qf = lambda z_: Qs(dv, z_ / kv) / P(dv, z_ / kv)
    q1 = qf(mp.mpf(1))
    Gk = lambda z_: (qf(z_) - q1) / (N**2 * kv**(2 * dv + 1))
    part1 = Gk(uv) * mp.quad(lambda vv: h(vv) * vv**av, [kv, min(2 * kv, uv), mp.sqrt(kv * uv), uv])
    part2 = mp.quad(lambda vv: h(vv) * vv**av * Gk(vv), [uv, mp.sqrt(uv), 1])
    return -h(uv) * (part1 + part2)


kv, av, uv = mp.mpf('0.01'), mp.mpf('0.7'), mp.mpf('0.2')
Jex = lambda sv: (sv**(av + 2) - kv**(av + 2)) / (av + 2)
direct = -uv * mp.quad(lambda sv: Jex(sv) / ((sv**2 - kv**2) * sv**2), [uv, 0.5, 1])
chk('kernel form of Eq. (B.5) = direct double integral (d=1)', abs(green(mp.mpf(1), av, kv, uv) - direct) < mp.mpf(10)**-15, mp.nstr(direct, 12))
cases = ((mp.mpf('0.6'), mp.mpf('1.2')), (mp.mpf('0.6'), mp.mpf('0.3')), (mp.mpf('0.6'), mp.mpf('-1.2')),
         (mp.mpf('0.3'), mp.mpf('0.6')), (mp.mpf('1.7'), mp.mpf('0.6')), (mp.mpf('0.5'), mp.mpf('0.5')))
for dv, av in cases:
    sup = []
    for kv in (mp.mpf('1e-2'), mp.mpf('1e-4'), mp.mpf('1e-6')):
        pts = [kv * mp.mpf('1.001'), 3 * kv, mp.sqrt(kv), mp.mpf('0.3'), mp.mpf('0.9')]
        wgt = lambda z_: z_**min(av, dv) * ((1 + abs(mp.log(z_))) if av == dv else 1)
        sup.append(max(abs(green(dv, av, kv, uv_)) / wgt(uv_) for uv_ in pts))
    chk(f'd={mp.nstr(dv,3)}, a={mp.nstr(av,3)} (a>-d-1): sup |y|/bound stays bounded as k->0', sup[2] < 1.5 * sup[0] + 0.5, [mp.nstr(v_, 5) for v_ in sup])
dv, av = mp.mpf(1), mp.mpf(-2)
vals = [green(dv, av, kv, mp.mpf('0.5')) for kv in (mp.mpf('1e-2'), mp.mpf('1e-4'), mp.mpf('1e-6'))]
chk('d=1, a=-2 (excluded threshold): y(0.5) grows linearly in log(1/k)', abs((vals[2] - vals[1]) / (vals[1] - vals[0]) - 1) < 0.05, [mp.nstr(v_, 8) for v_ in vals])
dv, av = mp.mpf('0.6'), mp.mpf('1.2')
uv = mp.mpf('0.4')
ex = (uv**av - uv**dv) / ((av - dv) * (av + dv + 1))
dif = [abs(green(dv, av, kv, uv) - ex) for kv in (mp.mpf('1e-3'), mp.mpf('1e-5'))]
chk('extremal limit of the Green inverse at fixed u', dif[1] < dif[0] / 50, [mp.nstr(v_, 5) for v_ in dif])
print(f'\n{sum(ok)}/{len(ok)} passed')
