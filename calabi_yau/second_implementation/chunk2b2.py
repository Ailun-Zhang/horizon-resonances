# chunk2b2.py -- outward integration from high-order stable-manifold data (verify2)
# usage: python -I chunk2b2.py TAG s0 s_end H nlev a1 a2 a3 a4 B Lam
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from radial import Model, gbs_step, HERE
from param import StableManifold

args = sys.argv[1:]
tag = args[0]
M = Model(60)
s0, s_end, H = mp.mpf(args[1]), mp.mpf(args[2]), mp.mpf(args[3])
nlev = int(args[4])
amps = [mp.mpf(a) for a in args[5:9]]
B = mp.mpf(args[9])
Lam = float(args[10])
seq = [2 * (j + 1) for j in range(nlev)]
logf = open(os.path.join(HERE, f'run_{tag}.log'), 'w')


def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    logf.write(s + '\n')
    logf.flush()


P(f"run {tag}: s0={s0} s_end={s_end} H={H} GBS levels={nlev} amps={[str(a) for a in amps]} B={B} Lam={Lam}")
t0 = time.time()
SM = StableManifold(M, Lam)
SM.iterate(verbose=False)
P(f"stable manifold: {SM.S.n} monomials (weight <= {Lam}), built in {time.time() - t0:.0f}s")

Y = SM.evaluate(s0, amps, B)
d0 = M.diagnostics(s0, Y)
P(f"initial data at s0: |dphi|_inf = {mp.nstr(max(abs(x) for x in Y[:4]), 5)}, w = {mp.nstr(Y[8], 8)}, "
  f"w_s = {mp.nstr(Y[9], 8)}")
P(f"  constraint residual of series data C = {mp.nstr(d0['C'], 3)}  (|phi_s|^2 = {mp.nstr(d0['ps2'], 5)}); "
  f"truncation proxy (top band) = {mp.nstr(SM.tail_size(s0, amps, B), 3)}")
P(f"  intended fast-mode amplitude at s0: a4 e^(-c4 s0) = {mp.nstr(amps[3] * mp.exp(-M.c[3] * s0), 3)}")

checkpoints = [mp.mpf(x) for x in (45, 40, 35, 30, 25, 20, 15, 10)]
out = open(os.path.join(HERE, f'traj_{tag}.jsonl'), 'w')
out.write(json.dumps(dict(tag=tag, s0=str(s0), s_end=str(s_end), H=str(H), seq=seq,
                          amps=[str(a) for a in amps], B=str(B), Lam=Lam)) + '\n')


def dump(s, Y, err):
    out.write(json.dumps([mp.nstr(s, 20), mp.nstr(err, 3)] + [mp.nstr(y, 55) for y in Y]) + '\n')
    out.flush()


dump(s0, Y, mp.mpf(0))
nsteps = int(mp.nint((s_end - s0) / H))
maxerr = mp.mpf(0)
s = s0
for k in range(nsteps):
    Y, err = gbs_step(M.rhs, Y, H, seq)
    s = s0 + (k + 1) * H
    maxerr = max(maxerr, err)
    dump(s, Y, err)
    y1, y2 = M.phis[2] + Y[2], M.phis[3] + Y[3]
    if not (y1 > 0 and y2 > 0) or abs(Y[8]) > 60:
        P("STOP: left Kahler cone / runaway at s =", mp.nstr(s, 6))
        break
    for cp in checkpoints:
        if abs(s - cp) < mp.mpf('1e-9') and cp < s0:
            Ys = SM.evaluate(s, amps, B)
            rel = max(abs(Y[i] - Ys[i]) for i in range(4)) / max(abs(Ys[i]) for i in range(4))
            relw = abs(Y[8] - Ys[8]) / abs(Ys[8])
            dd = M.diagnostics(s, Y)
            P(f"  s={mp.nstr(s, 4):>5}: |Y_int - Y_series|/|Y| : dphi {mp.nstr(rel, 3)}, w {mp.nstr(relw, 3)}; "
              f"series tail {mp.nstr(SM.tail_size(s, amps, B), 3)}; C/|phi_s|^2 = {mp.nstr(dd['C'] / dd['ps2'], 3)}; "
              f"t={time.time() - t0:.0f}s")
    if k % 40 == 0:
        P(f"s = {mp.nstr(s, 6):>8}  |dphi|_inf = {mp.nstr(max(abs(x) for x in Y[:4]), 4)}  "
          f"w = {mp.nstr(Y[8], 6)}  GBS err = {mp.nstr(err, 3)}")
out.close()
d1 = M.diagnostics(s, Y)
P(f"end s = {mp.nstr(s, 6)}: phi = {[mp.nstr(x, 12) for x in d1['phi']]}, w + s = {mp.nstr(Y[8] + s, 12)}, "
  f"|phi_s| = {mp.nstr(mp.sqrt(d1['ps2']), 3)}")
P(f"done {tag}: {k + 1} steps, {M.nevals} rhs evals, max GBS rel. error estimate = {mp.nstr(maxerr, 3)}, "
  f"wall {time.time() - t0:.0f}s")
