# chunk2b.py -- outward integration on the stable manifold (verify2)
# usage: python -I chunk2b.py TAG s0 s_end H nlev a1 a2 a3 a4 B [dps]
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from radial import Model, gbs_step, initial_data, HERE

args = sys.argv[1:]
tag = args[0]
s0, s_end, H = mp.mpf(args[1]), mp.mpf(args[2]), mp.mpf(args[3])
nlev = int(args[4])
dps = int(args[10]) if len(args) > 10 else 60
M = Model(dps)
s0, s_end, H = mp.mpf(args[1]), mp.mpf(args[2]), mp.mpf(args[3])
amps = [mp.mpf(a) for a in args[5:9]]
B = mp.mpf(args[9])
seq = [2 * (j + 1) for j in range(nlev)]

Y = initial_data(M, s0, amps, B)
s = s0
out = open(os.path.join(HERE, f'traj_{tag}.jsonl'), 'w')
meta = dict(tag=tag, s0=str(s0), s_end=str(s_end), H=str(H), seq=seq, amps=[str(a) for a in amps],
            B=str(B), dps=dps)
out.write(json.dumps(meta) + '\n')


def dump(s, Y, err):
    out.write(json.dumps([mp.nstr(s, 20), mp.nstr(err, 3)] + [mp.nstr(y, dps - 5) for y in Y]) + '\n')
    out.flush()


dump(s, Y, mp.mpf(0))
t0 = time.time()
nsteps = int(mp.nint((s_end - s0) / H))
maxerr = mp.mpf(0)
for k in range(nsteps):
    Y, err = gbs_step(M.rhs, Y, H, seq)
    s = s0 + (k + 1) * H
    maxerr = max(maxerr, err)
    dump(s, Y, err)
    y1, y2 = M.phis[2] + Y[2], M.phis[3] + Y[3]
    if not (y1 > 0 and y2 > 0) or abs(Y[8]) > 100:
        print("stopping: left Kahler cone / runaway at s =", mp.nstr(s, 6))
        break
    if k % 40 == 0:
        print(f"s = {mp.nstr(s, 6):>8}  |dphi|_inf = {mp.nstr(max(abs(x) for x in Y[:4]), 4)}  "
              f"w = {mp.nstr(Y[8], 6)}  step err = {mp.nstr(err, 3)}  t = {time.time() - t0:.0f}s",
              flush=True)
out.close()
print(f"done {tag}: {k + 1} steps, {M.nevals} rhs evals, max GBS rel. error estimate = "
      f"{mp.nstr(maxerr, 3)}, wall {time.time() - t0:.0f}s")
