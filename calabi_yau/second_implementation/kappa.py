# kappa.py -- predicted leading nonlinear offset of the slow-mode local exponent (verify2)
#  P1(s) = <v1, dphi>_G* = xi1 + kappa xi1^2 + ...  (xi1 = a1 e^{-c1 s}, other modes deeper)
#  => c_loc(s) = -d log P1/ds = c1 (1 + kappa xi1 + O(xi1^2))
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from radial import Model, HERE
from param import StableManifold

class _Tee:
    def __init__(self, path):
        self.f, self.o = open(path, 'w'), sys.stdout

    def write(self, s):
        self.o.write(s)
        self.f.write(s)
        self.f.flush()

    def flush(self):
        self.o.flush()


sys.stdout = _Tee(os.path.join(HERE, 'kappa.log'))
M = Model(60)
SM = StableManifold(M, 2.6)
SM.iterate(verbose=False)
Gs = M.Gs
idx = SM.S.index[(2, 0, 0, 0, 0)]
kappa = mp.fsum(Gs[i][j] * M.v[0][i] * SM.Phi[idx][j] for i in range(4) for j in range(4))
print("kappa = <v1, Phi_{xi1^2}>_G* =", mp.nstr(kappa, 12))
print("W_{xi1^2} (w = ... + W xi1^2) =", mp.nstr(SM.Wc[idx], 12), " analytic c1/(2(1-2c1)) =",
      mp.nstr(M.c[0] / (2 * (1 - 2 * M.c[0])), 12))
for tag, s in (('A', 45), ('A', 40), ('B', 40), ('B', 35)):
    meta = json.loads(open(os.path.join(HERE, f'traj_{tag}.jsonl')).readline())
    a1 = mp.mpf(meta['amps'][0])
    xi = a1 * mp.exp(-M.c[0] * s)
    print(f"run {tag}, s={s}: predicted c_loc - c1 ~ c1*kappa*xi1 = {mp.nstr(M.c[0] * kappa * xi, 4)}")
