# chunk1_alt.py -- convention side-checks for chunk 1 (verify2)
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
import mpmath as mp
from jets import JetSpace, QF, Cplx, bh_potential
import chunk1 as c1

mp.mp.dps = 50
# (a) alternative reading: d_abc y^a y^b y^c = D  (vol = D/6) -> d entries divided by 6
d, ch, x0, y0, I, half = c1.setup('mp')
d6 = [[[e / 6 for e in row] for row in mat] for mat in d]
sp = JetSpace(6, 1)
out = bh_potential(sp, 3, d6, ch, x0, y0, I, half)
V = out['V'].map(lambda a: mp.re(a))
print("alt reading vol=D/6: V(t*) =", mp.nstr(V.c[0], 20), " max|grad| =",
      mp.nstr(max(abs(sp.deriv(V, (i,))) for i in range(6)), 5))
# (b) exact raw (non-covariant) third derivative and the would-be 'resonance' without Christoffels
E = c1.compute('exact')
T = E['T']
print("exact raw  V_{y2 x3 x3} =", T[4][2][2], "  covariant =", E['nab3'][4][2][2])
raw22 = T[4][2][2] * QF(0, 2, 0, 0) / (E['V0'] * 20)
print("non-covariant <w,Gamma(u2,u2)> would be", raw22, "=", mp.nstr(raw22.to_mp(mp), 20))
print("|Z|^2 at t* (exact) :", (E['out']['W'].c[0] * E['out']['W'].c[0].conjugate() * E['out']['eK'].c[0]).re)
