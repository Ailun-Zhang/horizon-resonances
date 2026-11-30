"""Three-modulus example in Appendix D.7: move along the exact critical curve (t^w=0, st^2 core) and recompute the spectrum."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import sympy as sp, mpmath as mp
from engine import jet
from analyze import analyze
mp.mp.dps = 40
s, t, w = Y = sp.symbols('s t w', real=True)
rat = lambda z: sp.Rational(int(mp.nint(mp.mpf(z)*mp.mpf(10)**34)), 10**34)
r7 = mp.sqrt(7); a = -(1+r7)/2; k = 1/r7; dl = mp.atan2(mp.sqrt(3), 2)/2; C = mp.cos(dl); S = mp.sin(dl)
D = s*t**2 + (rat(a)*s - (1+rat(a))*t)*w**2 + w**3
q0 = rat(2*C*k); q = [rat(2*S*(1+k)), rat(4*S*k), 0]; p0 = rat(2*S*k); p = [rat(2*C*(1-k)), rat(-2*C*k), 0]
def J_at(pt):
    return jet(D, Y, [], q0, q, p, p0, [rat(z) for z in pt[:3]], [rat(z) for z in pt[3:]])
pt = [mp.mpf(0)]*3 + [mp.mpf(1), mp.mpf(1), mp.mpf(0)]
A = analyze(J_at(pt), None, digits=30)
print('base spectrum', [mp.nstr(e, 14) for e in A['ev']])
flatvec = [A['E'][i, 0] for i in range(6)]
print('flat direction (coords xs,xt,xw,ys,yt,yw):', [mp.nstr(z, 8) for z in flatvec])
for step in (0.05, 0.2):
    pt2 = [pt[i] + step*flatvec[i] for i in range(6)]
    for it in range(8):   # Newton onto the critical curve, using pseudo-inverse off the flat direction
        Jc = J_at(pt2)
        g = mp.matrix([mp.mpf(sp.N(z, 35)) for z in Jc['grad']])
        Hm = mp.matrix(6, 6)
        for i in range(6):
            for j in range(6): Hm[i, j] = mp.mpf(sp.N(Jc['Hess'][i, j], 35))
        ev, W = mp.eigsy(Hm)
        dlt = mp.matrix(6, 1)
        for kk in range(6):
            if abs(ev[kk]) > 1e-3:
                proj = sum(W[i, kk]*g[i] for i in range(6))
                for i in range(6): dlt[i] -= W[i, kk]*proj/ev[kk]
        pt2 = [pt2[i] + dlt[i] for i in range(6)]
        if mp.norm(g) < 1e-25: break
    A2 = analyze(J_at(pt2), None, digits=30)
    print(f'step {step}: |grad|={mp.nstr(mp.norm(g),3)} point={[mp.nstr(z,8) for z in pt2]}')
    print('   Q2', mp.nstr(A2['Q2'], 15), ' spectrum', [mp.nstr(e, 12) for e in A2['ev']])
    print('   exponents c', [mp.nstr((-1+mp.sqrt(1+4*max(e,0)))/2, 10) for e in A2['ev']])
