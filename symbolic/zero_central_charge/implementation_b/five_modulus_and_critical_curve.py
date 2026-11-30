import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import sympy as sp, mpmath as mp, itertools
from engine import jet
from analyze import analyze, classes
# ---------- five-modulus
s, l, u, v, b = Y = sp.symbols('s l u v b', real=True)
r6 = sp.Symbol('r6', positive=True)
D = s*(l**2-u**2-v**2-b**2) + r6*u*b**2 + b*(s-l)**2
J = jet(D, Y, [r6], 0, [0,0,2,0,0], [0,0,0,-1,0], 0, [0]*5, [1,1,0,0,0])
A = analyze(J, {r6: sp.sqrt(6)})
print('FIVE: Q2', A['Q2'], 'grad', A['grad'])
print(' spectrum', [mp.nstr(e, 12) for e in A['ev']])
cl = classes(A['ev']); print(' classes', {k: len(vv) for k, vv in cl.items()})
# claimed entry: <e_b, Gamma(2 d_xs, 2 d_xs)>; coordinates (x^s..x^b, y^s..y^b)
N = A['N']; T = A['T']; G = A['G']
def cov3(a, bb, c):
    return sum(a[i]*bb[j]*c[k]*T[tuple(sorted((i,j,k)))] for i in range(N) for j in range(N) for k in range(N) if a[i] and bb[j] and c[k])/(20*A['Q2'])
def unit(i):
    vec = [mp.mpf(0)]*N; vec[i] = 1/mp.sqrt(G[i,i]); return vec
print(' G diag', [mp.nstr(G[i,i],6) for i in range(N)], ' H rows for xs,yb eigen-check:')
Hn = mp.inverse(G)*A['H']/(2*A['Q2'])
print('  H[xs,:]', [mp.nstr(Hn[0,j],6) for j in range(N)])
print('  H[yb,:]', [mp.nstr(Hn[9,j],6) for j in range(N)])
print(' <e_yb,Gamma(e_xs,e_xs)> =', mp.nstr(cov3(unit(9), unit(0), unit(0)), 20), ' claimed -sqrt2/5 =', mp.nstr(-mp.sqrt(2)/5, 20))
# full Gamma norm in eigenbasis
fast = cl.get(6, []); slow = cl.get(2, [])
for f in fast:
    Mx = mp.matrix(len(slow), len(slow))
    for i, a in enumerate(slow):
        for j, c in enumerate(slow):
            Mx[i, j] = A['t3'](f, a, c)
    print(' fast', f, 'eigs of Gamma^f on E1:', [mp.nstr(x, 12) for x in mp.eigsy(Mx, eigvals_only=True)])

# ---------- three-modulus unaligned example of Appendix D.7
s, t, w = Y = sp.symbols('s t w', real=True)
a, C, S, k = P = sp.symbols('a C S k', real=True)
D = s*t**2 + (a*s - (1+a)*t)*w**2 + w**3
q0 = 2*C*k; q = [2*S*(1+k), 4*S*k, 0]; p0 = 2*S*k; p = [2*C*(1-k), -2*C*k, 0]
J = jet(D, Y, list(P), q0, q, p, p0, [0,0,0], [1,1,0])
mp.mp.dps = 60
delta = mp.atan2(mp.sqrt(3), 2)/2
subs = {a: -(1+sp.sqrt(7))/2, k: 1/sp.sqrt(7), C: sp.cos(sp.atan2(sp.sqrt(3), 2)/2), S: sp.sin(sp.atan2(sp.sqrt(3), 2)/2)}
A = analyze(J, subs, digits=50)
print('SEC6: Q2', mp.nstr(A['Q2'], 30), 'max|grad|', mp.nstr(A['grad'], 5))
print(' spectrum', [mp.nstr(e, 25) for e in A['ev']])
cl = classes(A['ev']); print(' classes', {kk: len(vv) for kk, vv in cl.items()})
N = A['N']; T = A['T']; G = A['G']; Hn = mp.inverse(G)*A['H']/(2*A['Q2'])
print(' G diag', [mp.nstr(G[i,i],6) for i in range(N)])
jj = -mp.sqrt(3)/(2*mp.sqrt(7)+5); KK = mp.sqrt(2/(1+jj**2))
F = [0,0,KK,0,0,KK*jj]; U = [0,0,-KK*jj,0,0,KK]   # coords (xs,xt,xw,ys,yt,yw)
def app(vv): return [sum(Hn[i,j]*vv[j] for j in range(N)) for i in range(N)]
print(' H F - 6F', mp.nstr(max(abs(x-6*y) for x,y in zip(app(F),F)),5), ' H U - 2U', mp.nstr(max(abs(x-2*y) for x,y in zip(app(U),U)),5))
val = sum(F[i]*U[j]*U[kk]*T[tuple(sorted((i,j,kk)))] for i in range(N) for j in range(N) for kk in range(N))/(20*A['Q2'])
print(' <F,Gamma(U,U)> =', mp.nstr(val, 30), ' claimed', mp.nstr(mp.mpf(3)/140*mp.sqrt(7959+2874*mp.sqrt(7)), 30))
fast = cl.get(6, []); slow = cl.get(2, []); flat = cl.get(0, [])
for f in fast:
    Mx = mp.matrix(len(slow), len(slow))
    for i, a_ in enumerate(slow):
        for j, c in enumerate(slow):
            Mx[i, j] = A['t3'](f, a_, c)
    print(' fast', f, 'Gamma^f on E1 eigs:', [mp.nstr(x, 15) for x in mp.eigsy(Mx, eigvals_only=True)])
tot = mp.sqrt(sum(A['t3'](f, a_, c)**2 for f in fast for a_ in slow for c in slow))
print(' Frobenius norm of Gamma:', mp.nstr(tot, 20))
for z in flat:
    print(' flat-slow-slow block max:', mp.nstr(max(abs(A['t3'](z, a_, c)) for a_ in slow for c in slow), 5),
          ' flat-fast-fast max:', mp.nstr(max(abs(A['t3'](z, a_, c)) for a_ in fast for c in fast), 5),
          ' flat^3:', mp.nstr(abs(A['t3'](z, z, z)), 5))
