"""Rational (integer d_abc) 8-modulus variant: Galois-closed doubling of the spectator block."""
import sys, itertools
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import sympy as sp, mpmath as mp
from engine import jet, covariant, contract3
s, l, u, v, b1, b2, m1, m2 = Y = sp.symbols('s l u v b1 b2 m1 m2', real=True)
L = sp.Symbol('L', positive=True)
e1, e2, e3, e4, e5, e6 = ET = sp.symbols('e1:7', real=True)
D = (s*(l**2 - u**2 - v**2) - l*(b1**2 + 6*b2**2 + m1**2 + 2*m2**2) + 12*u*b1*b2 + 4*u*m1*m2
     + e1*b1*m1**2 + e2*b1*m1*m2 + e3*b1*m2**2 + e4*b2*m1**2 + e5*b2*m1*m2 + e6*b2*m2**2)
n = 8
d = {}
P = sp.Poly(D, *Y)
print('d_abc (=6*coef/multiplicity):')
for mon, c in P.terms():
    mult = sp.prod([sp.factorial(k) for k in mon]); print('  ', mon, sp.factor(c*mult))
q = [0]*n; q[2] = 2; p = [0]*n; p[3] = -1
J = jet(D, Y, [L] + list(ET), 0, q, p, 0, [0]*n, [1, L, 0, 0, 0, 0, 0, 0])
print('V0', J['V0'], 'grad', set(J['grad']))
print('g =', J['g'])
Cv = covariant(J)
G, H, T3, Q2 = Cv['G'], Cv['H'], Cv['T3'], Cv['V0']
Hn = (Cv['Ginv']*H/(2*Q2)).applyfunc(sp.simplify)
names = ['x'+str(y) for y in Y] + ['y'+str(y) for y in Y]
print('H nonzero:', {(names[i], names[j]): Hn[i, j] for i in range(16) for j in range(16) if Hn[i, j] != 0})
print('charpoly factors:', sp.factor(Hn.charpoly().as_expr()))
# G-unit eigenvectors: b-block and m-block need diagonalisation
iyb1, iyb2, iym1, iym2 = 12, 13, 14, 15
def unitvec(coefs):
    vec = [0]*16
    for i, c in coefs.items(): vec[i] = c
    nrm = sp.sqrt(sum(vec[i]*vec[j]*G[i, j] for i in range(16) for j in range(16)))
    return [sp.simplify(c/nrm) for c in vec]
r6, r2 = sp.sqrt(6), sp.sqrt(2)
# eigenvectors of H in b-plane: H = [[0? ...]] solve generically
def eigvecs(i, j, val):
    sub = Hn.extract([i, j], [i, j]); ns = (sub - val*sp.eye(2)).nullspace()
    return [unitvec({i: w[0], j: w[1]}) for w in ns]
Fv = eigvecs(iyb1, iyb2, 6); Sm = eigvecs(iym1, iym2, 2)
print('fast vectors:', len(Fv), ' slow spectator vectors:', len(Sm))
print('b-plane block', Hn.extract([12, 13], [12, 13]), ' m-plane block', Hn.extract([14, 15], [14, 15]))
print('Gamma(F_a; m_i, m_j) for generic integer spectator cubic e1..e6:')
for a, F in enumerate(Fv):
    for i, j in itertools.combinations_with_replacement(range(len(Sm)), 2):
        print('  F%d m%d m%d :' % (a, i, j), sp.simplify(contract3(T3, F, Sm[i], Sm[j])/(20*Q2)))
# other slow directions feeding the fast ones?
slow_other = [0, 2, 3, 8, 10, 11]
oth = set()
for F in Fv:
    for i in slow_other:
        ei = [0]*16; ei[i] = 1
        for j in range(16):
            ej = [0]*16; ej[j] = 1
            if Hn[j, j] == 2 or j in (14, 15):
                oth.add(sp.simplify(contract3(T3, F, ei, ej)))
print('components <F; (s,u,v-type slow), any slow>:', oth)
# flat-slow-slow / flat-fast-fast blocks (constancy of spectrum)
flat = [i for i in range(16) if all(Hn[i, j] == 0 for j in range(16))]
print('flat:', [names[i] for i in flat])
bad = set()
slowidx = [i for i in range(16) if i not in flat and i not in (12, 13)]
for z in flat:
    ez = [0]*16; ez[z] = 1
    vecs = [[1 if kk == i else 0 for kk in range(16)] for i in [0, 2, 3, 8, 10, 11]] + Sm
    for A_, B_ in itertools.combinations_with_replacement(vecs, 2):
        bad.add(sp.simplify(contract3(T3, ez, A_, B_)))
    for A_, B_ in itertools.combinations_with_replacement(Fv, 2):
        bad.add(sp.simplify(contract3(T3, ez, A_, B_)))
    for A_, B_ in itertools.combinations_with_replacement([[1 if kk == i else 0 for kk in range(16)] for i in flat], 2):
        bad.add(sp.simplify(contract3(T3, ez, A_, B_)))
print('flat-slow-slow, flat-fast-fast, flat^3 components:', bad)
