import sys, itertools, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import sympy as sp
from engine import jet, covariant, contract3

s, l, u, v, b, m = Y = sp.symbols('s l u v b m', real=True)
L, eta, lam, mu = sp.symbols('L eta lam mu', positive=True)
D = s * (l**2 - u**2 - v**2) - l * (b**2 + m**2) + u * (lam * b**2 + mu * m**2) + eta * b * m**2
t0 = time.time()
# charges q_u = 2, p^v = -1
q = [0, 0, 2, 0, 0, 0]; p = [0, 0, 0, -1, 0, 0]
J = jet(D, Y, [L, eta, lam, mu], 0, q, p, 0, [0] * 6, [1, L, 0, 0, 0, 0])
print('jet time', time.time() - t0)
print('V0 =', J['V0'], ' grad =', J['grad'])
print('g =', J['g'].diagonal(), 'offdiag zero:', J['g'].is_diagonal())
names = ['xs', 'xl', 'xu', 'xv', 'xb', 'xm', 'ys', 'yl', 'yu', 'yv', 'yb', 'ym']
print('Hessian nonzero entries (general lam, mu):')
for i in range(12):
    for j in range(i, 12):
        if J['Hess'][i, j] != 0: print('  ', names[i], names[j], J['Hess'][i, j])
sub = {lam: sp.sqrt(6), mu: sp.sqrt(2)}
Cv = covariant(J, subs=sub)
G, H, T3 = Cv['G'], Cv['H'], Cv['T3']
Q2 = Cv['V0']
Hn = (Cv['Ginv'] * H / (2 * Q2)).applyfunc(sp.simplify)
print('Q^2 =', Q2, ' G diag =', G.diagonal())
print('H diagonal?', Hn.is_diagonal(), ' diag =', Hn.diagonal())
# unit vectors (G diagonal)
E = []
for i in range(12):
    vec = [0] * 12; vec[i] = 1 / sp.sqrt(G[i, i]); E.append(vec)
hd = [Hn[i, i] for i in range(12)]
flat = [i for i in range(12) if hd[i] == 0]
slow = [i for i in range(12) if hd[i] == 2]
fast = [i for i in range(12) if hd[i] == 6]
print('flat', [names[i] for i in flat], 'slow', [names[i] for i in slow], 'fast', [names[i] for i in fast])
def comp(i, j, k):
    return sp.simplify(contract3(T3, E[i], E[j], E[k]) / (20 * Q2))
print('--- Gamma: <fast; slow, slow> nonzero entries')
for f in fast:
    for i, j in itertools.combinations_with_replacement(slow, 2):
        c = comp(f, i, j)
        if c != 0: print('  ', names[f], names[i], names[j], c, ' ratio to claimed:', sp.simplify(c / ((7 + 4 * sp.sqrt(3)) * eta / (5 * sp.sqrt(2 * L)))))
print('--- all nonzero unit-frame components of nabla^3V/(20Q^2) by block type')
lab = {}
for i in range(12): lab[i] = 'Z' if i in flat else ('S' if i in slow else 'F')
blocks = {}
for i, j, k in itertools.combinations_with_replacement(range(12), 3):
    c = comp(i, j, k)
    if c != 0:
        key = ''.join(sorted(lab[i] + lab[j] + lab[k]))
        blocks.setdefault(key, []).append((names[i], names[j], names[k], c))
for key in sorted(blocks):
    print(key, len(blocks[key]))
    for it in blocks[key]: print('    ', it)
# ordinary third derivative and connection pieces for b,m,m
ib, im = names.index('yb'), names.index('ym')
print('ordinary d_b d_m d_m V =', sp.simplify(J['T'].get(tuple(sorted((ib, im, im))), 0).subs(sub)))
print('covariant            =', T3[tuple(sorted((ib, im, im)))])
