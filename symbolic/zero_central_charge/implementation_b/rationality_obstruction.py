"""Singular locus of the six-modulus cubic cone and the GL(6,C) invariant
I = q*(L1,L2)^2/(q*(L1,L1) q*(L2,L2)) = (1-lam*mu)^2/((1-lam^2)(1-mu^2))."""
import sympy as sp
s, l, u, v, b, m, lam, mu = sp.symbols('s l u v b m lam mu')
eta = 1
D = s*(l**2-u**2-v**2) - l*(b**2+m**2) + u*(lam*b**2+mu*m**2) + eta*b*m**2
grad = [sp.diff(D, z) for z in (s, l, u, v, b, m)]
# chart s=1: expect only the point l=u=v=b=m=0 (so each variable is nilpotent mod the ideal)
eqs = [g.subs(s, 1) for g in grad] + [lam**2-6, mu**2-2]
G = sp.groebner(eqs, l, u, v, b, m, lam, mu, order='grevlex')
for var in (l, u, v, b, m):
    k = next((n for n in range(1, 12) if G.contains(var**n)), None)
    print(f'chart s=1: {var}^{k} in ideal' if k else f'chart s=1: {var} NOT nilpotent')
# chart s=0: expect b=m=0 and q=0
eqs0 = [g.subs(s, 0) for g in grad] + [lam**2-6, mu**2-2]
G0 = sp.groebner(eqs0, l, u, v, b, m, lam, mu, order='grevlex')
for var in (b, m):
    k = next((n for n in range(1, 12) if G0.contains(var**n)), None)
    print(f'chart s=0: {var}^{k} in ideal')
print('chart s=0: q in ideal:', G0.contains(l**2-u**2-v**2))
for sg in (1, -1):
    I = sp.nsimplify(sp.simplify((1-sg*sp.sqrt(6)*sp.sqrt(2))**2/((1-6)*(1-2))))
    print('invariant I for lam*mu = %+d*sqrt(12):' % sg, sp.radsimp(I), '=', sp.N(I, 12))
