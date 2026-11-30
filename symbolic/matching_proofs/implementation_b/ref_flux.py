# Closure check: the unstable tails of L5 (slow 16/27, -8/27 log u, 8/27 Btilde; fast 4/45)
# must pair with the extremal variations u dA and u^2 (dB + dP log u) into an exact, u-independent one-form,
# and reproduce the RG form  -(4/9) <P, B + P log k>  of Appendix B (derived there without L3-L7).
import sympy as sp
u, ell = sp.symbols('u ell', positive=True)
R = sp.Rational
# abstract pairings: PdP=<P,dP>, BdP=<B,dP>, PdB=<P,dB>;  <dA, Gamma_A^* v> = <Gamma(A,dA), v> = <dP, v>/2
PdP, BdP, PdB, c0 = sp.symbols('PdP BdP PdB c0')
W = lambda f, g: sp.simplify((f * sp.diff(g, u) - sp.diff(f, u) * g) * u**2)   # u^2 * Wronskian (flux weight du/dtau ~ u^2)
# slow: ext = u dA ; tail = Gamma_A^*[ (8/27) B + P( (16/27) ell - (8/27) log u + c0 ) ] u^-2
slow = R(1, 2) * (R(8, 27) * BdP * W(u, u**-2) + PdP * W(u, u**-2 * (R(16, 27) * ell - R(8, 27) * sp.log(u) + c0)))
# fast: ext = u^2 (dB + dP log u) ; tail = (4/45) P u^-3
fast = R(4, 45) * (PdB * W(u**2, u**-3) + PdP * W(u**2 * sp.log(u), u**-3))
tot = sp.expand(slow + fast)
print('total flux =', tot)
print('PASS' if sp.diff(tot, u) == 0 else 'FAIL', 'u-independent (log u cancels between the slow -8/27 and the fast 4/45)')
print('PASS' if sp.simplify(tot.coeff(BdP) - tot.coeff(PdB)) == 0 else 'FAIL', 'exact in B:  coefficient of <B,dP> equals that of <P,dB>:', tot.coeff(BdP))
print('PASS' if sp.simplify(tot.coeff(ell).coeff(PdP) - 2 * tot.coeff(PdB)) == 0 else 'FAIL',
      'log k term = same coefficient times d|P|^2  ->  -(4/9) d[<P,B> + |P|^2 log k]')
