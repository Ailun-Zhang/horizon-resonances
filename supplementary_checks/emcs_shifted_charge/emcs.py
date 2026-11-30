"""Differentiate the EM-CS potential and eliminate canonical charges for h=(2,6)."""
import sympy as s

x, y, lam, a, b, p, m = s.symbols("x y lam a b p m", real=True)
V = (y**3*p**2 + 3*y*(m-x*p)**2
     + (a+x*b+lam*(3*x*x*m-x**3*p))**2/y**3
     + (b+lam*(6*x*m-3*x*x*p))**2/(3*y))/2
grad = s.Matrix([V.diff(v) for v in (x, y)])
M = s.hessian(V, (x, y))
example = {x:1, y:1, lam:0, a:1, b:0, p:1, m:1}
print("counterexample V, gradient, Hessian:", V.subs(example), grad.subs(example).T, M.subs(example))
assert V.subs(example) == 1 and grad.subs(example).is_zero_matrix
assert M.subs(example) == s.diag(3, 9)
canonical = {x:0, y:1}
C, vstar, hess = grad.subs(canonical), V.subs(canonical), M.subs(canonical)
trace = hess.trace()-12*vstar
det = hess.det()-27*vstar**2

# p1=1 makes the axion equation linear with a nonzero coefficient of p0.
z = s.symbols("z")
sub = {m:1, p:b*(a+2*lam)/3}
assert C[0].subs(sub).expand() == 0
def even_polynomial(expr):
    terms = s.Poly(expr.subs(sub).expand(), b).terms()
    assert all(power[0] % 2 == 0 for power, _ in terms)
    return s.Poly(sum(c*z**(power[0]//2) for power, c in terms), a,z,lam).clear_denoms()[1].as_expr()

eqs = [even_polynomial(expr) for expr in (C[1],trace,det)]
basis = s.groebner(eqs, z, a, lam, order="lex")
eliminant = s.factor(basis.polys[-1].as_expr())
print("canonical p1=1, ideal in lambda:", eliminant)
assert s.Poly(eliminant,lam).monic() == s.Poly((lam**2-1)*(4*lam**2-9),lam).monic()
for val in (1,-1,s.Rational(3,2),-s.Rational(3,2)):
    # D0-D4 examples with the sign required by the fast eigenvalue 6.
    q0 = s.sign(val) if abs(val) == 1 else -s.sign(val)
    test = {lam:val, a:q0, b:0, p:0, m:1}
    assert all(s.simplify(t.subs(test)) == 0 for t in [*C,trace,det])
    print("example (lambda,q0,q1,p0,p1):", val,q0,0,0,1)
for val in (1,-1):
    test = {m:0, p:1, b:0, a:val}
    assert all(s.simplify(t.subs(test)) == 0 for t in [*C,trace,det])
print("canonical D0-D6, p0=1 and q0=+/-1: all real lambda")

# Canonical p1=0. Stationarity is a*b=0 and a^2+b^2/9=1.
for bval in (3,-3):
    test = {m:0,p:1,b:bval,a:0}
    assert all(s.simplify(c.subs(test)) == 0 for c in C)
    hv = s.simplify((2*hess/(3*vstar)).subs(test))
    assert hv == s.diag(4-2*lam*bval/3,2)
    print("canonical D2-D6, q1 =", bval,"requires lambda =", -3/s.Integer(bval))

# At a critical point the terms with dV in the third covariant derivative
# vanish. The canonical scalar metric is proportional to the identity.
vars2 = (x,y)
conn = {(0,0,1):-1, (0,1,0):-1, (1,0,0):1, (1,1,1):-1}
def third(i,j,k):
    return (V.diff(vars2[i],vars2[j],vars2[k]).subs(canonical)
            - sum(conn.get((s0,i,j),0)*hess[s0,k]+conn.get((s0,j,k),0)*hess[s0,i]
            +conn.get((s0,k,i),0)*hess[s0,j] for s0 in (0,1)))

tensor = {(i,j,k):third(i,j,k) for i in (0,1) for j in (0,1) for k in (0,1)}
assert s.factor(tensor[1,0,0].subs({m:0,p:1,b:0,a:1})) == 0
assert s.factor(tensor[1,0,0].subs({m:0,p:1,b:0,a:-1})) == 0

for val in (1,-1,s.Rational(3,2),-s.Rational(3,2)):
    target = {m:1, p:b*(a+2*val)/3, lam:val}
    eqs2 = [s.expand(el.subs(target)) for el in (C[1],trace,det)]
    basis2 = s.groebner(eqs2,b,a,domain=s.QQ)
    def residue(poly):
        return basis2.reduce(s.expand(poly))[1]
    slow = (9*vstar*s.eye(2)-hess).subs(target).applyfunc(residue)
    fast = (hess-3*vstar*s.eye(2)).subs(target).applyfunc(residue)
    # Contract one index and reduce before the next contraction.
    cur = {idx:residue(el.subs(target)) for idx,el in tensor.items()}
    for axis,proj in enumerate((fast,slow,slow)):
        cur = {idx:residue(sum(proj[idx[axis],j]*cur[idx[:axis]+(j,)+idx[axis+1:]]
                               for j in (0,1))) for idx in cur}
    assert all(element == 0 for element in cur.values())
print("zero resonant projection on all four canonical p1=1 loci")
for bval in (3,-3):
    assert s.factor(tensor[0,1,1].subs({m:0,p:1,b:bval,a:0,lam:-3/s.Integer(bval)})) == 0
