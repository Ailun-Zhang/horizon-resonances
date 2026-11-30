"""Independent directional expansion of the fixed-charge black-hole potential.

Run with python -B verify_models.py (SymPy). Both the endpoint L and the
coefficients of the spectator cubic are parameters, never sample points.
"""
from itertools import combinations_with_replacement
from collections import Counter

import sympy as sp


def models():
    s, l, u, v, b, m = six = sp.symbols("s l u v b m", real=True)
    eta = sp.Symbol("eta", real=True)
    base = s * (l**2 - u**2 - v**2)
    cubic = base - l * (b**2 + m**2) + u * (sp.sqrt(6)*b**2 + sp.sqrt(2)*m**2) + eta*b*m**2
    yield six, cubic, { (4,5,5): (7+4*sp.sqrt(3))*eta/5 }, {}
    b1, b2, m1, m2 = sp.symbols("b1 b2 m1 m2", real=True)
    e = sp.symbols("e1:7", real=True)
    spectator = [b1*m1**2, b1*m1*m2, b1*m2**2, b2*m1**2, b2*m1*m2, b2*m2**2]
    cubic = (base - l*(b1**2+6*b2**2+m1**2+2*m2**2) + u*(12*b1*b2+4*m1*m2)
             + sum(c*t for c, t in zip(e, spectator)))
    # Expected positive-axis unit components at e1=1, with sqrt(2 L) removed.
    witness = {(4,6,6): 1, (4,7,7): sp.Rational(2,5), (5,6,7): sp.sqrt(12)/5}
    yield (s,l,u,v,b1,b2,m1,m2), cubic, witness, dict(zip(e, (1,0,0,0,0,0)))


def verify(coords, cubic, witness, specialization):
    n = len(coords)
    L = sp.Symbol("L", positive=True)
    point = dict(zip(coords, (1,L) + (0,)*(n-2)))
    x = sp.Matrix(sp.symbols(f"dx:{n}", real=True))
    dy = sp.Matrix(sp.symbols(f"dy:{n}", real=True))
    delta = x.col_join(dy)
    def at(field):
        return field.subs(point)

    # q_u=2 and p^v=-1. Derive the holomorphic numerator before using
    # the equivalent axion-translated expression for V in RESULTS.md.
    t = sp.Matrix(sp.symbols(f"t:{n}"))
    hol = (2*coords[2] - sp.diff(cubic,coords[3])).subs(dict(zip(coords,t)))
    assert sp.expand(hol - 2*(t[2]+t[0]*t[3])) == 0
    assert hol.subs(dict(zip(t,(sp.I,sp.I*L)+(0,)*(n-2)))) == 0
    assert sp.diff(hol,t[2]) == 2
    cyclic = [1, *range(4,n)]
    assert all(sp.diff(hol,t[i]) == 0 for i in cyclic)
    if specialization:
        d = sp.Poly(cubic.subs(specialization), *coords)
        assert all((c*sp.prod(sp.factorial(i) for i in exp)).is_Integer
                   for exp,c in d.terms())

    grad = sp.Matrix([sp.diff(cubic,c) for c in coords])
    B = grad.jacobian(coords)
    d_imag = sp.zeros(n,1)
    d_imag[0], d_imag[3] = 2*coords[3], 2*coords[0]
    assert (B[:,3]+d_imag).applyfunc(sp.expand) == sp.zeros(n,1)
    assert (B*sp.Matrix(coords)-2*grad).applyfunc(sp.expand) == sp.zeros(n,1)
    assert sp.expand(grad.dot(sp.Matrix(coords)) - 3*cubic) == 0
    d0, gD, B0 = at(cubic), at(grad), at(B)
    d1 = gD.dot(dy)
    dB = [B.diff(c) for c in coords]
    B1 = sum((M*a for M,a in zip(dB,dy)), sp.zeros(n))
    g = gD*gD.T/(4*d0**2) - B0/(4*d0)
    assert g.is_diagonal() and all(e.is_positive for e in g.diagonal())
    G = sp.diag(g,g)

    # B(epsilon) = B0 + epsilon B1. Only two linear solves are needed
    # for q(epsilon)^T B(epsilon)^(-1) q(epsilon) to cubic order.
    q0, q1 = sp.zeros(n,1), sp.zeros(n,1)
    q0[2], q1[0], q1[3] = 2, 2*x[3], 2*x[0]
    a = B0.inv()*q0
    b = B0.inv()*(q1-B1*a)
    h0 = 1 - q0.dot(a)/2
    h1 = dy[0] - q1.dot(a) + a.dot(B1*a)/2
    assert h0 == 2 and sp.expand(h1) == 0
    r = sp.Symbol("r")
    y = sp.Matrix([point[c] for c in coords]) + r*dy
    electric = q0+r*q1
    top = sp.Poly((2*r*x[2]+2*r**2*x[0]*x[3])**2/2 + electric.dot(y)**2/4
                  + 2*y[0]**2*y[3]**2, r)
    assert top.nth(0) == top.nth(1) == 0
    v2 = sp.expand(-b.dot(B0*b)/2 + top.nth(2)/d0)
    v3 = sp.expand(b.dot(B1*b)/2 + top.nth(3)/d0 - top.nth(2)*d1/d0**2)
    assert all(sp.diff(v2, x[i]) == sp.diff(v3, x[i]) == 0 for i in cyclic)
    raw_hess = sp.hessian(v2,delta)
    H = (G.inv()*raw_hess/(2*h0)).applyfunc(sp.factor)
    assert H.is_diagonal()
    spectrum = list(H.diagonal())
    expected = {0:4,2:7,6:1} if n==6 else {0:6,2:8,6:2}
    assert Counter(spectrum) == expected
    assert [i for i,e in enumerate(spectrum) if e==0] == cyclic+[n+1]

    # The geodesic acceleration at the origin gives every covariant third
    # derivative in a single scalar polynomial. dG is nonzero only in y.
    dg = []
    for j in range(n):
        column = B0[:,j]
        derivative = ((column*gD.T+gD*column.T)/(4*d0**2)
                      - gD*gD.T*gD[j]/(2*d0**3) - dB[j]/(4*d0)
                      + B0*gD[j]/(4*d0**2))
        dg.append(sp.diag(derivative,derivative))
    along = sum((M*a for M,a in zip(dg,dy)), sp.zeros(2*n))
    dnorm = sp.zeros(n,1).col_join(sp.Matrix([delta.dot(M*delta) for M in dg]))
    christoffel = G.inv()*(along*delta - dnorm/2)
    cov3 = sp.Poly(v3 - (raw_hess*delta).dot(christoffel)/2, *delta)
    # Fixed boundary ell, straight special-coordinate source y^m (or y^m1).
    # The two contributions to its finite-T quadratic equation can be
    # calculated before the change to normal coordinates.
    il = n+1
    im = n+(5 if n==6 else 6)
    pure = {a:int(j==im) for j,a in enumerate(delta)}
    raised_linear = G.inv()*raw_hess*delta
    raised_quadratic = (sp.diff(v3,delta[il])-along[il,:].dot(raised_linear))/(2*h0*G[il,il])
    assert sp.simplify(raised_quadratic.subs(pure)) == 1
    assert sp.simplify(christoffel[il].subs(pure)) == -sp.Rational(1,2)
    def component(i,j,k):
        powers = [0]*(2*n)
        for idx in (i,j,k):
            powers[idx] += 1
        norm = sp.sqrt(G[i,i]*G[j,j]*G[k,k])
        return sp.factor(cov3.coeff_monomial(tuple(powers)) *
                         sp.prod(sp.factorial(d) for d in powers)/(20*h0*norm))

    forbidden = {(0,0,0),(0,2,2),(0,6,6)}
    count = Counter()
    gammas = {}
    mixed = []
    for i,j,k in combinations_with_replacement(range(2*n),3):
        block = tuple(sorted((spectrum[i],spectrum[j],spectrum[k])))
        count[block] += 1
        value = component(i,j,k)
        if block in forbidden:
            assert value == 0, (i,j,k,value)
        if block == (0,2,6) and value != 0:
            mixed.append((i,j,k,value))
        if block == (2,2,6) and value != 0:
            f = next(a for a in (i,j,k) if spectrum[a]==6)
            slow = [a for a in (i,j,k) if spectrum[a]==2]
            gammas[f-n, slow[0]-n, slow[1]-n] = value
    assert mixed
    actual = {ijk: sp.simplify(value.subs(specialization)*sp.sqrt(2*L))
              for ijk,value in gammas.items()}
    assert {key:val for key,val in actual.items() if val!=0} == witness
    names = [a+str(c) for a in ("x_","y_") for c in coords]
    print(f"{n} moduli, V*=2, dV=0, W_hol=0, d_u W_hol=2")
    print("g diagonal:", list(g.diagonal()))
    print("H diagonal:", spectrum)
    print("flat coordinates:", [names[i] for i,h in enumerate(spectrum) if h==0])
    print("zero covariant components tested:", {b:count[b] for b in sorted(forbidden)})
    i,j,k,val = mixed[0]
    print("mixed flat/slow/fast component:", (names[i],names[j],names[k]), val)
    print("Gamma (unit axes), multiplied by sqrt(2 L):", witness)
    print("ell ODE at quadratic order in the coordinate slow saxion: force=u^2+(u^2-k^2)/2")
    print("PASS\n")


if __name__ == "__main__":
    for model in models():
        verify(*model)
