"""Purpose: independently reconstruct the two-modulus Hessian, its stability boundary,
and the exceptional cubic shapes. Run in this folder with python -I verify_p1.py.
The script reads no files. Its inputs are the cubic, special-geometry conventions,
and the printed propositions. Symbolic checks use exact real arithmetic. Numerical
checks at the end differentiate the original charge potential and approach both
signs of the binary-cubic discriminant at 90 decimal digits.
"""

import itertools

import mpmath as mp
import sympy as sp


def zero(expr):
    result = sp.factor(sp.cancel(expr))
    assert result == 0, result


def zero_matrix(matrix):
    for entry in matrix:
        zero(entry)


def check_special_geometry():
    r, z, b = sp.symbols("r z b", real=True)
    xi = sp.symbols("xi", positive=True)
    variables = [r, z]
    indices = range(2)
    at = {r: 1, z: 0}
    d = r**3 - r*z**2 + b*z**3
    metric = sp.Matrix(2, 2, lambda i, j: (
        sp.diff(d, variables[i])*sp.diff(d, variables[j])/d**2
        - sp.diff(d, variables[i], variables[j])/d)/4)
    g = metric.subs(at)
    gi = g.inv()
    assert g == sp.diag(sp.Rational(3, 4), sp.Rational(1, 2))
    tensor = {(i, j, k): sp.diff(d, variables[i], variables[j], variables[k])/8
              for i, j, k in itertools.product(indices, repeat=3)}
    connection = {(m, i, j): -sp.I*sum(
        gi[m, n]*sp.diff(metric[j, n], variables[i]).subs(at)/2 for n in indices)
        for m, i, j in itertools.product(indices, repeat=3)}
    for i, j, k, l in itertools.product(indices, repeat=4):
        k_i = (sp.I*sp.diff(d, variables[i])/(2*d)).subs(at)
        derivative = 2*k_i*tensor[j, k, l] - sum(
            connection[m, i, j]*tensor[m, k, l]
            + connection[m, i, k]*tensor[j, m, l]
            + connection[m, i, l]*tensor[j, k, m] for m in indices)
        expected = sp.I*(4-27*b**2)/8 if (i, j, k, l) == (1, 1, 1, 1) else 0
        zero(derivative-expected)
    b_root = (8*xi**2-3)/(9*xi)
    f = sp.Matrix([xi, 1])
    v = gi*f
    contraction = sp.Matrix(2, 2, lambda i, j: sum(
        tensor[i, j, k]*v[k] for k in indices)).subs(b, b_root)
    k = 3*b_root - 4*xi/3
    zero_matrix(contraction*v-k*f)
    potential = k**2/4 + (f.T*gi*f)[0]
    a = (4*xi**2-3)/(8*xi**2+3)
    zero(potential-(8*xi**2+3)**2/(36*xi**2))
    zero(k**2/(4*potential)-a**2)
    n = k**2*g/2 + 2*f*f.T + 2*contraction*gi*contraction
    zero_matrix(n-2*k*contraction-2*potential*g)
    whitener = sp.diag(2/sp.sqrt(3), sp.sqrt(2))
    real_block = whitener*(n+2*k*contraction)*whitener/potential
    zero(real_block[0, 0]-2-16*a*(1+a)/3)
    # xi>0 permits the unambiguous square-root sqrt(V)=(8xi^2+3)/(6xi).
    zero(real_block[0, 1]+8*sp.sqrt(2)*a*(6*sp.sqrt(3)*xi/(8*xi**2+3))/3)
    zero(real_block[1, 1]-2-8*a*(1+7*a)/3)
    zero((4-27*b_root**2)/potential+12*a*(1+2*a))
    zero(a.subs(xi, -3/(8*xi))+a+sp.Rational(1, 2))
    real, imag = sp.symbols("real imag", real=True)
    w = real + sp.I*imag
    radial = (3*b-4*sp.conjugate(w)/3)*w-4*sp.conjugate(w)**2/3+1
    zero(-3*sp.re(radial)-(8*real**2-9*b*real-3))
    zero(3*sp.im(radial)-imag*(8*real+9*b))
    zero((8*real**2-9*b*real-3).subs(real, -9*b/8) + 3*(4-27*b**2)/4)
    print("Cubic metric, covariant cubic derivative, critical equations, physical Hessian normalization and branch involution: exact.")


def check_stability():
    t, x, s = sp.symbols("u chi sin2theta", real=True)
    A = (t**2+2*t+3)/3
    kap2 = (t-1)**2*(9-t**2)/9
    e = (t-1)*(7*t-3)/12
    beta = 3*(1-t**2)/2
    block = sp.Matrix([[A, sp.sqrt(kap2), 0],
                       [sp.sqrt(kap2), 2+2*e+beta*x, -beta*s],
                       [0, -beta*s, 2-beta*x]])
    determinant = sp.expand(block.det()).subs(s**2, 1-x**2)
    p = (1+t)*(3-t**2)*(3*t**2+1)/2
    m = (1+t)*t*(1+t**2)*(7-3*t**2)/2
    zero(determinant-((1+x)*p+(1-x)*m)/2)
    trace = 4+2*e-kap2/A
    zero(trace-(3*(t**2-1)**2+10*(t+1)**2+8)/(2*((t+1)**2+2)))
    zero((1+t)*p.subs(t, -t)-(1-t)*p)
    zero((1+t)*m.subs(t, -t)+(1-t)*m)
    shape = 32*t**2/(27*(9-t**2))
    disc = sp.factor(4-27*shape)
    assert sp.discriminant(sp.Symbol("v")**3-sp.Symbol("v")+sp.Symbol("b"), sp.Symbol("v")) == 4-27*sp.Symbol("b")**2
    endpoints = sp.FiniteSet(0, -1, -sp.sqrt(3), sp.sqrt(3),
                             -sp.sqrt(21)/3, sp.sqrt(21)/3)
    assert sp.solveset(p*m, t, domain=sp.S.Reals) == endpoints
    print("Nondegenerate endpoint exceptions (u, b^2, P, M):")
    for value in sorted(endpoints - {-1}, key=float):
        print(" ", tuple(sp.simplify(expr.subs(t, value)) for expr in (t, shape, p, m)))
    target = [(sp.Rational(-1, 3), (sp.Rational(18, 5), sp.Rational(104, 81), sp.Rational(-200, 243), sp.Rational(-7, 32))),
              (sp.Rational(-3, 5), (sp.Rational(-54, 11), sp.Rational(-4472, 3125), sp.Rational(14504, 15625), sp.Rational(-491, 2304)))]
    minor_sum = A*(4+2*e)+(2+2*e+beta*x)*(2-beta*x)-beta**2*(1-x**2)-kap2
    reference_slopes = [sp.Rational(32, 225), sp.Rational(-9216, 98875)]
    for (a, expected), slope in zip(target, reference_slopes, strict=True):
        exact = tuple(sp.factor(v.subs(t, 1+4*a)) for v in (disc, p, m, -(p+m)/(p-m)))
        assert exact == expected
        lambda_product = sp.factor(minor_sum.subs({t: 1+4*a, x: exact[3]}))
        zero((exact[1]-exact[2])/(2*lambda_product)-slope)
        print("Exact crossing for a =", a, ":", exact)
        print("  lambda2*lambda3 =", lambda_product, ", dh/dchi =", slope)
        numeric_crossing(a, exact)


def check_double_root():
    # The ST^2 orthonormal tensor has only permutations of C_122=1.
    # Independent phases are removable at fixed moduli, as shown in RESULT.md.
    t = sp.Matrix([[0, sp.sqrt(2)], [sp.sqrt(2), 1]])
    f = sp.Matrix([1, sp.sqrt(2)])
    n = 2*sp.eye(2)+2*f*f.T+2*t*t.T
    m = 4*t
    zero_matrix((n-m)/4-2*sp.eye(2))
    h = (n+m)/4
    assert h.det() == 0 and h.trace() == 6
    d0, p0, vol = sp.symbols("q0 p0 vol", real=True, nonzero=True)
    aligned_amplitude = p0*vol+sp.I*d0
    central = d0+sp.I*p0*vol
    residual = sp.expand(sp.conjugate(central)*aligned_amplitude
                         - sp.I*sp.conjugate(aligned_amplitude)**2)
    for sign in (1, -1):
        zero(residual.subs(d0, sign*p0*vol))
    print("ST^2: orthonormal Hessian eigenvalues 0,2,2,6; axion-free D0-D6 curve at constant D is exactly critical.")


def mp_value(exact):
    return mp.mpf(str(exact.p))/int(exact.q)


def numeric_crossing(a_exact, exact):
    a = mp_value(a_exact)
    _, p, m, root = map(mp_value, exact)
    A = 2+16*a*(1+a)/3
    e = 4*a*(1+7*a)/3
    beta = -12*a*(1+2*a)
    kap = -8*mp.sqrt(2)*a*mp.sqrt((1+a)*(1-2*a))/3

    def eigenvalues(x):
        off = -beta*mp.sqrt(1-x**2)
        return mp.eigsy(mp.matrix([[A, kap, 0], [kap, 2+2*e+beta*x, off],
                                  [0, off, 2-beta*x]]), eigvals_only=True)

    eig = eigenvalues(root)
    assert abs(eig[0]) < mp.mpf("1e-85") and eig[1] > 0 and eig[2] > 0
    for power in (8, 25, 45):
        dx = mp.sign(p-m)*mp.power(10, -power)
        h = eigenvalues(root+dx)[0]
        h_linear = (p-m)*dx/(2*eig[1]*eig[2])
        c = 2*h/(mp.sqrt(1+4*h)+1)
        assert 0 < h and 0 < c < mp.mpf("0.5")
        assert eigenvalues(root-dx)[0] < 0
        assert abs(h/h_linear-1) < 100*abs(dx)
        print(f"  |delta chi|=1e-{power}: h={mp.nstr(h, 14)} c={mp.nstr(c, 14)}")


def check_direct_potential():
    # Independently differentiate V at fixed integral coordinates, keeping x and y
    # as four independent reals. This check does not use D.1's complex Hessian.
    b = -mp.mpf(2)/9
    electric = mp.matrix([-564, 1200])
    magnetic = mp.matrix([309, -450])

    def cubic(r, z):
        volume = r**3-r*z**2+b*z**3
        grad = mp.matrix([3*r**2-z**2, -2*r*z+3*b*z**2])
        hess = mp.matrix([[6*r, -2*z], [-2*z, -2*r+6*b*z]])
        return volume, grad, hess

    def potential(xr, xz, yr, yz):
        d, gradient, hess = cubic(yr, yz)
        g = (gradient*gradient.T/d**2-hess/d)/4
        coords = mp.matrix([xr+1j*yr, xz+1j*yz])
        hol, hgrad, hhess = cubic(*coords)
        central = -9+(electric.T*coords)[0]+(magnetic.T*hgrad)[0]-212*hol
        matter = electric+hhess*magnetic-212*hgrad+1j*gradient*central/(2*d)
        return mp.re((abs(central)**2+(matter.H*(g**-1)*matter)[0])/(8*d))

    point = (0, 0, 1, 0)
    value = potential(*point)
    assert abs(value-781250) < mp.mpf("1e-80")
    for i in range(4):
        assert abs(mp.diff(potential, point, [int(n == i) for n in range(4)])) < mp.mpf("1e-78")
    hess = mp.matrix(4)
    for i, j in itertools.product(range(4), repeat=2):
        orders = [int(n == i)+int(n == j) for n in range(4)]
        hess[i, j] = mp.diff(potential, point, orders)
    w = mp.diag([2/mp.sqrt(3), mp.sqrt(2)]*2)
    rot = mp.matrix([[7, 0, -24, 0], [0, 7, 0, -24],
                     [24, 0, 7, 0], [0, 24, 0, 7]])/25
    result = rot.T*w*hess*w*rot/(2*value)
    target = mp.matrix([[450, 400*mp.sqrt(6), 0, 0],
                        [400*mp.sqrt(6), 2618, 0, -576],
                        [0, 0, 1250, 0], [0, -576, 0, 1082]])/625
    error = mp.mnorm(result-target, "inf")
    assert error < mp.mpf("1e-82")
    print("Direct V test: V*=781250, normalized Hessian max row-sum residual", mp.nstr(error, 5))
    print("  h =", [mp.nstr(h, 16) for h in mp.eigsy(result, eigvals_only=True)])


if __name__ == "__main__":
    mp.mp.dps = 90
    check_special_geometry()
    check_stability()
    check_double_root()
    check_direct_potential()
