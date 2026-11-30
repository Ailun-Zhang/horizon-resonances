"""Exact finite-source-order Legendre and Hamilton--Jacobi checks, with no input files."""
import sympy as sp


u, k, t = sp.symbols("u k t", positive=True)
z, x, y, omega, gamma, gp, K = sp.symbols("z x y omega gamma gp K", real=True)
H = [1, t, t**2-sp.Rational(1,3)]
h2 = (3*u**2-k**2)/(3-k**2)


def legendre(c, field, radius=u, cap=k):
    return sp.diff((radius**2-cap**2)*sp.diff(field,radius),radius) - c*(c+1)*field


def moment(c, forcing):
    antiderivative = sp.integrate(H[c]*forcing,t)
    return antiderivative-antiderivative.subs(t,1)


def log_residue(c, forcing, second=None):
    """Bilinear log(k) residue, with the powers of k scaled out."""
    first_moment = moment(c,forcing)
    second_moment = first_moment if second is None else moment(c,second)
    integrand = sp.cancel(first_moment*second_moment/((t**2-1)*H[c]**2))
    # The exchange has a minus sign. The upper endpoint is 1/k.
    return sp.series(integrand,t,sp.oo,2).coeff(t,-1)


def check_quartic_channels():
    basis = [sp.Poly(sp.legendre(j,t),t).monic().as_expr() for j in range(5)]
    assert sp.expand(t**2 - basis[2] - sp.Rational(1,3)) == 0
    assert sp.expand(t*basis[2] - basis[3] - 4*t/15) == 0
    assert sp.expand(basis[2]**2 - basis[4] - 4*basis[2]/21 - sp.Rational(4,45)) == 0
    diagonal = [-2,-sp.Rational(2,9),-sp.Rational(8,225)]
    for c in range(3):
        for i in range(5):
            for j in range(i,5):
                assert log_residue(c,basis[i],basis[j]) == (diagonal[c] if i==j==c else 0)
    print("quartic exchange residues in monic Legendre basis (45 entries):", diagonal)


def logarithmic_tail(c, force):
    """Decaying coefficients of log(k), log(t) for c=0 or c=1.

    The forcing is force(t)*(log(k)+log(t+1)). After integration by
    parts the two logarithmic moments differ by the residue at t=-1.
    Here H_c=t^c. The needed power before the last integral is -2c-2.
    """
    A = moment(c,force)
    def integrate_tail(numerator):
        power = 2*c+2
        integrand = sp.cancel(numerator/((t**2-1)*H[c]**2))
        return -sp.series(integrand,t,sp.oo,power+1).coeff(t,-power)/(2*c+1)
    return integrate_tail(A), integrate_tail(A-A.subs(t,-1))


def check_response_and_matching():
    assert all(sp.simplify(legendre(i,h,t,1)) == 0 for i,h in enumerate(H))
    assert sp.expand(legendre(0,(u**2-1)/4)-u**2-(u**2-k**2)/2) == 0
    c = sp.Symbol("c", real=True)
    r_over_tan = sp.gamma(c+1)**2/(2**(2*c+1)*sp.gamma(c+sp.Rational(1,2))*sp.gamma(c+sp.Rational(3,2)))
    slopes = [sp.simplify(sp.pi*r_over_tan.subs(c,i)) for i in range(3)]
    assert slopes == [1, sp.Rational(1,3), sp.Rational(4,45)]
    fast_core = H[2]*sp.log(1+t)+7*t**2/6-t-sp.Rational(4,9)
    assert sp.simplify(legendre(2,fast_core,t,1)-5*t**2) == 0
    fast_tail = sp.series(fast_core,t,sp.oo,4).coeff(t,-3)
    assert fast_tail == sp.Rational(4,45)
    F = sp.integrate(t*H[2],t)
    F = sp.factor(F-F.subs(t,1))
    assert sp.cancel(F/(t**2-1)) == (3*t**2+1)/12
    assert sp.denom(sp.cancel(F/(t+1))).is_Integer
    assert logarithmic_tail(0,t*H[2]) == (0,0)
    log_k, log_t = logarithmic_tail(1,10*t*H[2])
    assert (log_k, log_t) == (sp.Rational(8,27),-sp.Rational(8,27))
    assert log_k-log_t == sp.Rational(16,27)
    # The P1-P1-P2 cubic fixes the fifth-order cross term independently
    # of the exchange. k=b/sqrt(1+b^2), M0/Q=sqrt(1+b^2).
    b = sp.Symbol("b", positive=True)
    vertex = 5*sp.integrate(u**2*h2,(u,k,1))
    cubic_coefficient = sp.series(sp.sqrt(1+b**2)*vertex.subs(k,b/sp.sqrt(1+b**2)),b,0,6).coeff(b,5)
    assert cubic_coefficient == -sp.Rational(4,9)
    # The homogeneous Callan--Symanzik polynomials continue to solve the
    # equation with arbitrary functions of the endpoint, including Gamma.
    ell = sp.Symbol("ell")
    P = sp.Function("g")(z)*x**2
    yhat = y+P*ell
    for n in range(1,6):
        for j in range((n-1)//2+1):
            poly = sp.Function("a")(z)*x**(n-1-2*j)*yhat**j
            residual = x*sp.diff(poly,x)+(2*y+P)*sp.diff(poly,y)-sp.diff(poly,ell)-(n-1)*poly
            assert sp.expand(residual) == 0
    print("R'(0,1,2):", slopes, "  fast inner tail:", fast_tail)
    print("flat mixed moment / (t^2-1):", sp.cancel(F/(t**2-1)))
    print("outer slow logarithmic tail multiplying Gamma_A^* P:", log_k-log_t)
    print("quintic-temperature mixed cubic coefficient / Q:", cubic_coefficient)


def check_rotating_model():
    X = sp.cos(omega*z)*x+sp.sin(omega*z)*y
    Y = -sp.sin(omega*z)*x+sp.cos(omega*z)*y
    potential = 1+2*X**2+6*Y**2+10*(gamma+gp*z)*X**2*Y
    coords = (z,x,y)
    axis = {x:0,y:0}
    assert all(sp.diff(potential,i).subs(axis)==0 for i in coords)
    spec = sp.hessian(potential,coords).subs(axis)/2
    lam = sp.Symbol("h")
    assert [sp.trigsimp(a) for a in spec.charpoly(lam).all_coeffs()] == [1,-8,12,0]
    base = {**axis,z:0}
    assert sp.diff(potential,z,x,y).subs(base) == -8*omega
    assert sp.diff(potential,z,x,2).subs(base) == sp.diff(potential,z,y,2).subs(base) == 0
    assert sp.diff(potential,x,2,y).subs(base) == 20*gamma
    # The rotating mass matrix actively sources a flat displacement for ab!=0.
    mixed_inverse = (u**3+k**2*u-1-k**2)/(4*(3-k**2))
    assert mixed_inverse.subs(u,1) == 0
    assert sp.cancel(legendre(0,mixed_inverse)-u*h2) == 0
    horizon = -4*omega*mixed_inverse.subs(u,k)
    assert sp.series(horizon,k,0,4).removeO().expand() == omega/3 + 4*omega*k**2/9-2*omega*k**3/3
    # For normal source (a,b) the quadratic forcings are proportional to
    # t^2 in c=2 and t*H2 in c=0,1. The last two have weight three.
    r2 = log_residue(2,t**2)
    r0 = log_residue(0,t*H[2])
    r1 = log_residue(1,t*H[2])
    assert 25*r2/2 == -sp.Rational(4,9) and r0 == 0
    print("exchange residues (c=2 SS, c=0 SF, c=1 SF):", [r2,r0,r1])
    print("rotating model, [a^4] log coefficient / Q:", 25*r2*gamma**2/2)
    print("flat horizon minus extremal endpoint per omega*a*b:", sp.factor((horizon-omega/3)/omega))
    # With omega=0 the flat boundary momentum at order a^4 is the integral
    # of 5 g' x^2 y, y=5 g L2^-1 u^2. This checks the dp flux explicitly.
    flat_flux = 25*gp*gamma*r2
    assert flat_flux == sp.diff(-4*(gamma+gp*z)**2/9,z).subs(z,0)
    print("flat scalar work per Q*a^4 dz, varying Gamma:", flat_flux)


def check_variable_spectrum():
    # Add 2 K z x^2 to v at z=0. The new forcing is K u^2 for a unit
    # slow source. A constant flat source also forces 2 K z a u in c=1.
    flat_inverse = (u**2-1)/6 + k**2*sp.log((u+k)/(1+k))/3
    assert flat_inverse.subs(u,1) == 0 and sp.simplify(legendre(0,flat_inverse)-u**2) == 0
    flat_exchange = K**2*log_residue(0,t**2)/2
    detuning = (2*K)**2*log_residue(1,t)/2
    assert flat_exchange == -K**2/9 and detuning == -4*K**2/9
    print("non-isospectral control per Q: a^4 k^5 log(k):", flat_exchange)
    print("non-isospectral control per Q: z^2 a^2 k^3 log(k):", detuning)


if __name__ == "__main__":
    check_quartic_channels()
    check_response_and_matching()
    check_rotating_model()
    check_variable_spectrum()
    print("PASS")
