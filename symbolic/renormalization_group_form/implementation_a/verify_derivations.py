"""Algebra and high-precision spot checks; Python 3 + sympy/mpmath.

Run from any directory. Output goes to stdout. All real Legendre functions are on
t >= 1. Calculations are dimensionless with Q=1. No repository files are read.
"""
import mpmath as mp
import sympy as sp


def equal(label, got, want):
    error = sp.simplify(got - want)
    if error != 0:
        raise AssertionError((label, got, want, error))
    print(f"{label}: {sp.factor(want)}")


def coefficient(expr, var, n):
    return sp.expand(sp.series(expr, var, 0, n + 1).removeO()).coeff(var, n)


def exact():
    k, u, t = sp.symbols("k u t", positive=True)
    h2 = (3*u**2 - k**2)/(3-k**2)
    moment = sp.integrate(u**2*h2, (u,k,1))
    equal("App. B.8 moment", moment, (sp.Rational(3,5)-k**2/3-4*k**5/15)/(3-k**2))
    equal("App. B.8 coefficient at fixed k", coefficient(5*moment/sp.sqrt(1-k**2),k,5), -sp.Rational(4,9))
    # Independently invert theta(k) by forward substitution, not Lagrange inversion.
    th = sp.Symbol("th")
    theta_poly = sp.series(k*sp.sqrt(1-k**2)/(1+k)**2,k,0,6).removeO()
    guess = th
    for n in range(2,6):
        # Truncated polynomial composition uses a convolution to avoid high degrees.
        outer = sp.Poly(theta_poly, k)
        max_order = n+1
        composed = 0
        for term in outer.all_coeffs():
            composed = sp.rem(sp.expand(composed*guess+term), th**max_order, th)
        guess -= composed.coeff(th,n)*th**n
    print("App. B.8 inverse RN temperature:", guess)

    def to_fifth(expr):
        polynomial = sp.Poly(sp.series(expr,k,0,6).removeO(), k)
        result = 0
        for term in polynomial.all_coeffs():
            result = sp.rem(sp.expand(result*guess+term), th**6, th)
        return result.coeff(th,5)

    equal("App. B.8 pure fast at fixed T",to_fifth(sp.sqrt(1-k**2)/(1-k**2/3)),-sp.Rational(100,9))
    equal("App. B.8 cubic vertex at fixed T",to_fifth(5*moment/sp.sqrt(1-k**2)),sp.Rational(464,27))
    ell = sp.Symbol("ell")
    fast = (t**2-sp.Rational(1,3))*(ell+sp.log(t+1))-t-sp.Rational(1,18)
    equal("App. B.8 regular fast forcing",sp.diff((t**2-1)*sp.diff(fast,t),t)-6*fast,5*t**2)
    v = sp.Symbol("v", positive=True)
    equal("App. B.8 fast tail",coefficient((v**-2-sp.Rational(1,3))*sp.log(1+v),v,3),sp.Rational(4,45))
    primitive = sp.integrate(t**2*(t**2-sp.Rational(1,3)),t)
    equal("App. B.8 primitive values at opposite endpoints",primitive.subs(t,1)-primitive.subs(t,-1),sp.Rational(8,45))
    eps, eta, gamma, a3 = sp.symbols("eps eta gamma a3")
    base = -4*gamma**2/9
    equal("App. B.8 mixed residue",(base*(eps-gamma*eps*eta)**4).expand().coeff(eps,4).coeff(eta),16*gamma**3/9)
    equal("App. B.8 sixth residue",(base*(eps+a3*eps**3)**4).expand().coeff(eps,6),-16*gamma**2*a3/9)
    # The curvature of the target begins at second order in a Riemann normal chart.
    s, log_s = sp.symbols("s L")
    a, x2, x30, x31, y20, p = sp.symbols("a x2 x30 x31 y20 p")
    x = a*s+x2*s**2+(x30+x31*log_s)*s**3
    y = (y20+p*log_s)*s**2
    ds = lambda f: sp.diff(f,s)+sp.diff(f,log_s)/s
    jets = 2*x**2+6*y**2+10*gamma*x**2*y
    get = lambda f,n,j: sp.expand(f).coeff(s,n).coeff(log_s,j)
    equal("App. A.4 potential cubic-power simple log",get(jets,3,1),0)
    equal("App. A.4 potential fourth-power squared log",get(jets,4,2),6*p**2)
    kinetic = ds(x)**2+ds(y)**2
    equal("App. A.4 focusing source squared log",get(kinetic,2,2),4*p**2)
    r42 = -get(kinetic,2,2)/12
    equal("App. A.4 normalized electric squared log",get(jets,4,2)-2*r42,20*p**2/3)


def alpha(c):
    return 2**c*mp.gamma(c+mp.mpf(".5"))/(mp.sqrt(mp.pi)*mp.gamma(c+1))


def response(c):
    return mp.gamma(-c-mp.mpf(".5"))*mp.gamma(c+1)/(2**(2*c+1)*mp.gamma(-c)*mp.gamma(c+mp.mpf(".5")))


def legendre(c,t):
    return mp.legenp(c,0,t)


def slope(c,t):
    if t == 1:
        return c*(c+1)/2
    # This hypergeometric derivative stays regular when quadrature approaches t=1.
    return c*(c+1)/2*mp.hyp2f1(1-c,c+2,2,(1-t)/2)


def near(label, observed, expected, tol):
    diff = abs(observed-expected)
    print(f"{label}: {mp.nstr(observed,20)}   abs.error={mp.nstr(diff,4)}   bound={tol}")
    if not diff < mp.mpf(tol):
        raise AssertionError((label, mp.nstr(expected,25), diff))


def legendre_checks():
    mp.mp.dps = 95
    print("App. G.3 Legendre tests, decimal working precision",mp.mp.dps)
    for value in (".2",".37",".7"):
        c, t = mp.mpf(value),mp.mpf("1e12")
        p = legendre(c,t)/alpha(c)
        a = c*(c-1)/(2-4*c)
        measured = (p-t**c*(1+a/t**2))*t**(c+1)
        near(f"c={value} decaying/growing",measured,response(c),"1e-17")
        near(f"c={value} horizon normalization",t**c/legendre(c,t),1/alpha(c),"1e-15")
        t = mp.mpf("4.125")
        p, dp = legendre(c,t),slope(c,t)
        ddp = (c*(c+1)*p-2*t*dp)/(t**2-1)
        w, dw = c*p-t*dp,(c-1)*dp-t*ddp
        rhs = 2*p*dp-(t**2-1)*(p*dw-w*dp)
        lhs = c*(c+1)+2*mp.quad(lambda v:slope(c,v)**2,[1,2,t])
        near(f"c={value} focusing identity residual",lhs-rhs,0,"1e-85")

    c = mp.mpf(".5")
    def sub(t):
        return (legendre(c,t)/alpha(c)-t**c)*t**(c+1)
    t1, t2 = mp.mpf("1e10"),mp.mpf("1e18")
    near("half-integer logarithmic tail",(sub(t2)-sub(t1))/mp.log(t2/t1),mp.mpf(1)/8,"1e-19")


def cubic_check():
    # w=1+c phi^2/2+b phi^3/3, b=1. Differentiate the fixed-T action in b.
    # Compute the full integral on the RN throat, without fitting a coefficient.
    # The subtraction is O(k^(1+2c)), so retain 95 digits.
    mp.mp.dps = 95
    c = mp.mpf(".25")
    nu = 1+2*c
    v3half = (1+3*c)/3
    target = nu*response(c)/c
    print("App. G.3 independent cubic coefficient from radial action, c=1/4, b=Q=1")
    print("A prediction:",mp.nstr(target,24))
    errors = []
    for power in (8,16,24,32):
        k = mp.mpf(10)**(-power)
        norm = legendre(c,1/k)
        length = -mp.log(k)
        def integrand(s):
            u = mp.exp(-s)
            return u*(legendre(c,u/k)/norm)**3
        intervals = [0,length/3,2*length/3,length-mp.log(2),length]
        f3 = v3half*mp.quad(integrand,intervals)/mp.sqrt(1-k*k)
        theta = k*mp.sqrt(1-k*k)/(1+k)**2
        measured = (f3-mp.mpf(1)/3)/theta**nu
        errors.append(abs(measured-target))
        print(f"k=1e-{power} cubic physical coefficient: {mp.nstr(measured,22)}"
              f"   asymptotic error={mp.nstr(errors[-1],6)}")
    # The next power relative to the leading one is k^c. Eight decades
    # reduce this error by a factor of 100 for c=1/4.
    for prev, curr in zip(errors,errors[1:]):
        near("eight-decade error ratio",curr/prev,mp.mpf(".01"),".001")
    near("finest-window coefficient",measured,target,"1e-7")


if __name__ == "__main__":
    exact()
    legendre_checks()
    cubic_check()
    print("All assertions passed.")
