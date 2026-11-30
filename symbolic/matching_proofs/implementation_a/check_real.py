"""Exact supporting identities for the real-degree proof and 85-digit ODE checks."""
import sympy as S
import mpmath as mp


t, u, k, L, s = S.symbols("t u k L s", positive=True)
d, rho, nu, a, b, m = S.symbols("d rho nu a b m", real=True)
n = S.symbols("n", positive=True, integer=True)
ell = S.symbols("ell", real=True)
D = t**2-1
count = 0


def zero(name, expr):
    global count
    residual = S.simplify(S.factor(expr))
    assert residual == 0, (name,residual)
    count += 1
    print("PASS",name)


def op(y):
    return (D*y.diff(t)).diff(t)-d*(d+1)*y


print("SymPy",S.__version__,"| real d>0, t>1, 0<k<=u<=1")
yy = S.Function("y")(t)
F = S.Function("F")(ell)
zero("G1 horizon monomial and 2n^2 factor",
     (op((t-1)**n)-(n*(n+1)-d*(d+1))*(t-1)**n-2*n**2*(t-1)**(n-1)).subs(t,1+s))
# Write cosh(x)=h, sinh(x)=sh, cos(theta)=v. Divide the identity by d*b^(d-2).
h,sh,v = S.symbols("h sh v",real=True)
base, bx = h+sh*v, sh+h*v
laplace_x = (d-1)*bx**2 + base**2 + h/sh*base*bx - (d+1)*base**2
laplace_theta = base*v/sh-(d-1)*(1-v**2)
zero("G1 Laplace integral ODE as a theta derivative",
     S.rem(S.expand(sh*(laplace_x-laplace_theta)),h**2-1-sh**2,h))
zero("G1 radial coordinate transform t=cosh(x)",
     S.diff(yy,t,2)*D+t*yy.diff(t)+t*yy.diff(t)-d*(d+1)*yy-op(yy))
N = S.sqrt(S.pi)*S.gamma(d+1)/(2**d*S.gamma(d+S.Rational(1,2)))
beta_integral = S.gamma(S.Rational(1,2))*S.gamma(d+S.Rational(1,2))/(2*S.gamma(d+1))
zero("G1 beta integral normalization", 2**(d+1)*beta_integral/S.pi-1/N)
zero("G1 monic Q leading coefficient", 1/N*N**2/(2*d+1)-N/(2*d+1))
p,q,f = (S.Function(name)(t) for name in ("p","q","f"))
I = S.Function("I")(t)
derI = -1/(D*p**2)
subsI = {I.diff(t,2):derI.diff(t),I.diff(t):derI}
zero("G1 Wronskian -1", (D*(p*(p*I).diff(t)-p.diff(t)*p*I)+1).subs(subsI))
zero("G1 Q solves the same homogeneous equation", (op(p*I)-I*op(p)).subs(subsI))
U,V = S.Function("U")(t),S.Function("V")(t)
green = p*U-q*V
derivatives = {U.diff(t,2):(q*f).diff(t),U.diff(t):q*f,
               V.diff(t,2):(p*f).diff(t),V.diff(t):p*f}
zero("G1 sign of P,Q Green inverse",
     (op(green)-U*op(p)+V*op(q)).subs(derivatives)+D*(p*q.diff(t)-q*p.diff(t))*f)
zero("G2 infinity monomial",
     op(t**rho)-(rho-d)*(rho+d+1)*t**rho+rho*(rho-1)*t**(rho-2))
previous = rho-2*n+2
current = rho-2*n
coef = lambda r:(r-d)*(r+d+1)
zero("G2 previous monomial feeds the next even power",previous-2-current)
zero("G2 infinity ratio tends to one",
     S.limit(previous*(previous-1)/coef(current),n,S.oo)-1)
zero("G2 decaying denominator 2n(2n+2d+1)",coef(-d-1-2*n)-2*n*(2*n+2*d+1))
zero("G2 growing denominator 2n(2n-2d-1)",coef(d-2*n)-2*n*(2*n-2*d-1))
for degree in range(1,9):
    # Recurse one step past the last nonzero coefficient to check termination.
    term = S.Integer(1)
    solution = t**degree
    for step in range(1,degree//2+2):
        power = degree-2*step
        term *= S.Integer(power+2)*(power+1)/((power-degree)*(power+degree+1))
        solution += term*t**power
    monic = S.Poly(S.legendre(degree,t),t).monic().as_expr()
    zero(f"G2 integer d={degree} finite Frobenius series vs Legendre polynomial",
         solution-monic)
log_res = S.expand(op(t**rho*S.log(t))-S.log(t)*op(t**rho))
zero("G2 logarithmic resonance coefficient",
     log_res-(2*rho+1)*t**rho+(2*rho-1)*t**(rho-2))
sigma = -d-1
zero("G2 first half-integer obstruction is 1/8",
     ((sigma+2)*(sigma+1)/(2*sigma+1)).subs(d,S.Rational(1,2))-S.Rational(1,8))
zero("G2 reduction of order on decaying branch power",
     1/(t**2*t**(-2*d-2))-t**(2*d))

for power in range(7):
    poly = sum((-1)**j*S.factorial(power)/S.factorial(power-j)
               *ell**(power-j)/(m+1)**(j+1) for j in range(power+1))
    zero(f"G3 primitive p={power}, all m != -1", (m+1)*poly+poly.diff(ell)-ell**power)
    zero(f"G3 primitive p={power}, m=-1",(ell**(power+1)/(power+1)).diff(ell)-ell**power)
j, pdeg = S.symbols("j pdeg",positive=True,integer=True)
fac = lambda j:(-1)**j*S.factorial(pdeg)/(S.factorial(pdeg-j)*(m+1)**(j+1))
zero("G3 primitive coefficient cancellation for arbitrary p and 1<=j<=p",
     S.combsimp((m+1)*fac(j)+(pdeg-j+1)*fac(j-1)))
E = lambda y:t*y.diff(t)
zero("G3 Legendre Euler operator",op(yy)-(E(E(yy))+E(yy)-d*(d+1)*yy)
     +t**-2*(E(E(yy))-E(yy)))
zero("G3 metric Euler operator",t**2*yy.diff(t,2)-E(E(yy))+E(yy))
Sh = lambda shift,fn:fn.diff(ell)+shift*fn
applied = op(t**nu*F.subs(ell,S.log(t)))
formal = t**nu*Sh(nu-d,Sh(nu+d+1,F)).subs(ell,S.log(t))-t**(nu-2)*Sh(nu,Sh(nu-1,F)).subs(ell,S.log(t))
zero("G3 forced scalar ladder on arbitrary log coefficient",applied-formal)
zero("G3 forced metric ladder on arbitrary log coefficient",
     t**2*(t**nu*F.subs(ell,S.log(t))).diff(t,2)
     -t**nu*Sh(nu,Sh(nu-1,F)).subs(ell,S.log(t)))
zero("G3 scalar connection with Euler derivatives",D*yy.diff(t)**2-(1-t**-2)*E(yy)**2)
zero("G3 normalized homogeneous inner exponent leading", d-(-d-1)-(2*d+1))
zero("G3 scalar subtraction endpoint exponent", (b-nu+d)-d-(b-nu))
zero("G3 decaying branch outer exponent", b-(-d-1-2*n)-(b+d+1+2*n))
zfun = S.Function("Z")
Z = zfun(t,L)
slope = S.symbols("slope")
zm = Z-zfun(L,L)+(t/L-1)*(slope-L*Z.diff(t).subs(t,L))
zero("G3 metric Dirichlet correction value",zm.subs(t,L))
zero("G3 metric Dirichlet correction slope",L*zm.diff(t).subs(t,L)-slope)
zero("G3 metric corrected forcing",zm.diff(t,2)-Z.diff(t,2))
e = S.symbols("e")
zero("G3 exact geometric remainder",
     1/(1+e)-(1-(-e)**n)/(1+e)-(-e)**n/(1+e))
theta0 = k*S.sqrt(1-k**2)/(1+k)**2
zero("G3 relative temperature unit", k*theta0.diff(k)/theta0-(1-2*k)/(1-k**2))
zero("G3 relative temperature unit at zero", S.limit(k*theta0.diff(k)/theta0,k,0)-1)

hs = S.Function("h")(u)
J = S.Function("J")(u)
definite = S.Function("I")(u)
den = (u**2-k**2)*hs**2
zero("G4 positive-Green derivative",
     (-hs*definite).diff(u).subs(definite.diff(u),-J/den)
     -(hs.diff(u)/hs*(-hs*definite)+J/((u**2-k**2)*hs)))
zero("G4 differentiated monic mode", (k**d*S.Function("P")(u/k)).diff(u)
     -k**(d-1)*S.Function("P")(t).diff(t).subs(t,u/k))
zero("G4 upper-interval Green numerator primitive",(s**(a+d+1)/(a+d+1)).diff(s)-s**(a+d))
zero("G4 near-horizon cancellation",(s-k)/(s**2-k**2)-1/(s+k))
zero("G4 Green weight on upper interval",s**(a+d+1)/s**(2*d+2)-s**(a-d-1))
zero("G4 power integral off equality",
     ((1-u**(a-d))/(a-d)).diff(u)+u**(a-d-1))
zero("G4 power integral at equality",(-S.log(u)).diff(u)+1/u)
zero("G4 log counterexample for a=-d-1, d=1",
     S.integrate(1/s,(s,k,u))-S.log(u)+S.log(k))
euler = lambda y:(u**2*y.diff(u)).diff(u)-d*(d+1)*y
zero("G4 exact extremal inverse off resonance",
     euler((u**a-u**d)/((a-d)*(a+d+1)))-u**a)
zero("G4 exact extremal inverse at resonance",euler(u**d*S.log(u)/(2*d+1))-u**d)
c = S.symbols("c",positive=True)
zero("G5 focusing derivative primitive", (u**(2*c-1)/(2*c-1)).diff(u)-u**(2*c-2))
zero("G5 focusing primitive integrable for c>0", (u**(2*c)/(2*c)).diff(u)-u**(2*c-1))
zero("G5 half-degree metric bound primitive", (u*(2-S.log(u))).diff(u)-(1-S.log(u)))
ga, gap, vdiff = S.symbols("g_minus_1 gprime vminus1")
zero("G5 expanded horizon constraint",
     ((1+ga)**2-2*k*(1+ga)*gap-(1+vdiff))-
     (2*ga-2*k*gap-(vdiff-ga**2+2*k*ga*gap)))
zero("G5 connection weight", u**2*(u**(c-1))**2-u**(2*c))
for name, constraints, violations in (
    ("2c<1", [c>0,2*c<1], [2*c<=c,4*c<2*c,2*c-1>=0]),
    ("2c>1", [c<1,2*c>1], [1<=c,2<2*c,2*c-1<=0]),
):
    for violation in violations:
        assert S.reduce_inequalities([*constraints,violation],c)==S.false
    print("PASS G5 algebraic exponent inequalities for",name)
zero("G5 half-degree g is O(u^c)",S.limit(u**S.Rational(1,2)*(1-S.log(u)),u,0))
zero("G5 half-degree metric products are O(k)",S.limit(k*(1-S.log(k))**2,k,0))
zero("G5 smallest-mode remainder", u**c*S.integrate(s**(c-1),(s,0,u))-u**(2*c)/c)
zero("G5 compact-coordinate z=u/g",
     (u/(1-u))/(ga/(1-u))-u/ga)
print(count,"exact zero residuals")

mp.mp.dps = 85
tol = mp.mpf("1e-68")
P = lambda d,t:mp.legenp(d,0,t,type=3)
Q = lambda d,t:mp.legenq(d,0,t,type=3).real
degrees = [mp.mpf(1)/3,mp.mpf(1)/2,mp.mpf(3)/4,mp.mpf(2),mp.mpf(5)/2,mp.sqrt(2)]
worst = {"Wronskian":mp.mpf(0),"horizon recursion":mp.mpf(0),
         "two-branch expansion":mp.mpf(0),"leading normalization":mp.mpf(0)}


def collect(tag,relerr):
    worst[tag] = max(worst[tag],abs(relerr))
    assert abs(relerr)<tol,(tag,mp.nstr(relerr,12))


def series_at_infinity(d,r,t):
    term = mp.mpf(1)
    total = term
    for i in range(1,160):
        term *= (r-2*i+2)*(r-2*i+1)/((r-2*i-d)*(r-2*i+d+1)*t**2)
        total += term
    return t**r*total


for deg in degrees:
    norm = mp.sqrt(mp.pi)*mp.gamma(deg+1)/(2**deg*mp.gamma(deg+mp.mpf("0.5")))
    big = mp.mpf("1e75")
    collect("leading normalization",norm*P(deg,big)/big**deg-1)
    for vnum in (mp.mpf(5)/4,mp.mpf(7)/2,mp.mpf(8)):
        wr = (vnum**2-1)*(P(deg,vnum)*mp.diff(lambda x:Q(deg,x),vnum)
                          -mp.diff(lambda x:P(deg,x),vnum)*Q(deg,vnum))
        collect("Wronskian",wr+1)
    delta = mp.mpf(1)/4
    term = mp.mpf(1)
    total = term
    for i in range(145):
        term *= delta*(deg*(deg+1)-i*(i+1))/(2*(i+1)**2)
        total += term
    collect("horizon recursion",total/P(deg,1+delta)-1)
    if not mp.isint(2*deg):
        response = (mp.tan(mp.pi*deg)*mp.gamma(deg+1)**2/
                    (2**(2*deg+1)*mp.gamma(deg+mp.mpf(".5"))*mp.gamma(deg+mp.mpf("1.5"))))
        for vnum in (mp.mpf(3),mp.mpf(7)/2):
            value = (series_at_infinity(deg,deg,vnum)
                     +response*series_at_infinity(deg,-deg-1,vnum))/norm
            collect("two-branch expansion",value/P(deg,vnum)-1)
for tag,err in worst.items():
    print("PASS mpmath",mp.__version__,tag,"85 decimal digits; max error",mp.nstr(err,7),
          "< 1e-68")

# For d=1, h=u and the inner J integral is elementary for every exponent.
# This tests the actual moving lower endpoint against the limiting inverse.
kn = mp.mpf("1e-35")
green_error = mp.mpf(0)
for ao in (-mp.mpf(1)/2,mp.mpf(2)/3,mp.mpf(1),mp.mpf(3)/2):
    for un in (mp.mpf(1)/3,mp.mpf(2)/3):
        def weight(sn):
            numerator = (sn**(ao+2)-kn**(ao+2))/(ao+2)
            return numerator/((sn**2-kn**2)*sn**2)
        val = -un*mp.quad(weight,[un,1])
        lim = un*mp.log(un)/3 if ao==1 else (un**ao-un)/((ao-1)*(ao+2))
        green_error = max(green_error,abs(val-lim))
assert green_error<mp.mpf("1e-50")
print("PASS positive Green compact limit at d=1, eight cases including a=d and a<0,",
      "k=1e-35; max absolute difference",mp.nstr(green_error,7),"< 1e-50")
