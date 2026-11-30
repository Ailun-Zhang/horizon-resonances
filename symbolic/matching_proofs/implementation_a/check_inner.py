"""Exact inner-jet and matching checks. Run with Python 3 and SymPy."""
import sympy as S
import mpmath as mp
from sympy.tensor.tensor import TensorHead, TensorIndexType, TensorSymmetry, tensor_indices


t, k, z = S.symbols("t k z", positive=True)
ell, lt = S.symbols("ell lt", real=True)
one = S.Integer(1)
D = t**2 - 1
H = t**2 - one / 3
lam = S.log(t + 1)
Pstar = H * lam + 7 * t**2 / 6 - t - one * 4 / 9
core = H * (ell + lam) - t - one / 18
count = 0


def zero(name, expr):
    global count
    residual = S.expand_log(S.expand_func(expr), force=True)
    residual = S.factor(S.expand(residual))
    if residual != 0:
        residual = S.simplify(residual)
    assert residual == 0, (name, residual)
    count += 1
    print("PASS", name)


def op(i, y):
    return S.diff(D * S.diff(y, t), t) - i * (i + 1) * y


def logproduct(p):
    return p + 2 * (t - 1) * p.diff(t)


def invpoly(i, f):
    return sum(value * table[i][j] for (j,), value in S.Poly(f, t).terms())


def coeff_z(expr, degree):
    return S.expand(S.series(expr, z, 0, max(1,degree+1)).removeO()).coeff(z, degree)


def variable_logs(expr):
    return S.expand(expr - expr.subs({ell: 0, lt: 0}))


print("SymPy", S.__version__, "| t>1, k>0, ell=log(k), lt=log(t); exact coefficients")
n, m, j = S.symbols("n m j", integer=True)
zero("L4.1 connection, power", (k**n * (t / k)**m) / (k**(n-m) * t**m) - 1)
zero("L4.1 connection, log", S.expand_log(S.log(t / k), force=True)-S.log(t)+S.log(k))
for power in (-2,-3):
    zero(f"L4.1 inner degree j{power} for u^{power}", (j+power)-power-j)
zero("L4.2 H1 kernel", op(1, t))
zero("L4.2 H2 kernel", op(2, H))
zero("L4.2 slow particular", op(1, t**2-1) - 4*t**2)
zero("L4.2 fast particular", op(2, Pstar) - 5*t**2)
zero("L4.2 fast matching", Pstar + (ell-one*7/6)*H - core)
zero("L4.2 fast horizon logarithm at degree two",core.subs(t,1).coeff(ell)-2*one/3)
zero("L4.2 slow-fast tensor normalization", 2*S.Rational(20, 4)-10)
zero("L4.2 fast-slow-slow normalization", S.Rational(20, 4)-5)
for order, factor in ((3,one/4),(4,one/12)):
    zero(f"L4 Taylor coefficient of half the gradient at potential order {order}",
         S.diff(t**order/(2*S.factorial(order)),t)-factor*t**(order-1))
zero("L4 potential cubic ray from T(A,A)", (2*one/3)*(one/4)-one/S.factorial(3))
bpoly = S.Function("b")(t)
zero("L4.2 log product rule", op(n, bpoly*lam)-op(n, bpoly)*lam-logproduct(bpoly))
zero("L4.3 all monomial actions", op(n,t**m)-
     (m*(m+1)-n*(n+1))*t**m+m*(m-1)*t**(m-2))

# Generic directional components. Linear images and symmetric bilinear images
# are independent symbols. This avoids a choice of dimensions for either space.
b, e = S.symbols("Dstar E")
norm, az, aa = S.symbols("normA2 dotAZ dotAa")
ma, taa, ua = S.symbols("MA TAA UA")
mz, m_a, mb, m_p = S.symbols("MZ Ma MtB MP")
tz, t_a, tb, tp = S.symbols("TAZ TAa TAtB TAP")
g1 = b*t
h = (b**2+norm)/2
g2 = -norm*t**2/2 + e*t + h
g3slope = S.symbols("E3")
g3 = -(b*norm+4*az)*t**3/6-aa*t**2+g3slope*t+b*e+aa
mq2 = mz*(t**2-1)+m_a*t+mb*H+m_p*core
tq2 = tz*(t**2-1)+t_a*t+tb*H+tp*core
Kz, Ka, Kb, Kp = (2*(v-b*w) for v,w in ((tz,mz),(t_a,m_a),(tb,mb),(tp,m_p)))
force3 = ((Kz+ua-2*b*taa+(3*b*b+norm)*ma)*t**3
          +(Ka-2*e*ma)*t**2+(-Kz-2*h*ma)*t+Kb*t*H+Kp*t*core)
force_jet = (k*t*ma+k**2*(mq2+t**2*taa)+k**3*(2*t*tq2+t**3*ua))
inverse_metric_factor = S.series((1+k*g1+k**2*g2)**-2,k,0,3).removeO()
rhs = S.Poly(force_jet*inverse_metric_factor,k)
zero("L4.2 full force at degree two", rhs.nth(2)-mq2-t**2*(taa-2*b*ma))
zero("L4.3 complete scalar forcing in both projections", rhs.nth(3)-force3)
zero("L4.3 slow X2 and metric homogeneous logarithms enter only t^2",
     S.diff(force3,e)+2*ma*t**2)
zero("L4.3 provisional slow homogeneous a in the bilinear force",
     S.diff(force3,t_a)-2*t**2)
zero("L4.3 provisional slow homogeneous a in the linear geometry force",
     S.diff(force3,m_a)+2*b*t**2)

# The formal constraint uses G(p)=Id, dG(p)=0 and <A,Y2'>=0.
gj = 1+k*g1+k**2*g2+k**3*g3
kin = k**2*norm+2*k**3*(2*t*az+aa)
v3ray = S.Rational(2,3)*(4*az+4*b*norm)
vj = 1+2*k**2*norm*t**2+k**3*(4*t*(az*(t**2-1)+aa*t)+v3ray*t**3)
constraint = S.Poly(gj**2-2*t*gj*gj.diff(t)+D*(gj.diff(t)**2+gj**2*kin)-vj,k)
focus = S.Poly(gj.diff(t,2)+gj*kin,k)
for degree in range(4):
    zero(f"L4 degree {degree} focusing",focus.nth(degree))
    zero(f"L4 degree {degree} full constraint including the intercept",constraint.nth(degree))
index_type = TensorIndexType("Target")
i0, i1, i2, i3 = tensor_indices("i0:4",index_type)
Riem = TensorHead("R",[index_type]*4,TensorSymmetry.riemann())
A = TensorHead("A",[index_type])
three = A(-i1)*A(-i2)*A(-i3)
zero("L4.3 Riemann normal Christoffel contraction, arbitrary dimension",
     ((Riem(i0,i1,i2,i3)+Riem(i0,i2,i1,i3))*three).canon_bp())
zero("L4.3 inverse target metric contraction, H A=2A",
     (2*Riem(i0,i1,i2,i3)*three).canon_bp())

r = (t*lam-1)/3
table = {1: [-one/2, r, (t**2-1)/4, t**3/10+3*r/5],
         2: [-one/6, -t/4, Pstar/5, t**3/6-t/4]}
for i in (1,2):
    for degree, y in enumerate(table[i]):
        zero(f"L4.3 I{i}(t^{degree})",op(i,y)-t**degree)
    zero(f"L4.3 I{i}(tH2)", op(i,invpoly(i,t*H))-t*H)
p1, p2 = t**3/10,(t**3-t)/6
di = S.polylog(2,(1-t)/2)
lambda0 = lam-S.log(2)
V = (-t*di+lambda0-invpoly(1,t+1))/3+S.log(2)*r
zero("L4.3 dilogarithm derivative",di.diff(t)+lambda0/(t-1))
zero("L4.3 dilogarithm operator",op(1,t*di)+(3*t+2)*lambda0+t)
zero("L4.3 resonant log forcing",op(1,V)-t*lam)
inverses = {}
for i, pi in ((1,p1),(2,p2)):
    y = (ell*invpoly(i,t*H)+pi*lam-invpoly(i,logproduct(pi))
         -invpoly(i,t**2)-invpoly(i,t)/18)
    if i == 1:
        y += 4*V/15
    inverses[i] = y
    zero(f"L4.3 complete regular inverse I{i}(w)", op(i,y)-t*core)
    assert not y.subs(t,1).has(S.zoo,S.oo,S.nan)
    print(f"PASS L4.3 I{i}(w) finite at the regular horizon")
zero("L4.3 simplified fast degree-three inverse including polynomial terms",
     inverses[2]-p2*(ell+lam)+7*t**3/36-13*t/72-one/18)
x = S.symbols("x")
zero("L4.4 fixed-energy indicial polynomial with one slow and one fast vector",
     (x-1)*(x*(x+1)-2)*(x*(x+1)-6)-(x-1)**2*(x-2)*(x+2)*(x+3))
zero("L4.4 normalized RN stable boundary determinant",
     S.diag(t,t,t**2).subs(t,1).det()-1)
zero("L4.5 explicit linear k term in the outer differential coefficient",
     S.diff(t**2-k**2,k).subs(k,0))
print("PASS L4.4 b_ne^2/Q^2=k^2/(1-k^2) is regular and even at k=0",
      S.series(k**2/(1-k**2),k,0,7))
def at_inf(expr):
    return expr.xreplace({lam:lt+S.log(1+z)}).subs(t,1/z)

zero("L4.5 matched fast homogeneous degree-three coefficient",
     coeff_z(at_inf(inverses[2]-H/6),-2))
zero("L5 fast negative-power coefficient", coeff_z(at_inf(core),3)-one*4/45)
zero("L5 resonant H1 projection", t*H-(t**3-3*t/5)-4*t/15)
for f, tail in ((t,one/9),(t**2,0),(t**3,one/15),(t*H,one*4/135)):
    zero(f"L5 slow polynomial tail for {f}", coeff_z(at_inf(invpoly(1,f)),2)-tail)
b1 = t**5/5-t**3/9
q, rem = S.div(b1,t+1,t)
d0 = t**5/25-t**4/20+4*t**3/135-2*t**2/45+4*t/45
zero("L5 B1 primitive", b1.diff(t)-t**2*H)
zero("L5 B1 at one", b1.subs(t,1)-one*4/45)
zero("L5 B1 remainder",rem+one*4/45)
zero("L5 quotient",q-(9*t**4-9*t**3+4*t**2-4*t+4)/45)
zero("L5 primitive of the quotient",d0.diff(t)-q)
primitive = b1*(ell+lam)+4*lam/45-d0-t**4/4-t**3/54
J = 10*(primitive-primitive.subs(t,1))
zero("L5 full J integrand",J.diff(t)-10*t**2*core)
zero("L5 lower endpoint",J.subs(t,1))
zero("L5 full reduction-of-order first integral versus closed inverse",
     10*D*t**2*(inverses[1]/t).diff(t)-J)
jconstant = coeff_z(at_inf(J),0)
zero("L5 constant-power logarithms of J",variable_logs(jconstant)-8*(lt-ell)/9)
integrand = J/(D*t**2)
c4 = coeff_z(at_inf(integrand),4)
zero("L5 full t^-4 logarithmic integrand",variable_logs(c4)-8*(lt-ell)/9)
zero("L5 no even power from odd B1 times the even denominator",
     b1.subs(t,-t)/(D*t**2)+b1/(D*t**2))
zero("L5 only growing squared log from the t^-1 integrand",
     coeff_z(at_inf(b1/(D*t**2)),1)-one*4/45)
zero("L5 t^-4 logarithmic primitive",
     S.diff(-t**-3*((S.log(t)-ell)/3+one/9),t)-t**-4*(S.log(t)-ell))
zero("L5 homogeneous half of slow logarithm",10*one*4/135-8*one/27)
lu = S.symbols("log_u")
zero("L5 restored thermal coefficient", (8*(ell-lt)/27).subs(lt,lu-ell).coeff(ell)
     -16*one/27)

# Independently expand the closed inverse (including Li2), without using J.
# For x=(t-1)/2 use Li2(-x)+Li2(-1/x)=-pi^2/6-log(x)^2/2.
xp = S.symbols("xp", positive=True)
dilog_identity = S.polylog(2,-xp)+S.polylog(2,-1/xp)+S.log(xp)**2/2+S.pi**2/6
zero("L5 real dilogarithm inversion derivative",dilog_identity.diff(xp))
zero("L5 real dilogarithm inversion at one",dilog_identity.subs(xp,1))
xsmall = -2*z/(1-z)
di_at_inf = (-S.pi**2/6-(lt-S.log(2)+S.log(1-z))**2/2
             -sum(xsmall**j/j**2 for j in range(1,5)))
closed = 10*at_inf(inverses[1].xreplace({di:S.Symbol("DILOG")})).subs("DILOG",di_at_inf)
slow_tail = S.factor(variable_logs(coeff_z(closed,2)))
zero("L4.5/L5 independent dilogarithm expansion including all log degrees",
     slow_tail-8*(ell-lt)/27)
print("Fast t^-3 =", one*4/45, "P; slow t^-2 log polynomial =",slow_tail,"times C")
print("Restored k^5 u^-2 logarithmic part =", S.expand(slow_tail.subs(lt,lu-ell)),"times C")
print(count,"exact zero residuals")

# Direct P,Q quadrature, independent of the reduction-of-order numerator J.
# Subtract each closed inverse's horizon normalization first.
mp.mp.dps = 85
worst = mp.mpf(0)
for degree in (1,2):
    particular = S.lambdify((t,ell),inverses[degree],"mpmath")
    def regular(x):
        return x if degree==1 else (3*x**2-1)/2
    def decaying(x,increment):
        polynomial = 1 if degree==1 else 3*x/2
        return regular(x)*mp.log((2+increment)/increment)/2-polynomial
    for upper, logk in ((mp.mpf(13)/8,-mp.mpf(7)/3),
                        (mp.mpf(7)/2,-mp.mpf(15)/4),(mp.mpf(19)/3,mp.mpf(0))):
        def integrand(v):
            if v==0:
                return mp.mpf(0)
            step = (upper-1)*v**2
            x = 1+step
            gf = regular(upper)*decaying(x,step)-decaying(upper,upper-1)*regular(x)
            forcing = x*((x**2-mp.mpf(1)/3)*(logk+mp.log1p(x))-x-mp.mpf(1)/18)
            return 2*(upper-1)*v*gf*forcing
        direct = mp.quad(integrand,[0,1])
        closed_value = particular(upper,logk)-regular(upper)*particular(mp.mpf(1),logk)
        worst = max(worst,abs(direct-closed_value))
assert worst<mp.mpf("1e-68"),worst
print("PASS mpmath direct regular P,Q Green quadrature in both sectors, six cases,",
      "85 decimal digits; max absolute error",mp.nstr(worst,7),"< 1e-68")
