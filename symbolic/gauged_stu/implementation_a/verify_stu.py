"""Exact checks for the spherical, two-derivative gauged STU calculation.

Run with python -B verify_stu.py. All sample lengths are in units R_h=1.
The order of the Cartan gauge fields is (4,1,2,3). exp(phi_i)>0.
"""
from itertools import combinations, product

import sympy as sp


I3 = sp.eye(3)
bits = (0, 3, 5, 6)  # 000,011,101,110
sign = (-1, 1, 1, 1)
weights = sp.Matrix([[1 - 2 * ((b >> j) & 1) for j in (2, 1, 0)] for b in bits])
u = sp.symbols("u1:4", positive=True)  # exp(phi_i)
chi = sp.symbols("x1:4", real=True)
zero_axions = dict.fromkeys(chi, 0)
origin = {**dict.fromkeys(u, 1), **zero_axions}
t = sp.symbols("t", positive=True)  # g^2 R_h^2
q = sp.symbols("Q4 Q1 Q2 Q3", real=True)
p = sp.symbols("P4 P1 P2 P3", real=True)


def zero(expr):
    entries = list(expr) if isinstance(expr, sp.MatrixBase) else [expr]
    for entry in entries:
        residual = sp.factor(entry)
        assert residual == 0, residual


def matrices():
    factors = [sp.Matrix([[y, y*x], [y*x, 1/y+y*x*x]]) for y, x in zip(u, chi)]
    tensor = sp.kronecker_product(*factors)
    embedding = sp.zeros(8)
    for i, (b, s) in enumerate(zip(bits, sign)):
        embedding[b, i] = s
        embedding[7-b, i+4] = -s
    return factors, embedding.T * tensor * embedding


factors, charge_matrix = matrices()
charges = sp.Matrix(q + p)
U = -t * sum(sp.trace(f) for f in factors)  # R_h=1


def dfield(expr, i):
    return u[i]*sp.diff(expr, u[i]) if i < 3 else sp.diff(expr, chi[i-3])


def christ(i, j, k):
    """Connection Gamma^k_ij for h=dphi^2+exp(2phi)dchi^2."""
    if i == j and i >= 3 and k == i-3:
        return -u[k]**2
    if k >= 3 and {i, j} == {k-3, k}:
        return 1
    return 0


def hess(expr, i, j):
    correction = sum(christ(i, j, k)*dfield(expr, k) for k in range(6))
    return dfield(dfield(expr, j), i) - correction


def mixed_frame_check():
    # Castro--Verheijden (2.19), (B.1)--(B.3), before undualizing fields 2,3.
    x1, x2, x3 = chi
    y1, y2, y3 = u
    B = sp.Matrix([[1,x3,x2,-x2*x3], [0,1,0,-x2], [0,0,1,-x3], [0,0,0,1]])
    D = sp.diag(y2*y3/y1, y2/(y1*y3), y3/(y1*y2), 1/(y1*y2*y3))
    K = B.T*D*B
    Ki = B.inv()*D.inv()*B.inv().T
    zero(K*Ki-sp.eye(4))
    theta = -x1*sp.eye(4)[:, ::-1]
    qm = sp.Matrix([q[1], p[2], p[3], q[0]]).jacobian(charges)
    pm = sp.Matrix([p[1], -q[2], -q[3], p[0]]).jacobian(charges)
    shift = qm-theta*pm
    zero(pm.T*K*pm + shift.T*Ki*shift - charge_matrix)
    eps = sp.Matrix([[0,1],[-1,0]])
    for f in factors:
        zero(f.det()-1)
        zero(f*eps*f-eps)
    zero(charge_matrix[:4,:4].subs(zero_axions) -
         sp.diag(*(sp.prod(y**a for y, a in zip(u, row)) for row in weights.tolist())))
    # Simultaneous axion reversal flips only electric-magnetic cross terms.
    parity = sp.diag(1,1,1,1,-1,-1,-1,-1)
    zero(charge_matrix.xreplace({x:-x for x in chi})-parity*charge_matrix*parity)
    print("All 64 entries of the dyonic charge quadratic form equal the published mixed-frame Routhian.")


def horizon_and_exterior():
    v1, v2, U0, V0 = sp.symbols("v1 v2 U0 V0", nonzero=True)
    reduced = -2*v2+2*v1-v1*v2*U0-2*v1*V0/v2
    sol = {V0:v2-U0*v2**2/2, v1:v2/(1-U0*v2)}
    for v in (v1,v2):
        zero(sp.diff(reduced,v).subs(sol))
    zero(sp.diff(reduced,U0)+v1*v2)
    zero(sp.diff(reduced,V0)+2*v1/v2)

    # Independent Ricci calculation for diag(-F,1/F,R^2,R^2 sin^2 theta).
    time, r, angle, az = sp.symbols("time r theta az")
    F, R = sp.Function("F")(r), sp.Function("R")(r)
    coords = (time,r,angle,az)
    metric = sp.diag(-F,1/F,R**2,R**2*sp.sin(angle)**2)
    inv = metric.inv()
    conn = [[[inv[k,k]*(sp.diff(metric[k,j],coords[i])+sp.diff(metric[k,i],coords[j])
                         -sp.diff(metric[i,j],coords[k]))/2
              for j in range(4)] for i in range(4)] for k in range(4)]
    ric = []
    for i in range(3):
        val = sum(sp.diff(conn[k][i][i],coords[k])-sp.diff(conn[k][i][k],coords[i])
                  + sum(conn[k][i][i]*conn[l][k][l]-conn[l][i][k]*conn[k][i][l]
                        for l in range(4)) for k in range(4))
        ric.append(sp.trigsimp(val*inv[i,i]))
    zero(ric[0]+sp.diff(R**2*sp.diff(F,r),r)/(2*R**2))
    zero(ric[1]-ric[0]+2*F*sp.diff(R,r,2)/R)
    zero(ric[2]-(1-sp.diff(F*R*sp.diff(R,r),r))/R**2)
    zero(sp.diff(F*R**2,r,2) - (2-2*R**2*(ric[0]+ric[2])))

    # For arbitrary independent harmonic shifts, use s_I=r+h_I, s'_I=1.
    s = sp.symbols("s0:4", positive=True)
    mu, g2, h = sp.symbols("mu g2 h")
    P = sp.prod(s)
    pairs = list(combinations(range(4),2))
    deriv = lambda expr: sum(sp.diff(expr,x) for x in s)
    zero(sp.diff((r*r-mu*r)/(r+h),r) - (1-h*(h+mu)/(r+h)**2))
    zero(deriv(deriv(P))-2*sum(s[i]*s[j] for i,j in pairs))
    n = sp.Matrix([1/x for x in s])
    # R''/R and |phi'|^2/4, including arbitrary unequal charges.
    zero(sum(n)**2/16 - n.dot(n)/4 + (weights.T*n).dot(weights.T*n)/16)
    for i in range(4):
        zero(deriv(P/s[i])-sum(P/(s[i]*s[j]) for j in range(4) if j != i))
    # Angle and scalar equations: derivative of Delta/s_I, split into g^0 and g^2.
    zq = sp.symbols("z0:4")  # Q_I^2/s_I^2
    ders = sp.Matrix([1-zq[i]+g2*deriv(P/s[i]) for i in range(4)])
    Ur2 = -g2*sum(P/(s[i]*s[j]) for i,j in pairs)
    zero(sum(ders)/4 - (1-sum(zq)/4-Ur2/2))
    for k in range(3):
        dUr2 = -g2*sum((weights[i,k]+weights[j,k])*P/(2*s[i]*s[j]) for i,j in pairs)
        zero(-(weights.T*ders)[k]/2-sum(weights[i,k]*zq[i] for i in range(4))/2-dUr2)
    # Maxwell flux is constant for E_I=Q_I/s_I^2 and K_I=s_I^2/R^2.
    zero(sp.diff((r+h)**2*q[0]/(r+h)**2,r))
    # Double root and physical charge on the exterior reconstructed from s_I(r_h).
    r0, H = sp.symbols("r0 H")
    horizon_eq = r0**2+g2*P*H*r0-g2*P
    mu0 = 2*r0+g2*P*H
    zero(r0**2-mu0*r0+g2*P+horizon_eq)
    zero(2*r0-mu0+g2*P*H)
    for x in s:
        zero((x-r0)*(x-r0+mu0) - (x**2+g2*P*(x*H-1)) + horizon_eq)
    print("Entropy equations, Ricci components, four arbitrary-charge exterior, and double-root construction passed.")


def electric_blocks():
    cs = sp.Matrix([(v+1/v)/2 for v in u])
    ss = sp.Matrix([(v-1/v)/2 for v in u])
    C = sum(cs)
    D = 1+2*t*C
    d = sp.Matrix([(1+t*sum(v**a for v,a in zip(u,row)))/4 for row in weights.tolist()])
    zero(sum(d)-(1+t*C))
    zero(weights.T*d-t*ss)
    zero(weights.T*weights-4*I3)
    for i,j in combinations(range(3),2):
        zero(weights[:,i].multiply_elementwise(weights[:,j])-weights[:,3-i-j])
    Md = 2*(weights.T*sp.diag(*d)*weights-t*sp.diag(*cs))/D
    for i in range(3):
        zero(D*Md[i,i]/2-1-t*(C-cs[i]))
        zero(D*(2-Md[i,i])/2-t*(C+cs[i]))
        for j in range(i):
            zero(D*Md[i,j]/2-t*ss[3-i-j])
    for ci,si,yi in zip(cs,ss,u):
        zero(ci+si-yi)
        zero(ci-si-1/yi)

    # Full covariant Hessian of V for arbitrary electric charges and dilatons.
    Ve = (sp.Matrix(q).T*charge_matrix[:4,:4]*sp.Matrix(q))[0]/4
    dressed = {b:sign[k]*q[k]*sp.prod(v**(sp.Rational(a,2)) for v,a in zip(u,weights.row(k)))
               for k,b in enumerate(bits)}
    for i,j in product(range(3),repeat=2):
        zero(hess(Ve,i,j+3).subs(zero_axions))
        ax = hess(Ve,i+3,j+3).subs(zero_axions)/(u[i]*u[j])
        expected = sum(val*dressed[b ^ (4 >> i) ^ (4 >> j)] for b,val in dressed.items())/4
        zero(ax-expected)
        de = sum(dressed[b]**2*weights[k,i]*weights[k,j] for k,b in enumerate(bits))/4
        zero(hess(Ve,i,j).subs(zero_axions)-de)
    for i,j in product(range(6),repeat=2):
        term = -t*factors[i%3].trace()*(1 if i<3 else u[i-3]**2) if i==j else 0
        zero(hess(U,i,j)-term)

    # Exact spectra of anisotropic and equal-magnitude electric examples.
    sample = {u[0]:2,u[1]:1,u[2]:1,t:sp.Rational(1,16),**zero_axions}
    Qsq = [sp.factor(4*d[k]/sp.prod(v**a for v,a in zip(u,weights.row(k)))) for k in range(4)]
    zero(sp.Matrix(Qsq).subs(sample)-sp.Matrix([sp.Rational(5,8)]*2+[sp.Rational(37,16)]*2))
    sample.update({v:sp.sqrt(z.subs(sample)) for v,z in zip(q,Qsq)})
    A = sp.Matrix(3,3,lambda i,j: (hess(2*Ve+U,i+3,j+3)/(D*u[i]*u[j])).subs(sample))
    ev = {sp.Rational(8,5):1,sp.Rational(14,9):1,sp.Rational(76,45):1}
    assert Md.subs(sample).eigenvals()==ev and A.eigenvals()==ev
    # Nonconstant-scalar analytic exterior is a check of the mixed JT terms.
    # Only phi_1 varies. R/R_h=1+b*z+b2*z^2, phi_1=log(2)+v*z+B2*z^2.
    b, b2 = 3*sp.sqrt(2)/4, -sp.Rational(1,16)
    v, B2 = -1/sp.sqrt(2), sp.Rational(3,4)
    Lsq=(1/D).subs(sample)
    def jet(expr,n):
        for _ in range(n):
            expr=dfield(expr,0)
        return expr.subs(sample)
    hu, hv = jet(U,2), jet(2*Ve,2)
    gu = jet(U,1)
    d3 = -Lsq*(gu*v + 2*b*jet(U,0))/3
    zero(d3-Lsq*sample[t]*3*sp.sqrt(2))
    zero((2-Lsq*(hu+hv))*v-4*Lsq*b*gu)
    zero((6-Lsq*(hu+hv))*B2 + 3*d3*v -
         Lsq*(jet(U+2*Ve,3)*v*v/2 +2*b*(hu-hv)*v +(4*b2-2*b*b)*gu))
    print("General electric charge inverse, positivity identities and both arbitrary-charge scalar blocks passed.")
    print("Unequal positive electric charges Q^2 =", [v.subs(sample) for v in Qsq], "; eigenvalues per block =",ev)
    return Ve


def dyonic_and_bound(Ve):
    # Check the factors which enter the all-dyonic geodesic inequality.
    a,b = sp.symbols("a b",real=True)
    gen = sp.Matrix([[a,b],[b,-a]])
    zero(gen**2-(a*a+b*b)*sp.eye(2))
    for y,x,M in zip(u,chi,factors):
        velocity = a*y*sp.diff(M,y)+b*sp.diff(M,x)
        zero(sp.trace((M.inv()*velocity)**2)/2 - (a*a+y*y*b*b))
        # Hyperbolic geodesic accelerations in (phi,chi) give M''=M'M^{-1}M'.
        accel = (a*y*sp.diff(velocity,y)+b*sp.diff(velocity,x)
                 +y*y*b*b*y*sp.diff(M,y)-2*a*b*sp.diff(M,x))
        zero(accel-velocity*M.inv()*velocity)
        zero(y*sp.diff(y*sp.diff(M,y),y)+y*sp.diff(M,y)+sp.diff(M,x,2)/y**2-2*M)
    speeds=sp.symbols("speed1:4", nonnegative=True)
    zero(3*sum(v*v for v in speeds)-sum(speeds)**2 -
         sum((speeds[i]-speeds[j])**2 for i,j in combinations(range(3),2)))
    x = sp.symbols("x",positive=True)
    zero(6-6*(1+x)/(1+2*x)-6*x/(1+2*x))
    zero(12-(12*(1+x)-4*x)/(1+2*x)-16*x/(1+2*x))

    # App. D.3 sign and frame control for Q_1=P^1=1.
    cp = sp.Matrix([0,1,0,0,0,1,0,0])
    Vp = (cp.T*charge_matrix*cp)[0]/4
    y1,y2,y3 = u
    x1,x2,x3 = chi
    E2 = y2*y3/y1+y1/(y2*y3)+x3**2*y1*y3/y2+x2**2*y1*y2/y3+(x1-x2*x3)**2*y1*y2*y3
    zero(4*Vp-E2)
    # Q_d^2=2(1+3t) when R_h=1. The total gradient vanishes.
    W = 4*(1+3*t)*Vp+U
    for i in range(6):
        zero(dfield(W,i).subs(origin))
    H = sp.Matrix(6,6,lambda i,j: hess(W,i,j).subs(origin)/(1+6*t))
    test_t = {t:sp.Rational(1,16)}
    eig = {sp.Rational(-1,11):2,sp.Rational(18,11):3,sp.Rational(56,11):1}
    assert H.subs(test_t).eigenvals()==eig
    natural = {q[0]:-sp.sqrt(1+3*t), **{qi:sp.sqrt(1+3*t) for qi in q[1:]}}
    He = sp.Matrix(6,6,lambda i,j: hess(2*Ve+U,i,j).subs(origin).subs(natural)/(1+6*t))
    assert He.subs(test_t).eigenvals()==eig
    for i,j in product(range(3,6),repeat=2):
        contraction=0
        for k,w in enumerate((-1,1,1)):
            # At a critical point the derivative of the connection times grad W is zero.
            val = dfield(dfield(dfield(W,k),i),j)
            for m in range(6):
                val -= (christ(k,i,m)*hess(W,m,j) + christ(k,j,m)*hess(W,i,m)
                        + christ(i,j,m)*hess(W,k,m))
            contraction += w*val.subs(origin)
        zero(contraction)
    print("Full dyonic metric/Hessian bound and App. D.3 potential and projected cubic passed.")
    print("Equal-magnitude sign-flipped electric and one-field dyonic spectra =",eig)

    # Rotate the unequal-charge solution. The first hyperbolic plane has a nonzero axion.
    rot = sp.Matrix([[3,-4],[4,3]])/5
    zero(rot.T*rot-sp.eye(2))
    Mnew = rot*sp.diag(2,sp.Rational(1,2))*rot.T
    zero(Mnew-factors[0].subs({u[0]:sp.Rational(26,25),chi[0]:sp.Rational(9,13)}))
    qa,qb=sp.symbols("qa qb")
    electric=sp.Matrix([qa,qa,qb,qb])
    embed=sp.zeros(8)
    for i,(vertex,s) in enumerate(zip(bits,sign)):
        embed[vertex,i],embed[7-vertex,4+i]=s,-s
    rot2=sp.Matrix([[4,-3],[3,4]])/5
    zero(rot2.T*rot2-sp.eye(2))
    rot8=sp.kronecker_product(rot,rot2,sp.eye(2))
    cnew=embed.T*rot8*embed*electric.col_join(sp.zeros(4,1))
    swapped=sp.Matrix([qb,qb,qa,qa])
    zero(cnew-(12*(electric-swapped)/25).col_join((16*electric+9*swapped)/25))
    Mphys=sp.Matrix(charge_matrix.subs({u[0]:2,u[1]:1,u[2]:1,**zero_axions}))
    pnew={u[0]:sp.Rational(26,25),u[1]:1,u[2]:1,**zero_axions,chi[0]:sp.Rational(9,13)}
    transport=embed.T*rot8*embed
    zero(transport.T*charge_matrix.subs(pnew)*transport-Mphys)
    print("Regular rotated example has eight nonzero charges and chi_1=9/13; charge matrix conjugacy passed.")


def radial_expansion():
    z,b,b2,gu,gv,hu,hv,tu,tv,v = sp.symbols("z b b2 gu gv hu hv tu tv v")
    # One covector component; hu,hv act on v and tu,tv on (v,v).
    radius=1+b*z+b2*z**2
    source=radius**2*(gu+hu*z+tu*z**2/2)+(gv+hv*z+tv*z**2/2)/radius**2
    coeff=sp.series(source.subs(gv,-gu),z,0,3).removeO().expand()
    zero(coeff.coeff(z,1)-hu-hv-4*b*gu)
    zero(coeff.coeff(z,2)-(tu+tv)/2-2*b*(hu-hv)-(4*b2-2*b**2)*gu)
    d3=sp.symbols("d3")
    zero(sp.diff((z**2+d3*z**3)*v,z).expand().coeff(z,2)-3*d3*v)
    zero(sp.diff(z**2*sp.diff(z**2*sp.log(z),z),z)-6*z**2*sp.log(z)-5*z**2)
    # Focused area response for a linear scalar slope in the h metric.
    speed2=sp.symbols("speed2")
    zero((sp.diff(radius,z,2)+radius*speed2/4).subs({z:0,b2:-speed2/8}))
    # General RN exterior linear equation for the rescaled dilaton y=R*psi.
    R,M,V,g2 = sp.symbols("R M V g2", positive=True)
    y = sp.Function("y")(R)
    F=1-2*M/R+V/R**2+g2*R**2
    lhs=sp.diff(R**2*F*sp.diff(y/R,R),R)-(2*V/R**2-2*g2*R**2)*y/R
    zero(lhs/R-(sp.diff(F*sp.diff(y,R),R)-2*M*y/R**3))
    x = sp.symbols("x",positive=True)
    yx = sp.Function("yx")(x)
    P = g2+x*x-2*M*x**3+V*x**4
    zero(-x*x*sp.diff(F.subs(R,1/x)*(-x*x*sp.diff(yx,x)),x)/x**2 -sp.diff(P*sp.diff(yx,x),x))
    rr=1+z
    zero((rr**2*F).subs({R:rr,V:1+3*g2,M:1+2*g2})-
         z**2*(1+6*g2+4*g2*z+g2*z*z))
    f=sp.log(2)+sp.log(1+z/sp.sqrt(2))-sp.log(1+sp.sqrt(2)*z)
    zero(f.diff(z).subs(z,0)+1/sp.sqrt(2))
    zero(f.diff(z,2).subs(z,0)/2-sp.Rational(3,4))
    # Independently extract the endpoint residue of the paper's fixed-throat inverse.
    k = sp.symbols("k", positive=True)
    poly = sp.Rational(2,15)*(3*z**2-k**2)
    reg = -k*(z-1)*(6*k**2+k*z+k+18*z)/(15*(k**2-3))
    Y = poly*sp.log((z+k)/(1+k))+reg
    zero(sp.diff((z*z-k*k)*sp.diff(Y,z),z)-6*Y-2*z*z)
    zero(Y.subs(z,1))
    primitive = sp.integrate(z*z*poly,z)
    # Integration by parts, including the pole at z=-k in primitive/(z+k).
    log_coeff = primitive.subs(z,-k)-primitive.subs(z,k)
    zero(log_coeff+16*k**5/225)
    zero(sp.Rational(1,2)*5*sp.Rational(5,2)*sp.Rational(-16,225)+sp.Rational(4,9))
    print("Quadratic radial forcing, resonant divisor, RN source equation and unequal-charge horizon Taylor coefficients passed.")


if __name__=="__main__":
    mixed_frame_check()
    horizon_and_exterior()
    electric_potential=electric_blocks()
    dyonic_and_bound(electric_potential)
    radial_expansion()
    print("All exact checks passed (SymPy "+sp.__version__+").")
