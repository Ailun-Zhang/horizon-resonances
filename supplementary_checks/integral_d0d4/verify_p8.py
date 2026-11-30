"""Independent bicubic D0-D4 attractor, charge-lattice and sequence checks.

Run in this folder with python -I verify_p8.py. Requires SymPy and mpmath.
"""

import mpmath as mp
import sympy as sp


def positive_coefficients(poly, variable):
    return all(c > 0 for c in sp.Poly(poly, variable).all_coeffs())


def show(expr, digits=18):
    return str(sp.N(expr, digits))


t, r, u, v = sp.symbols("t r u v", positive=True)
duo = (u, v)
y = sp.Matrix(duo)
d = sp.Rational(3, 2) * u*v*(u+v)
d_y = sp.Matrix([d.diff(w) for w in y])
d_yy = sp.hessian(d, duo)
g = ((d_y*d_y.T/d**2 - d_yy/d)/4).applyfunc(sp.factor)
base_y = {u: 1, v: t}
d0 = d.subs(base_y)
p_unit = sp.Matrix([1, -r])
moment = p_unit.dot(d_y)
shape_x = sp.factor(moment**2 - d*p_unit.dot(d_yy*p_unit))
shape_x0 = shape_x.subs(base_y)

# Only roots at r>0, t>0 are relevant. Clearing D^(7/3) introduces no roots.
shape_equation = sp.factor(3*d0*shape_x0.diff(t) - 4*shape_x0*d0.diff(t))
shape_part = sp.factor(shape_equation / (t+r))
ratio = sp.factor(sp.solve(shape_part, r)[0])
pa = sp.factor(moment.subs(base_y).subs(r, ratio))
qb_sq = sp.factor(shape_x0.subs(r, ratio)/3)
nb = sp.factor((d_y[0] + r*d_y[1]).subs(base_y).subs(r, ratio))
tau = pa/sp.sqrt(qb_sq)
r5 = 3*sp.sqrt(qb_sq)/nb
rdec = 4*r5/(3+r5)


def sequence():
    print("3 D X' - 4 D' X =", shape_equation)
    print("r(t) =", ratio)
    rd = sp.factor(ratio.diff(t))
    print("r'(t) =", rd)
    assert all(positive_coefficients(k, t) for k in sp.fraction(rd))
    assert sp.limit(ratio, t, 0, dir='+') == 0 and ratio.subs(t, 1) == 1
    assert sp.limit(ratio, t, sp.oo) == sp.oo
    print("P/m =", pa)
    print("q_b^2/m^2 =", qb_sq)
    print("(q_b^2-P^2)/m^2 =", sp.factor(qb_sq-pa**2))
    print("den_decay^2/m^2 - 9 q_b^2/m^2 =", sp.factor(nb**2 - 9*qb_sq))
    for expr in (sp.factor(pa / (1-t)), sp.factor(qb_sq-pa**2),
                 sp.factor(nb**2 - 9*qb_sq)):
        numer, denom = sp.fraction(sp.factor(expr))
        # All factors are positive when t>0: monomials may have omitted
        # or leading zero coefficients when expanded.
        for side in (numer, denom):
            pol = sp.Poly(side, t)
            assert all(k > 0 for _, k in pol.terms())
    gp = {t: 1}
    deriv_r = rd.subs(gp)
    deriv_tau = sp.simplify(tau.diff(t).subs(gp))
    coeff_c = sp.simplify(-deriv_tau/(2*deriv_r))
    print("r'(1), tau'(1), lim (n+1)c_s =", deriv_r, deriv_tau, coeff_c)
    print("endpoint r5, Rdec =", sp.simplify(r5.subs(gp)), sp.simplify(rdec.subs(gp)),
          show(rdec.subs(gp)))
    assert coeff_c == 9*sp.sqrt(6)/56
    assert sp.simplify(rdec.subs(gp) - 4*sp.sqrt(6)/(9+sp.sqrt(6))) == 0
    # On 0<tau<1 the other axion exponent exceeds c_s by 1-tau;
    # c_s<1 and the shape exponent exceeds 1.
    # Check sample integers at high accuracy, including monotone approach to
    # the analytically known endpoint. Roots obtained by bisection in (0,1).
    mp.mp.dps = 80
    getr = sp.lambdify(t, ratio, modules="mpmath")
    gettau = sp.lambdify(t, tau, modules="mpmath")
    getrdec = sp.lambdify(t, rdec, modules="mpmath")
    for n in (1, 3, 100, 10000):
        N = n+1
        tn = mp.findroot(lambda z: getr(z)-mp.mpf(n)/N, (0, 1),
                         solver="bisect", maxsteps=290, tol=mp.mpf("1e-64"))
        z = gettau(tn)
        vals = [1, (mp.sqrt(15-6*z*z)-1)/2, (mp.sqrt(4+5*z*z)-z)/2,
                (mp.sqrt(4+5*z*z)+z)/2-1]
        assert 0 < z < 1 and 0 < min(vals) == vals[-1] < 1
        print("n, t, tau, (n+1)c_min, Rdec =", n, mp.nstr(tn, 14), mp.nstr(z, 14),
              mp.nstr(N*min(vals), 14), mp.nstr(getrdec(tn), 14))


def charge_lattice():
    n, k = sp.symbols("n k", integer=True, positive=True)
    pdiv = {u:n+1, v:-n}
    cubic = sp.expand(6*d.subs(pdiv))
    c2p = sp.expand((36*(u+v)).subs(pdiv))
    q6 = sp.factor(cubic/3 + c2p/12)
    ell = sp.expand(2*k*(n+1)-q6)
    print("int P^3, c2.P, starting D0, number of positive points =", cubic, c2p, q6, ell)
    assert q6.subs(n,3) == -33 and ell.subs({n:3,k:180}) == 1473


def large_charge():
    # N=n+1 and K_n=K N^2. Factors below divide L, D*, Q^2 and the
    # four-derivative indicator by their respective powers of N.
    K = sp.symbols("K", positive=True)
    length_scaled = sp.sqrt(K/sp.sqrt(qb_sq))
    vol_scaled = length_scaled**3*d0
    Q2_scaled = 8*length_scaled*qb_sq/d0
    four_derivative_scaled = 36*length_scaled*(1+t)/(6*Q2_scaled)
    limits = [sp.simplify(value.subs(t, 1)) for value in
              (length_scaled,vol_scaled,Q2_scaled,four_derivative_scaled)]
    print("L/N, D/N^3, Q^2/N^3, N^2 c2.y/(6Q^2) limits =", limits)
    assert limits[-1] == sp.Rational(3,4)


def representative():
    m = sp.Integer(8)
    q0 = sp.Integer(1440)
    r0 = sp.Rational(3,4)
    target_poly = sp.factor(shape_part.subs(r, r0))
    t0 = (sp.sqrt(17)-1)/4
    assert sp.simplify(target_poly.subs(t,t0)) == 0
    base = {u:1,v:t0,r:r0}
    D_b = sp.simplify(d.subs(base))
    X_b = sp.radsimp(sp.simplify(m**2*shape_x.subs(base)))
    moment_b = sp.simplify(m*moment.subs(base))
    qb = sp.sqrt(X_b/3)
    L = sp.sqrt(q0/qb)
    D_star = L**3*D_b
    Qsq = 2*L*qb**2/D_b
    z = moment_b/qb
    c_list = [(sp.sqrt(4+5*z**2)+z)/2-1,
              (sp.sqrt(4+5*z**2)-z)/2,
              sp.S.One, (sp.sqrt(15-6*z**2)-1)/2]
    h_list = [c*(c+1) for c in c_list]
    dabs = sp.simplify(m*(d_y[0]+r0*d_y[1]).subs(base))
    tension = 3*qb/dabs
    ratio_rep = 4*tension/(3+tension)
    print("remaining shape polynomial =", target_poly)
    print("t, D_b, P_b, q_b^2, abs numerator =", t0, D_b, moment_b, sp.expand(qb**2), dabs)
    print("t, y1, y2, D, Q, tau =", [show(expr) for expr in (t0,L,L*t0,D_star,sp.sqrt(Qsq),z)])
    print("c =", [show(c) for c in c_list])
    print("2c_min, r5, R_dec =", [show(expr) for expr in (2*c_list[0], tension, ratio_rep)])
    # Independent coordinate differentiation at fixed charges, without using
    # any D.6 exponent to form the Hessian. Work at L=1, q0=q_b, where the
    # dilation and common charge rescaling preserve the normalized Hessian.
    pg = sp.Matrix([m,-m*r0])
    M = d_yy.subs({u:pg[0],v:pg[1]})
    G = g.subs(base)
    V_ax = (qb**2 + m**2*shape_x.subs(r,r0))/(2*d)
    v0 = sp.simplify(V_ax.subs(base))
    assert all(sp.simplify(V_ax.diff(w).subs(base)) == 0 for w in duo)
    H_y = sp.hessian(V_ax,duo).subs(base)
    H_x = (qb*M + M*G.inv()*M/4)/D_b
    for block, indices in [(H_y,[2,3]), (H_x,[0,1])]:
        rates = G.inv()*block/(2*v0)
        expected = [h_list[i] for i in indices]
        # A positive real metric and symmetric Hessian give real eigenvalues.
        # Trace and determinant comparisons test both roots jointly.
        trace_error = sp.simplify(sp.radsimp(sp.expand(rates.trace() - sum(expected))))
        det_error = sp.simplify(sp.radsimp(sp.expand(rates.det() - sp.prod(expected))))
        print("normalized block trace, determinant residuals =", trace_error, det_error)
        assert trace_error == 0 and det_error == 0
    # Match the source direction without using or solving an exterior equation.
    # At the physical point the metric on axial coordinates is G/L^2.
    def numeric_mat(mat):
        return mp.matrix([[mp.mpf(str(value.evalf(85))) for value in row] for row in mat.tolist()])
    G_num = numeric_mat(G)
    lower_inv = mp.cholesky(G_num)**-1
    _, vec = mp.eigsy(lower_inv*numeric_mat(H_x)*lower_inv.T)
    soft = lower_inv.T*vec[:,0]
    if soft[0] < 0:
        soft = -soft
    xinf = mp.mpf("0.07")*mp.mpf(str(L.evalf(85)))*soft
    print("x_inf at source 0.07 =", [mp.nstr(c, 18) for c in xinf])


def degree18_threshold():
    # Use the unit-p convention of D.6, unlike the integer bicubic example.
    # In the (H,L) basis the effective rays are E=H-3L and L.
    d18 = u*(3*u**2+3*u*v+v**2)/2
    dy18 = sp.Matrix([d18.diff(w) for w in duo])
    dyy18 = sp.hessian(d18,duo)
    p18 = sp.Matrix([1,-r])
    pb18 = p18.dot(dy18)
    x18 = sp.expand(pb18**2-d18*p18.dot(dyy18*p18))
    db18 = d18.subs(base_y)
    xb18 = x18.subs(base_y)
    stat18 = sp.factor(3*db18*xb18.diff(t)-4*db18.diff(t)*xb18)
    # r=tan(85 deg)>3. alpha_E=p_H>0, alpha_L=p_L+3p_H<0.
    bb18 = (dy18[0]-3*dy18[1]+(r-3)*dy18[1]).subs(base_y)
    print("degree-18 shape stationary polynomial =", stat18)
    angle = mp.pi*85/180
    ray = mp.tan(angle)
    scale = mp.cos(angle)
    nonaligned = sp.cancel(stat18/(t+r))
    coeff = sp.Poly(nonaligned,t).all_coeffs()
    polynomial = [sp.lambdify(r,k,modules="mpmath")(ray) for k in coeff]
    roots = mp.polyroots(polynomial, maxsteps=200, extraprec=40)
    roots = sorted(j.real for j in roots if abs(j.imag)<mp.mpf("1e-65") and j.real>0)
    assert len(roots)==2
    props = sp.lambdify((t,r),[db18,pb18.subs(base_y),xb18,bb18],modules="mpmath")
    for tt in roots:
        dd,pp,xx,bb = props(tt,ray)
        qb = mp.sqrt(xx/3)
        tau18 = pp/qb
        sigma = scale*qb/dd**(mp.mpf(2)/3)
        r5_18 = 3*qb/bb
        rd_18 = 4*r5_18/(3+r5_18)
        hshape = (7-3*tau18**2)/2
        print("degree-18 t, tau, h_shape, c_eff/6, r5, Rdec =",
              [mp.nstr(k,17) for k in (tt,tau18,hshape,sigma**3,r5_18,rd_18)])
        if hshape>0:
            assert -mp.sqrt(mp.mpf(7)/3)<tau18<-1 and rd_18>1
            for sgn in (1,-1):
                z=sgn*tau18
                ex=sorted([mp.mpf(1),(mp.sqrt(15-6*z*z)-1)/2,
                           (mp.sqrt(4+5*z*z)-z)/2,(mp.sqrt(4+5*z*z)+z)/2-1])
                assert min(ex)>0
                print("degree-18 stable exponents for s =",sgn,[mp.nstr(k,14) for k in ex])
        else:
            assert hshape<0


if __name__ == "__main__":
    sequence()
    charge_lattice()
    large_charge()
    representative()
    degree18_threshold()
