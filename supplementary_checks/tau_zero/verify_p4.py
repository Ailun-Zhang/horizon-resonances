"""Independently construct the bicubic D0-D4 potential of App. D.6 and test its critical point and bifurcation.

Run in this folder with python -I verify_p4.py. Requires SymPy and mpmath.
"""

import mpmath as mp
import sympy as sp


def simple(matrix):
    return matrix.applyfunc(sp.factor)


x1, x2, u, v = sp.symbols("x1 x2 u v", real=True)
charge, ratio = sp.symbols("q r", real=True)
x = sp.Matrix([x1, x2])
y = sp.Matrix([u, v])
p = sp.Matrix([1, -ratio])
d = sp.Rational(3, 2) * u * v * (u + v)
grad_d = sp.Matrix([d.diff(w) for w in y])
d2 = sp.hessian(d, y)
metric = simple((grad_d * grad_d.T / d**2 - d2 / d) / 4)
inverse_metric = simple(metric.inv())
m = d2.subs({u: p[0], v: p[1]})
moment = p.dot(grad_d)
shape_x = sp.factor(moment**2 - d * p.dot(d2 * p))
scalar = x.dot(m * x) / 2
axial_v = (charge**2 + shape_x) / (2 * d)
axion_hessian = (charge * m + m * inverse_metric * m / 4) / d
potential = axial_v + x.dot(axion_hessian * x) / 2 + scalar**2 / (2 * d)
base = {u: 1, v: 1, ratio: 1, charge: sp.sqrt(6)}
e = sp.Matrix([-1 - sp.sqrt(6) / 3, 1 - sp.sqrt(6) / 3])
e_heavy = sp.Matrix([1 - sp.sqrt(6) / 3, -1 - sp.sqrt(6) / 3])


def exact_critical():
    g = metric.subs(base)
    h_x = simple(axion_hessian.subs(base))
    h_y = simple(sp.hessian(axial_v, y).subs(base))
    value = axial_v.subs(base)
    assert simple(sp.Matrix([axial_v.diff(w) for w in y]).subs(base)) == sp.zeros(2, 1)
    radial = 2 * sp.ones(2, 1) / sp.sqrt(3)
    shape = sp.sqrt(2) * sp.Matrix([1, -1])
    for frame, curv, evals in (
        (sp.Matrix.hstack(e, e_heavy), h_x, [0, 2]),
        (sp.Matrix.hstack(radial, shape), h_y, [2, sp.Rational(7, 2)]),
    ):
        assert simple(frame.T * g * frame) == sp.eye(2)
        assert simple(frame.T * curv * frame / (2 * value)) == sp.diag(*evals)
    f2term = e.dot(axion_hessian * e) / 2
    forcing = simple(sp.Matrix([f2term.diff(w) for w in y]).subs(base))
    shift = simple(-h_y.inv() * forcing)
    bare = sp.factor((e.dot(m * e)**2 / (8 * d)).subs(base))
    exchange = sp.factor(-forcing.dot(shift) / 2)
    quartic = sp.factor((bare - exchange) / value)
    print("critical V, g, H_x, H_y =", value, g, h_x, h_y)
    print("f^2 saxion forcing, shift/f^2 =", forcing.T, shift.T)
    print("bare, exchange, relaxed/V =", bare, exchange, quartic)
    assert quartic == -sp.Rational(1, 21)
    return shift


def check_complex_potential():
    # K_a=i D_a/(2D) and W=q+t^T M t/2 in the holomorphic frame.
    # Real and imaginary parts avoid any numerical branch assumptions.
    ell = grad_d / (2 * d)
    w_re = charge + scalar - moment
    w_im = x.dot(m * y)
    cov_re = m * x - ell * w_im
    cov_im = m * y + ell * w_re
    v_from_w = (
        w_re**2 + w_im**2 + cov_re.dot(inverse_metric * cov_re)
        + cov_im.dot(inverse_metric * cov_im)
    ) / (8 * d)
    residual = sp.cancel(sp.together(v_from_w - potential))
    assert residual == 0
    print("general D.1 superpotential residual =", residual)


def normal_form_and_unfolding():
    rr, zz, b, pz, eta = sp.symbols("rr zz b pz eta", real=True)
    normal = rr**3 - rr * zz**2 + b * zz**3
    # tau=0 annihilates dD=(3,0), hence p=(0,pz). The constant-volume
    # tangent is d/dzz at (1,0).
    norm_x = pz**2 * (normal.diff(zz)**2 - normal * normal.diff(zz, 2))
    tangent_deriv = sp.diff(norm_x / normal**sp.Rational(4, 3), zz).subs({rr: 1, zz: 0})
    assert tangent_deriv == -6*b*pz**2
    scale = 3**sp.Rational(-1, 3)
    ub, vb = scale*(rr+zz), scale*(rr-zz)
    assert sp.expand(d.subs({u: ub, v: vb}) - normal.subs(b, 0)) == 0
    c_soft = (sp.sqrt(4 + 5*eta**2) + eta)/2 - 1
    h_soft = c_soft*(1+c_soft)
    assert h_soft.diff(eta).subs(eta, 0) == sp.Rational(1, 2)
    print("normal form tangent stationarity, dh/d(s tau)|0 =", tangent_deriv, h_soft.diff(eta).subs(eta, 0))


def generalized_eigenpairs(h, g, value):
    lower_inv = mp.cholesky(g)**-1
    eigenvalues, eigenvectors = mp.eigsy(lower_inv * h * lower_inv.T / (2 * value))
    return eigenvalues, lower_inv.T * eigenvectors


def saddles(shift):
    mp.mp.dps = 80
    variables = (x1, x2, u, v)
    grad = sp.Matrix([potential.diff(z) for z in variables])
    hess = grad.jacobian(variables)
    signature = (*variables, charge, ratio)
    compile_fn = lambda expr: sp.lambdify(signature, expr, modules="mpmath", cse=True)
    val_fn, grad_fn, hess_fn, metric_fn = map(compile_fn, (potential, grad, hess, metric))
    shape_equation = sp.factor(
        (3 * d * shape_x.diff(v) - 4 * shape_x * d.diff(v)).subs(u, 1)
    )
    ratio_factors = [k for k, _ in sp.factor_list(shape_equation)[1] if k.has(ratio)]
    shape_ratio = next(solution for factor in ratio_factors
                       for solution in sp.solve(factor, ratio)
                       if solution.subs(v, 1) == 1)
    get_ratio = sp.lambdify(v, shape_ratio, modules="mpmath")
    get_x = sp.lambdify((v, ratio), shape_x.subs(u, 1), modules="mpmath")
    print("unnormalized shape stationary numerator =", shape_equation)
    print("t; h; f^2/h; relative barrier/h^2; normalized saddle h_i; residuals (plus, minus)")
    delta_y = mp.matrix([mp.mpf(str(w.evalf(85))) for w in shift])
    for t_string in ("0.99", "0.999", "0.9999"):
        t = mp.mpf(t_string)
        r = get_ratio(t)
        q = mp.sqrt(get_x(t, r) / 3)
        axis = (mp.mpf(0), mp.mpf(0), mp.mpf(1), t)
        axis_param = (*axis, q, r)
        G = metric_fn(*axis_param)
        base_value = val_fn(*axis_param)
        hvals, frame = generalized_eigenpairs(hess_fn(*axis_param)[:2, :2], G, base_value)
        h, soft = hvals[0], frame[:, 0]
        if soft[0] > 0:
            soft = -soft
        assert max(abs(j) for j in grad_fn(*axis_param)) < mp.mpf("1e-74")
        amplitude = mp.sqrt(mp.mpf("10.5") * h)
        residuals, roots = [], []
        for sign in (1, -1):
            initial = list(sign * amplitude * soft) + list(mp.matrix([1, t]) + delta_y * amplitude**2)
            station = mp.findroot(
                lambda *point: grad_fn(*point, q, r), initial,
                J=lambda *point: hess_fn(*point, q, r), tol=mp.mpf("1e-70")
            )
            args = (*station, q, r)
            residuals.append(max(abs(j) for j in grad_fn(*args)))
            roots.append(station)
        assert max(abs(j) for j in roots[0] - mp.matrix([-roots[1][0], -roots[1][1],
                                                        roots[1][2], roots[1][3]])) < mp.mpf("1e-60")
        assert max(residuals) < mp.mpf("1e-65")
        station = roots[0]
        assert min(station[2:4, :]) > 0
        args = (*station, q, r)
        f = (soft.T * G * station[:2, :])[0]
        value = val_fn(*args)
        barrier = (value / base_value - 1) / h**2
        Gs = metric_fn(*args)
        full_g = mp.zeros(4)
        full_g[:2, :2] = full_g[2:4, 2:4] = Gs
        evals, _ = generalized_eigenpairs(hess_fn(*args), full_g, value)
        assert evals[0] < 0 < evals[1] and f > 0 and barrier > 0
        print(t_string, mp.nstr(h, 15), mp.nstr(f**2/h, 15), mp.nstr(barrier, 15),
              [mp.nstr(z, 12) for z in evals], [mp.nstr(z, 3) for z in residuals])


if __name__ == "__main__":
    shift = exact_critical()
    check_complex_potential()
    normal_form_and_unfolding()
    saddles(shift)
