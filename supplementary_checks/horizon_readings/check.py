"""Check the extremal curvature jet, warm Legendre residue and quartic exchange."""

import sympy as sp


x, ell = sp.symbols('x ell', real=True)
charge = sp.symbols('Q', positive=True)
amp, fast, resonance = sp.symbols('A B P', real=True)
rad2, rad3 = sp.symbols('a2 a3', real=True)


def jet(expr, order):
    """Truncate a polynomial in distance x while retaining its logarithms."""
    polynomial = sp.Poly(expr, x)
    return sum(polynomial.nth(i) * x**i for i in range(order + 1))


def distance_derivative(expr):
    return sp.expand(sp.diff(expr, x) + sp.diff(expr, ell) / x)


# x=r/Q, ell=log(x); reconstruct a general analytic z(x) through weight 3.
z = x + rad2 * x**2 + rad3 * x**3
slow_nf = z * amp
fast_nf = jet(z**2 * (fast + resonance * (ell + rad2 * x)), 3)


def inverse_chart_jet(linear, suffix):
    q2, q3, q12 = sp.symbols(f'd2{suffix} d3{suffix} d12{suffix}')
    return jet(linear + q2 * slow_nf**2 + q3 * slow_nf**3 + q12 * slow_nf * fast_nf, 3)


# One representative component of each eigenspace suffices to check factors.
qs = inverse_chart_jet(slow_nf, 's')
qf = inverse_chart_jet(fast_nf, 'f')
ds, df = distance_derivative(qs), distance_derivative(qf)
metric_ss, metric_sf, metric_ff = sp.symbols('gss gsf gff')
speed2 = jet((1 + metric_ss * x**2) * ds**2 + 2 * metric_sf * x**2 * ds * df
             + (1 + metric_ff * x**2) * df**2, 2)
ricci = 2 * speed2 / charge**2
first = sp.expand(distance_derivative(ricci) / charge)
second = sp.expand(distance_derivative(first) / charge)
assert sp.diff(ricci.subs(x, 0), ell) == 0
assert sp.diff(first.subs(x, 0), ell) == 0
assert sp.simplify(second.coeff(ell, 2) - 16 * resonance**2 / charge**4) == 0
print('K_ext =', second.coeff(ell, 2))

t = sp.symbols('t', positive=True)
h = t**2 - sp.Rational(1, 3)
regular = h * sp.log(1 + t) - t - sp.Rational(1, 18)


def legendre2(y):
    return sp.diff((t**2 - 1) * sp.diff(y, t), t) - 6 * y


assert legendre2(h).expand() == 0
assert sp.simplify(legendre2(regular) - 5 * t**2) == 0
assert sp.limit(regular / (h * sp.log(t)), t, sp.oo) == 1
legendre_residue = h.subs(t, 1)
assert legendre_residue == sp.Rational(2, 3)
print('projected warm residue / P =', legendre_residue)

# Integrate t^2 h log(1+t) by parts, with the regular solution subtracted at
# the outer boundary t=L. The polynomial divisions leave one logarithm.
primitive = sp.integrate(t**2 * h, t)
_, division_remainder = sp.div(primitive, t + 1)
log_L = primitive.subs(t, 1) - division_remainder
work_factor = -sp.Rational(5, 2) * log_L  # log L = -log k
assert work_factor == -sp.Rational(4, 9)
assert sp.simplify(work_factor + legendre_residue**2) == 0
assert sp.simplify(work_factor * charge * resonance**2
                   + charge**5 * second.coeff(ell, 2) / 36) == 0
print('quartic free energy coefficient / (Q P^2) =', work_factor)
