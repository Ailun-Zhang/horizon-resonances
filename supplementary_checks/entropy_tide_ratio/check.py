"""Check the gamma, focusing, critical and marginal normalizations of the entropy-tide ratio."""

import mpmath as mp
import sympy as sp


c, t = sp.symbols('c t', positive=True)
pi = sp.pi
lam = c * (c + 1)
norm = sp.sqrt(pi) * sp.gamma(c + 1) / (2**c * sp.gamma(c + sp.Rational(1, 2)))
half = sp.Rational(1, 2)

# Reflection at -c-1/2 and -c, with one recurrence at c+1/2.
reflection = (-pi / sp.cos(pi*c)) / ((c + half) * (-pi / sp.sin(pi*c)) * 2*pi)
kernel_over_norm2 = sp.tan(pi*c) / (pi * (2*c + 1))
assert sp.trigsimp(reflection - kernel_over_norm2) == 0
tide = lam**2 * norm**2 / 2
ratio = sp.factor(2 * (2*c + 1)**2 * kernel_over_norm2 / lam**2)
critical = 128 / (9*pi**2)
assert norm.subs(c, half) == pi / (2*sp.sqrt(2))
assert tide.subs(c, half) == 9*pi**2/256
assert sp.limit((1 - 2*c)*ratio, c, half, dir='-') == critical
assert sp.limit(2*c*ratio, c, 0, dir='+') == 4
assert sp.simplify((half / tide.subs(c, half)) - critical) == 0
assert sp.simplify((-1/pi) * norm.subs(c, half)**2 / (2*pi)) == -sp.Rational(1, 16)
print('N_half, J_half, critical slope, soft endpoint:',
      norm.subs(c, half), tide.subs(c, half), critical, 4)


def flux(field, delta):
    derivative = sp.diff(field, t)
    return t * (delta * derivative**2 - lam * field**2) + delta * field * derivative


# Direct integration of the focusing equation, independent of entropy matching.
p = sp.Function('p')(t)
delta = t**2 - 1
ode = {sp.diff(p, t, 2): (lam*p - 2*t*sp.diff(p, t)) / delta}
assert sp.simplify(sp.diff(flux(p, delta), t).subs(ode) + 2*sp.diff(p, t)**2) == 0
detuning = sp.symbols('beta')
leading = t**c + detuning*t**(-c-1)
cross_term = sp.diff(flux(leading, t**2), detuning).subs(detuning, 0)
assert sp.simplify(cross_term + (2*c+1)**2) == 0

ell, kappa, f_h = sp.symbols('L kappa f_h', positive=True)
excess_entropy = 1 / (16*kappa*ell**2)
heat = -sp.diff(excess_entropy, ell)
tidal_h = (2*kappa**2 * f_h**6).subs(f_h, 1/sp.sqrt(4*kappa*ell))
assert sp.simplify(heat/tidal_h) == 4
print('quartic C_Q/S0 and Q^2 theta^2 R_ll:', heat, tidal_h)

mp.mp.dps = 65
errors = []
for exponent in map(mp.mpf, ('0.01', '0.125', '0.25', '0.4', '0.499', '0.501', '0.75')):
    n_c = mp.sqrt(mp.pi)*mp.gamma(exponent+1) / (2**exponent*mp.gamma(exponent+mp.mpf('0.5')))
    kernel = (mp.gamma(-exponent-mp.mpf('0.5')) * mp.gamma(exponent+1)
              / (2**(2*exponent+1)*mp.gamma(-exponent)*mp.gamma(exponent+mp.mpf('0.5'))))
    expected = mp.tan(mp.pi*exponent)/(mp.pi*(2*exponent+1))
    errors.append(abs(kernel/n_c**2 / expected - 1))
assert max(errors) < mp.mpf('1e-60')
print('raw gamma formula over seven points, max relative difference:', mp.nstr(max(errors), 5))

# Independent quadrature at c=1/4. In s=log(t), the omitted tail has
# leading integral c^2 / [N_c^2 (1-2c)] exp(-(1-2c)s); all other terms decay faster.
sample = mp.mpf(1)/4
eigen = sample*(sample+1)
cut = mp.mpf(50)
normal = mp.sqrt(mp.pi)*mp.gamma(sample+1)/(2**sample*mp.gamma(sample+mp.mpf('0.5')))


def integrand(s):
    z = mp.exp(s)
    dp = eigen/2 * mp.hyp2f1(1-sample, sample+2, 2, (1-z)/2)
    return z*dp**2


integral = mp.quad(integrand, [0, 4, 15, 30, cut])
integral += sample**2 / (normal**2*(1-2*sample)) * mp.exp((2*sample-1)*cut)
from_flux = (2*sample+1)*mp.tan(mp.pi*sample)/mp.pi
error = abs(eigen + 2*integral - from_flux)
assert error < mp.mpf('1e-37')
print('integral of P_1/4 prime squared:', mp.nstr(integral, 20),
      'focusing identity absolute discrepancy:', mp.nstr(error, 4))
