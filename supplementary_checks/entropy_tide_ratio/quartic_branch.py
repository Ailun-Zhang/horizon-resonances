"""Solve the one-scalar quartic warm branch and its fixed-source temperature tangent."""

import numpy as np
from scipy.integrate import solve_bvp
from typing import NamedTuple


KAPPA = 1/3
SOURCE = 0.4
# x=log(u/k)/L. The state is (f, z=f_s-q, m=log(g), h=m_s)
# and its L derivative at fixed x, with q=kappa f^3 exp(-2m).
SINGULAR = np.zeros((8, 8))
SINGULAR[1, 1] = SINGULAR[5, 5] = -1


class Horizon(NamedTuple):
    ratio: float
    nodes: int
    excess: float
    log_theta: float
    tide: float


def coth_remainder(s):
    """Return coth(s)-1/s and its derivative, including the regular endpoint."""
    value = np.empty_like(s)
    derivative = np.empty_like(s)
    small = s < 0.01
    a = s[small]
    value[small] = a/3 - a**3/45 + 2*a**5/945
    derivative[small] = 1/3 - a**2/15 + 2*a**4/189
    a = s[~small]
    exp_minus = np.exp(-2*a)
    one_minus = -np.expm1(-2*a)
    value[~small] = (1+exp_minus)/one_minus - 1/a
    derivative[~small] = 1/a**2 - 4*exp_minus/one_minus**2
    return value, derivative


def source_conditions(initial, outer):
    f, z, m, h, df, dz, dm, dh = initial
    potential = np.log1p(KAPPA*f**4) - 2*m
    q = KAPPA*f**3*np.exp(-2*m)
    return np.array([z, h + np.expm1(potential)/2, outer[0]-SOURCE, outer[2],
                     dz, dh + 2*q*df - np.exp(potential)*dm, outer[4], outer[6]])


def solve(log_throat, tolerance):
    def equations(x, y):
        f, z, m, h, df, dz, dm, dh = y
        rem, rem_prime = coth_remainder(log_throat*x)
        factor = KAPPA*np.exp(-2*m)
        q = factor*f**3
        q_f = 3*factor*f**2
        vel = q + z
        dzeta = q - q_f*vel + 2*q*h - rem*z
        flow = np.stack((vel, dzeta, h, h-h**2-vel**2))

        # L derivative of L*flow(L*x,y); scipy adds the linear -z/x, -dz/x.
        dq = q_f*df-2*q*dm
        dq_f = 6*factor*f*df-2*q_f*dm
        dvel = dq+dz
        d_dzeta = dq - dq_f*vel - q_f*dvel + 2*dq*h + 2*q*dh - rem*dz - x*rem_prime*z
        tangent = np.stack((dvel, d_dzeta, dh, (1-2*h)*dh-2*vel*dvel))
        return np.vstack((log_throat*flow, flow + log_throat*tangent))

    # Resolve both ends before adaptive refinement, even for L=10000.
    end_span = min(20, log_throat/3)
    near_end = np.linspace(0, end_span/log_throat, 61)
    x = np.unique(np.round(np.r_[near_end, np.linspace(0, 1, 121), 1-near_end], 14))
    s = log_throat*x
    f = (SOURCE**(-2)+4*KAPPA*(log_throat-s))**(-0.5)
    m = KAPPA*(f**4 - SOURCE**4*np.exp(s-log_throat))/2
    q = KAPPA*f**3*np.exp(-2*m)
    guess = np.stack((f, np.tanh(s/2)*q, m, 4*KAPPA**2*f**6
                      - KAPPA*SOURCE**4*np.exp(s-log_throat)/2))
    solution = solve_bvp(equations, source_conditions, x, np.vstack((guess, np.zeros_like(guess))),
                         S=SINGULAR, tol=tolerance, max_nodes=25000)
    if not solution.success:
        raise RuntimeError(solution.message)
    f, _, m, _, _, _, dm, _ = solution.y[:, 0]
    k = np.exp(-log_throat)
    log_entropy = np.log1p(k) - np.log1p(-k) + 2*m
    dlog_entropy = -2*k/(1-k**2) + 2*dm
    dlog_theta = -1 + k*k/(1-k*k) + 2*k/(1+k) - 2*dm
    heat = np.exp(log_entropy)*dlog_entropy/dlog_theta
    b_times_df_drho = (1-k)/(1+k) * KAPPA*f**3*np.exp(-2*m)
    tide = 2*b_times_df_drho**2*np.exp(-2*log_entropy)
    log_theta = -log_throat + np.log1p(-k*k)/2 - 2*np.log1p(k) - 2*m
    return Horizon(heat/tide, solution.x.size, np.expm1(log_entropy), log_theta, tide)


if __name__ == '__main__':
    print('L=-log k, loose tangent, tight tangent, centered difference (dL/L=0.001), tight nodes')
    for length in (40, 100, 300, 1000, 10000):
        coarse = solve(length, 3.e-8)
        fine = solve(length, 1.e-9)
        colder = solve(length*(1+0.001), 1.e-9)
        warmer = solve(length*(1-0.001), 1.e-9)
        finite_heat = (colder.excess-warmer.excess)/(colder.log_theta-warmer.log_theta)
        finite_ratio = finite_heat/fine.tide
        print(f'{length:5d}  {coarse.ratio:.9f}  {fine.ratio:.9f}  {finite_ratio:.9f}  {fine.nodes}',
              flush=True)
        assert abs(coarse.ratio-fine.ratio) < 4.e-5
        assert abs(finite_ratio-fine.ratio) < 1.e-5
        assert abs(fine.ratio-4) < 0.65/length
