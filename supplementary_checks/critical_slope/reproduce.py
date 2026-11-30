"""Nonlinear fixed-source c=1/2 exterior in scaled variables."""
import csv
from math import exp, expm1, log, log1p, pi
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.integrate import solve_bvp


SOURCE = 0.07
MASS = 0.75  # d^2 v / (2 df^2) at the minimum, v=1+MASS*f^2.


def powers(n):
    return SOURCE**2 * np.exp(2*n)


def horizon_series(n_h, z_h, cut, order=9):
    """Evaluate analytic regular data at the first collocation point."""
    n, p, z, r, b, e = np.zeros((6, order+1))
    n[0], z[0] = n_h, z_h
    b[0] = powers(n_h)
    w_h = b[0]*z_h
    e[0] = np.exp(-2*w_h)
    p[0] = MASS*e[0]
    r[0] = -np.expm1(-2*w_h)/b[0] - MASS*e[0]
    a = [0., 1.]
    for j in range(2, order+1):
        a.append(-a[-1]/j)
    for j in range(1, order+1):
        i = j-1
        p2 = np.convolve(p, p)
        n[j] = p[i]/j
        z[j] = (r[i]-2*np.convolve(p, z)[i])/j
        r[j] = (r[i]-2*np.convolve(p, r)[i]-p2[i]
                -np.convolve(b, np.convolve(r, r))[i])/j
        b[j] = 2*np.convolve(p, b)[i]/j
        e[j] = -2*np.convolve(b, np.convolve(r, e))[i]/j
        previous = sum(a[m]*(j+1-m)*p[j+1-m] for m in range(2, j+1))
        p[j] = (MASS*e[j]-np.convolve(a, p2)[j]-previous)/(j+1)
    return np.array([np.polynomial.polynomial.polyval(cut, coeff)
                     for coeff in (n, p, z, r)])

def equations(x, y):
    n, p, z, r = y
    field2 = powers(n)
    a = -np.expm1(-x)
    force = MASS*np.exp(-2*field2*z)
    return np.asarray([p, (force-p)/a-p**2, r-2*p*z,
                       (1-2*p)*r-field2*r**2-p**2])


def solve(decade, tol, cut, width):
    L = decade*log(10.)
    k = 10.**(-decade)
    xmax = L - log(2.) + log1p(k)
    def residual(left, right, horizon):
        match = left - horizon_series(*horizon, cut)
        return np.r_[match, right[0], right[2]]
    x = np.linspace(cut, xmax, 1+int(np.ceil(xmax/width)))
    distance = xmax-x
    y = np.array([-.5*distance, .5+.25*np.exp(-x),
                  .22*distance, .22*distance-.2])
    sol = solve_bvp(lambda x, y, horizon: equations(x, y), residual, x, y, p=y[[0, 2], 0], tol=tol, bc_tol=tol*.01, max_nodes=16000)
    if not sol.success:
        raise RuntimeError(f"10^-{decade} failed: {sol.message}")
    n_h, z_h = sol.p
    w_h = powers(n_h)*z_h
    f_h = SOURCE * exp(n_h)
    fx_h = MASS*f_h*exp(-2*w_h)
    log_area = 2*w_h + log1p(k) - log1p(-k)
    entropy = expm1(log_area)
    log_theta = -L - log1p(-k*k)/2 - log_area
    tide = .5*fx_h**2 * exp(-4*w_h + 4*(log1p(-k)-log1p(k)))
    return dict(decade=decade, log_k=-L, log_theta=log_theta,
                nodes=len(sol.x), max_rms_residual=max(sol.rms_residuals),
                f_h=f_h, fx_h=fx_h, log_g_h=w_h, relative_entropy=entropy,
                scaled_ricci=tide, U=entropy/tide)


def write_rows(name, rows):
    target = Path(__file__).resolve().parent / name
    with target.open("w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    start = perf_counter()
    thermal, slopes = [], []
    schemes = {"coarse": (1.e-8, .06, .45), "fine": (1.e-10, .035, .25)}
    for label, scheme in schemes.items():
        previous = None
        for decade in (4, 8, 12, 16, 20, 24):
            row = solve(decade, *scheme)
            thermal.append({"grid": label, **row})
            if previous is not None:
                slope = (row["U"]-previous["U"])/(previous["log_theta"]-row["log_theta"])
                slopes.append(dict(grid=label, decade_start=previous["decade"],
                                   decade_end=decade, slope=slope,
                                   slope_minus_prediction=slope - 128/(9*pi*pi)))
                print(f"{label:6s}  {previous['decade']:2d} to {decade:2d}  {slope:.11f}")
            previous = row
    write_rows("thermal.csv", thermal)
    write_rows("slopes.csv", slopes)
    print(f"Elapsed {perf_counter()-start:.2f} s")


if __name__ == "__main__":
    main()


