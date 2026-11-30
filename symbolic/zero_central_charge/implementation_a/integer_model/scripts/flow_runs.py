"""Generate the radial-flow CSVs. Use --pilot to run a small dry run."""

import argparse
import csv
from contextlib import ExitStack
from itertools import product
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

from exact_model import E, ELL, LABELS, calculate, geometry
from flow_model import FAST, FLAT, SLOW, WEIGHT, Flow


ROOT = Path(__file__).resolve().parents[1]
CHOICES = ((1,0,0,0,0,0), (1,2,-1,1,0,2))
AMPLITUDES = (0.025,0.06,0.12)
GRID = np.linspace(-18., -8., 81)
SEED = 20261124
WINDOWS = ((-17.,-10.), (-18.,-11.), (-16.,-9.))
BASE_COLUMNS = ("model", *(f"e{i}" for i in range(1,7)), "ell", "direction",
                "amplitude", *(f"Ahat_{LABELS[i]}" for i in SLOW))
COEFF_COLUMNS = (
    "measured_per_amplitude_squared", "predicted_per_amplitude_squared",
    "uncertainty_per_amplitude_squared", "measured", "predicted", "uncertainty")


def directions():
    unit = np.eye(len(LABELS))
    yield "y_m1", unit[14]
    yield "x_s_control", unit[0]
    rng = np.random.default_rng(SEED)
    for k, draw in enumerate(rng.normal(size=(24,len(SLOW)))):
        a = np.zeros(len(LABELS))
        a[SLOW] = draw/np.linalg.norm(draw)
        yield f"random_{k+1:02}", a


def integrate(flow, a, amp, force, *, refined=False, fast_intercept=(0.,0.)):
    start, step, tol = (-27., .15, 3.e-13) if refined else (-23., .32, 2.e-11)
    state0 = flow.initial(start, amp, a, force, np.array(fast_intercept))
    sol = solve_ivp(flow.scaled_rhs, (start, GRID[-1]), state0, args=(amp,),
                    method="DOP853", rtol=tol, atol=tol/10, max_step=step, t_eval=GRID)
    if not sol.success or not np.isfinite(sol.y).all():
        raise RuntimeError(sol.message)
    return sol.y[:len(LABELS)].T, sol.nfev


def fit(values, window, order):
    """Fit z^0 through z^order in a profile divided by (amplitude*z)^2."""
    lo, hi = window
    keep = (GRID >= lo) & (GRID <= hi)
    rho = GRID[keep]
    center = (lo+hi)/2
    t = (rho-center)/((hi-lo)/2)
    z = np.exp(rho-hi)
    design = np.column_stack((np.ones_like(t), t, *(
        z**n*t**k for n in range(1,order+1) for k in range(n+1))))
    coeff = np.linalg.lstsq(design, values[keep], rcond=None)[0]
    slope = coeff[1]/((hi-lo)/2)
    return coeff[0]-center*slope, slope


def fit_study(base, refined):
    central = np.array(fit(refined, WINDOWS[0], 2))
    variants = np.array([
        fit(base, WINDOWS[0], 2),
        fit(refined, WINDOWS[1], 2),
        fit(refined, WINDOWS[2], 2),
        fit(refined, WINDOWS[0], 1),
        fit(refined, WINDOWS[1], 1),
    ])
    spread = np.max(abs(variants-central), axis=0)
    floor = 128*np.finfo(float).eps*np.maximum(1., np.max(abs(refined), axis=0))
    return central, np.maximum(spread, floor), abs(variants[0]-central)


def resonant_matrices(H, tensor, ell, e):
    result = np.zeros((len(FAST),len(LABELS),len(LABELS)))
    index = {coord: k for k,coord in enumerate(FAST)}
    for i, j, k, val in tensor:
        ids = [i,j,k]
        if sorted(H[v,v] for v in ids) == [2,2,6]:
            fast = next(n for n in ids if n in index)
            ids.remove(fast)
            a,b = ids
            gamma = float((val/40).subs({ELL:ell, **dict(zip(E,e))}))
            result[index[fast],a,b] = result[index[fast],b,a] = gamma
    return result


def flat_connections(ell, e):
    G, dG = geometry()
    pre = {ELL:ell, **dict(zip(E,e))}
    frame = (1/np.sqrt(np.array(G.diagonal().subs(pre),dtype=float))).ravel()
    dG = np.array([g.subs(pre).tolist() for g in dG],dtype=float)
    # Frames are the constant rescaling of special coordinates at p.
    lower = (dG.transpose((1,0,2))+dG.transpose((1,2,0))-dG)/2
    matrix = np.einsum("i,j,k,ijk->ijk", frame, frame, frame, lower)
    return matrix[FLAT,:,:]


def coefficients(measured, predicted, uncertainty, amp):
    return (measured, predicted, uncertainty,
            amp**2*measured, amp**2*predicted, amp**2*uncertainty)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    _, _, _, H, tensor = calculate()
    rays = list(directions())
    out = ROOT/("qa" if args.pilot else "data")
    out.mkdir(exist_ok=True)

    with ExitStack() as files:
        def writer(name, headers):
            file = files.enter_context((out/(name+".csv")).open("w",newline="",encoding="utf8"))
            outcsv = csv.writer(file)
            outcsv.writerow(headers)
            return outcsv

        fast_csv = writer("flow_log_coefficients", (*BASE_COLUMNS, "component", *COEFF_COLUMNS,
                          "solver_and_start_delta_normalized", "initial_force_slope_normalized",
                          "initial_force_derivative_error_normalized",
                          "base_nfev", "refined_nfev", "fit_log_z_min", "fit_log_z_max"))
        curve_csv = writer("flow_curves", (*BASE_COLUMNS, "component", "log_z", "z",
                           "slow_projection", "fast_displacement", "fast_over_slow_squared",
                           "fast_over_amplitude_z_squared", *COEFF_COLUMNS,
                           "plot_ratio_measured_slope_normalized",
                           "plot_ratio_slope_uncertainty_normalized"))
        flat_csv = writer("flow_flat_checks", (*BASE_COLUMNS, "component", *COEFF_COLUMNS,
                          "measured_z2_coefficient_normalized",
                          "predicted_z2_coefficient_normalized",
                          "z2_coefficient_uncertainty_normalized",
                          "solver_and_start_delta_log_normalized",
                          "max_abs_flat_over_amplitude_z_squared"))
        flat_curve_csv = writer("flow_flat_curves", (*BASE_COLUMNS, "component", "log_z", "z",
                                "flat_displacement", "flat_over_amplitude_z_squared",
                                "predicted_z2_coefficient_normalized"))
        comparison_csv = writer("flow_intercept_check", (
            "model", "ell", "direction", "amplitude", "component", "imposed_intercept_shift",
            "measured_intercept_shift", "measured_slope_shift", "slope_shift_uncertainty"))
        for case,e in enumerate(CHOICES):
            for ell in (1,2):
                model = Flow(ell,e)
                gamma = resonant_matrices(H,tensor,ell,e)
                connection = flat_connections(ell,e)
                for direction,a in (rays[:3] if args.pilot else rays):
                    force, force_error = model.quadratic_force(a)
                    predicted = gamma @ a @ a
                    flat_predicted = -connection @ a @ a/2
                    for amp in ((AMPLITUDES[1],) if args.pilot else AMPLITUDES):
                        prefix = (case+1, *e, ell, direction, amp, *a[SLOW])
                        base, nfev = integrate(model,a,amp,force)
                        refined, nfev_ref = integrate(model,a,amp,force,refined=True)
                        fitted, error, delta_solver = fit_study(base,refined)
                        _, slope = fitted
                        for k,i in enumerate(FAST):
                            coeff = coefficients(slope[i],predicted[k],error[1,i],amp)
                            fast_csv.writerow((*prefix,LABELS[i],*coeff,delta_solver[1,i],
                                               force[i]/5,force_error[i]/5,nfev,nfev_ref,*WINDOWS[0]))
                        for k,i in enumerate(FLAT):
                            coeff = coefficients(slope[i],0.,error[1,i],amp)
                            flat_csv.writerow((*prefix,LABELS[i],*coeff,fitted[0,i],
                                                flat_predicted[k],error[0,i],delta_solver[1,i],
                                                np.max(abs(refined[:,i]))))
                        if direction.startswith("random"):
                            continue
                        z = np.exp(GRID)
                        scales = (amp*z[:,None])**WEIGHT
                        q = refined*scales
                        projection_normalized = refined[:,SLOW] @ a[SLOW]
                        base_ratio = base[:,FAST]/(base[:,SLOW] @ a[SLOW])[:,None]**2
                        ratio = refined[:,FAST]/projection_normalized[:,None]**2
                        ratio_fit, ratio_error, _ = fit_study(base_ratio,ratio)
                        for n,(rho,zval) in enumerate(zip(GRID,z)):
                            for k,i in enumerate(FAST):
                                coeff = coefficients(slope[i],predicted[k],error[1,i],amp)
                                curve_csv.writerow((*prefix,LABELS[i],rho,zval,
                                                    q[n,SLOW] @ a[SLOW],q[n,i],ratio[n,k],
                                                    refined[n,i],*coeff,
                                                    ratio_fit[1,k],ratio_error[1,k]))
                            for k,i in enumerate(FLAT):
                                flat_curve_csv.writerow((*prefix,LABELS[i],rho,zval,q[n,i],
                                                         refined[n,i],flat_predicted[k]))
                        if direction == "y_m1" and amp == AMPLITUDES[1]:
                            intercept = np.array([0.4,-0.25])
                            shifted, _ = integrate(model,a,amp,force,refined=True,
                                                   fast_intercept=intercept)
                            change, change_err, _ = fit_study(
                                shifted[:,FAST]-base[:,FAST],shifted[:,FAST]-refined[:,FAST])
                            for k,i in enumerate(FAST):
                                comparison_csv.writerow((case+1,ell,direction,amp,LABELS[i],
                                                         intercept[k],change[0,k],change[1,k],
                                                         change_err[1,k]))
                print(f"Integrated model {case+1}, ell={ell}, "
                      f"{3 if args.pilot else 26} rays", flush=True)


if __name__ == "__main__":
    main()
