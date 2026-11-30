"""Fixed-charge bicubic, three exterior BVPs and their thermal observables."""
import csv
import json
import os
import sys
from pathlib import Path
from time import perf_counter

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
PROJECT = next(p for p in HERE.parents if (p / "calabi_yau").is_dir() and (p / "finite_source").is_dir())
REPO = PROJECT / "calabi_yau" / "finite_temperature"
sys.path.insert(0, str(REPO))

import mpmath as mp
import numpy as np

from cy_difference import master_mesh, observables, solve_difference
from cy_geometry import Geometry, MODELS
from cy_solver import RadialProblem, diagnostics
from cy_thermo import thermal_observables


CHARGES = (1440, 0, 0, 0, 8, -6)
DECADES = (4, 8, 12)
GRID_CONFIGS = {
    "direct": {"order": 14, "width": 1.27, "depth": 105},
    "difference": {"order": 18, "width": .79, "depth": 121}
}


def build_geometry():
    # Geometry's public survey file sets a frame sign. Reorient the boundary mode
    # below by its first axion, independently of that convention.
    MODELS["D0D4"] = ((0, 3, 3, 0), CHARGES, 1, "bicubic", (0, 0, 10, 8))
    model = Geometry("D0D4", dps=70)
    orientation = np.sign(model.frame[0, 0])
    source = np.array([.07 * orientation, 0., 0., 0.])
    return model, source


def save_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def fit_amplitude(ext, exponent, left, right):
    x = np.linspace(left, right, 137)
    values, _ = ext.sample(x)
    t = np.exp(exponent * (x - values[:, 0]))
    design = np.vander(t / np.max(t), 4, increasing=True)
    coeffs, *_ = np.linalg.lstsq(design, values[:, 1] / t, rcond=None)
    return abs(float(coeffs[0]))


def legendre_coefficients(c, amplitude):
    # Legendre growing normalization and reflected coefficient (two gamma ratios).
    normal = mp.sqrt(mp.pi) * mp.gamma(1+c) / (2**c * mp.gamma(.5+c))
    reflected = 2**(-2*c-1) * mp.gamma(-.5-c) * mp.gamma(1+c) / (mp.gamma(-c)*mp.gamma(.5+c))
    entropy = (1+2*c)**2 * reflected * amplitude**2
    j_tide = c**2*(1+c)**2*normal**2/2
    return normal, entropy, j_tide


def coefficients(c, amplitude, charge_scale):
    normal, entropy, j_tide = legendre_coefficients(c, amplitude)
    target = 2*(1+2*c)*mp.tan(mp.pi*c)/(mp.pi*c**2*(1+c)**2)
    assert abs(entropy/(j_tide*amplitude**2)/target - 1) < mp.mpf("1e-42")
    return dict(s=float(entropy), N_c=float(normal), J_c=float(j_tide), H=float(target),
                theta_entropy_upper_a1_eq_2=float((entropy/2)**(1/(1-2*c))),
                theta_tide_lower_unit_probe=float((mp.sqrt(j_tide)*amplitude/charge_scale)**(1/(1-c))),
                theta_tide_lower_charge_x1e4=float((mp.sqrt(j_tide)*amplitude/(10**4*charge_scale))**(1/(1-c))),
                anomalous_over_linear_at_theta_1e_7=float(entropy*mp.mpf("1e-7")**(2*c-1)/2),
                R_ll_charge_x1e4_theta_1e_7=float(j_tide*amplitude**2*mp.mpf("1e-7")**(2*c-2)/(10**4*charge_scale)**2))


def local_horizon(model, k, horizon):
    """Evaluate the regularity condition on physical fields, never using A or s."""
    ell = horizon[0]
    point = model.mp_point + model.mp_frame * mp.matrix(horizon[1:])
    _, *covector = model.mp_vg(*point)
    metric = mp.matrix(2, 2)
    entries = model.mp_metric(*point[2:])[:4]
    for i in range(2):
        for j in range(2):
            metric[i,j] = entries[2*i+j]
    metric4 = mp.diag([1, 1, 1, 1])
    metric4[:2, :2] = metric
    metric4[2:, 2:] = metric
    gradient = mp.lu_solve(metric4, mp.matrix(covector)) / model.mp_Vstar
    dphi_du = gradient / (4*k*mp.exp(2*ell))
    dphi_norm = mp.sqrt((dphi_du.T*metric4*dphi_du)[0])
    affine_factor = (1-k)**2 / mp.sqrt(1-k*k)
    q2r = 2 * (affine_factor*dphi_norm)**2
    excess = mp.expm1(2*(ell + mp.atanh(k)))
    theta = mp.exp(mp.log(k) - mp.log1p(-k*k)/2 - mp.log1p(excess))
    return dict(excess=excess, theta=theta, Q2_Rll=q2r, grad_norm=dphi_norm,
                U=excess/(theta**2*q2r), dphi_du=list(dphi_du), metric=metric4)


def thermal_row(model, ext, source, config, method, k, predicted):
    c = model.mp_c[0]
    if method == "direct":
        thermal = RadialProblem(model, source, k, order=config["order"], width=config["width"],
                                coordinate="log_plus").solve(ext)
        outer = ext.sample(0)[1][0, 0]
        raw = thermal_observables(model, ext, thermal, 1-outer, quad_order=18, path_order=5)
    else:
        thermal, delta, v0 = solve_difference(model, source, k, ext, path_order=6)
        raw = observables(thermal, delta, v0)
    kh = mp.mpf(str(k))
    values = [mp.mpf(float(y)) for y in thermal.values[0]]
    local = local_horizon(model, kh, values)
    ds, temp = local["excess"], local["theta"]
    s = mp.mpf(predicted["s"])
    horizon_x = thermal.mesh.bounds[0]
    derivative = thermal.sample(horizon_x)[1][0, 1:]
    if method == "direct":
        derivative /= 2*k  # x = log((u+k)/(2k))
    else:
        derivative /= k  # x = log u
    independent_du = model.mp_frame * mp.matrix([mp.mpf(float(x)) for x in derivative])
    error = independent_du - mp.matrix(local["dphi_du"])
    rel_grad = mp.sqrt((error.T*local["metric"]*error)[0])/local["grad_norm"]
    dh = diagnostics(model, thermal)
    return dict(method=method, k=k, log_k=float(mp.log(kh)), log_theta=float(mp.log(temp)),
                theta=float(temp), entropy_excess=float(ds), norm_dphi_du=float(local["grad_norm"]),
                dphi_du_x1=float(local["dphi_du"][0]), dphi_du_x2=float(local["dphi_du"][1]),
                dphi_du_y1=float(local["dphi_du"][2]), dphi_du_y2=float(local["dphi_du"][3]),
                Q2_Rll=float(local["Q2_Rll"]), E_S=float(ds/(s*temp**(2*c))),
                F_excess_over_Q=raw["f_sub"], E_F=float(raw["f_sub"]/(-s*temp**(1+2*c)/(2*(1+2*c)))),
                U=float(local["U"]), horizon_derivative_relative_residual=float(rel_grad),
                max_constraint=dh["max_constraint"], ell_h=float(values[0]), nodes=len(thermal.mesh.x))


def run():
    started = perf_counter()
    mp.mp.dps = 55
    model, source = build_geometry()

    slow = model.mp_frame[:, 0] * mp.sign(model.mp_frame[0, 0])
    phi_inf = model.mp_point + mp.mpf("0.07")*slow
    vcheck = model.potential_from_sections(model.mp_point) / model.mp_Vstar - 1
    vcheck_inf = model.potential_from_sections(phi_inf) / model.mp_vg(*phi_inf)[0] - 1
    result = dict(charges=CHARGES, metric="g plus g; g = -Hess log(D)/4", source=.07,
                  point=[mp.nstr(z,30) for z in model.mp_point], boundary=[float(t) for t in phi_inf],
                  slow_eigenvector=[mp.nstr(z,27) for z in slow], D=model.volume_star, Q=model.Q,
                  exponents=[mp.nstr(z,30) for z in model.mp_c],
                  norm_gradV_over_Vstar=model.stationarity, period_potential_fractional_residual_attractor=float(abs(vcheck)),
                  period_potential_fractional_residual_boundary=float(abs(vcheck_inf)), grids={})
    rows = []
    for method, config in GRID_CONFIGS.items():
        started_grid = perf_counter()
        ks = [10.**(-d) for d in DECADES]
        if method == "difference":
            bounds = master_mesh(ks, config["width"], config["depth"])
        else:
            bounds = np.linspace(-config["depth"], 0., int(np.ceil(config["depth"]/config["width"]))+1)
        ext = RadialProblem(model, source, 0, bounds=bounds, order=config["order"], coordinate="logu").solve()
        windows = [(-76., -57.), (-67., -48.), (-80., -63.)]
        amplitudes = [fit_amplitude(ext, model.c[0], *w) for w in windows]
        amp = amplitudes[0]
        predicted = coefficients(model.mp_c[0], mp.mpf(amp), mp.sqrt(model.mp_Vstar))
        print(method, "A", amp, "s", predicted["s"], flush=True)
        for k in ks:
            row = thermal_row(model, ext, source, config, method, k, predicted)
            rows.append(row)
            print("   ", k, "entropy", row["entropy_excess"], "E_F", row["E_F"], "U", row["U"], flush=True)
        result["grids"][method] = dict(**config, collocation_nodes=len(ext.mesh.x),
            logu_amplitude_windows=windows, amplitude_estimates=amplitudes, amplitude=amp,
            normalized_extremal_constraint=diagnostics(model, ext)["max_constraint"],
            extremal_equation_residual=ext.newton_residual, **predicted, runtime_s=perf_counter()-started_grid)
    with (HERE/"thermal.csv").open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    result["runtime_s"] = perf_counter() - started
    save_json(HERE/"geometry_and_limits.json", result)
    print("seconds", result["runtime_s"], flush=True)


if __name__ == "__main__":
    run()
