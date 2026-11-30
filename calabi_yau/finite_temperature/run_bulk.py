"""Generate the independent extremal and finite-temperature Calabi-Yau data."""

import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import csv
import json
from pathlib import Path
from time import perf_counter

import mpmath as mp
import numpy as np
from scipy.special import gamma

from cy_geometry import Geometry, MODELS, REPOSITORY
from cy_solver import (RadialProblem, diagnostics, exp_source, extremal_observables,
                       family_direction, kinetic, log_source)
from cy_thermo import thermal_observables


ROOT = Path(__file__).resolve().parent
EPSILONS = (.0025, .005, .01, .02, .05, .1)
GRIDS = {
    "main": dict(order=20, width=1.0, depth=105, quad_order=14, path_order=3),
    "fine": dict(order=22, width=.8, depth=112, quad_order=20, path_order=5),
}


def write_json(path, payload):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(payload, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    tmp.replace(path)


def kernel(c):
    alpha = gamma(2*c+1)/(2**c*gamma(c+1)**2)
    r = gamma(-c-.5)*gamma(c+1)/(2**(2*c+1)*gamma(-c)*gamma(c+.5))
    return float(alpha), float(r)


def sources(model, epsilons=EPSILONS):
    e, quad = family_direction(model)
    generic = model.inverse@(model.generic-model.point)
    out = {"generic": (generic, log_source(model, generic), None)}
    for eps in epsilons:
        out[f"eps{eps:g}"] = (exp_source(model, eps*e), eps*e, eps)
    out["RN"] = (np.zeros(4), np.zeros(4), 0.)
    return out, e, quad


def exterior_comparison(model, sol):
    path = REPOSITORY / "calabi_yau/survey/flows" / f"{model.stem}_flow_65.csv"
    rows = np.genfromtxt(path, delimiter=",", names=True)
    s = rows["s"]
    x = -np.logaddexp(0, s)
    q, qx = sol.sample(x)
    scalars = model.point+q[:, 1:]@model.frame.T
    w = q[:, 0]+np.logaddexp(0, -s)
    kphi = kinetic(model, q, qx)-qx[:, 0]**2
    log_tidal = np.log(kphi)+4*np.log1p(-np.exp(x))-2*x
    public = np.column_stack([rows[label] for label in ("x1", "x2", "y1", "y2")])
    fit = (s >= 0) & (s <= 60)
    out = np.column_stack((s, x, x-q[:, 0], w, scalars, q[:, 1:], log_tidal))
    change = dict(max_abs_scalar_difference_dilated_0_to_60=
                  float(np.max(abs(scalars[fit]-model.dilation*public[fit]))),
                  max_abs_log_radius_difference_0_to_60=
                  float(np.max(abs(w[fit]-rows["w"][fit]))))
    return out, change


def check_potential(model):
    with mp.workdps(50):
        relative = []
        for w in (0., .4, 1., -1.):
            delta = w*(model.generic-model.point)
            rr = model.potential(delta[None, :])[0][0]+1
            direct = model.potential_from_sections(model.mp_point+mp.matrix(delta))
            relative.append(float(abs(rr-direct/model.mp_Vstar)))
    return relative


def describe(model, name, source, e, quad, params, ex, sections):
    src, tangent, epsilon = source
    c = model.c[0]
    alpha, response = kernel(c)
    a = ex["A"]
    return dict(model=model.model, source=name, epsilon=epsilon, grid=params, Q=model.Q,
                Q2=model.Q**2, Vstar_sections_max_rel=sections,
                attractor_stationarity_rel=model.stationarity,
                charges=model.charges, point=model.point.tolist(),
                phi_infinity=(model.point+model.frame@src).tolist(),
                generic_undilated=model.generic_undilated.tolist(),
                eigframe_columns=model.frame.tolist(), c=model.c.tolist(),
                direction=e.tolist(), quad_A=float(e@quad@e),
                xi_tangent_modes=tangent.tolist(), xi_affine_modes=src.tolist(),
                alpha=alpha, response=response, ext=ex,
                C_Snorm_pred=(2*c+1)**2*response*a*a,
                C_FoverQ_pred=-(2*c+1)*response*a*a/2)


def run(model_name, grid, only, max_decade, count, cold):
    params = GRIDS[grid]
    model = Geometry(model_name)
    c = model.c[0]
    alpha, _ = kernel(c)
    cases, e, quad = sources(model)
    sections = check_potential(model)
    archive = ROOT/"data"
    archive.mkdir(exist_ok=True)
    grid_params = {key: params[key] for key in ("order", "width", "depth")}
    for source_name in only or tuple(cases)[:-1]:
        time = perf_counter()
        src, tangent, _ = cases[source_name]
        ext = RadialProblem(model, src, 0, **grid_params).solve()
        if source_name != "RN":
            ex, ext_data = extremal_observables(model, ext)
        else:
            ex = dict(A=0., m_ext_over_Q=1., mass_over_Q=1.)
            ext_data = None
        ex.update(diagnostics(model, ext))
        ex["newton_residual"] = ext.newton_residual
        ex["nodes"] = len(ext.mesh.x)
        if grid == "main" and source_name == "generic":
            ext_profile, compare = exterior_comparison(model, ext)
            ex.update(compare)
            np.savetxt(archive/f"{model_name}_extremal_profile.csv", ext_profile,
                       delimiter=",", comments="",
                       header="s_F12,logu,logz,log_R_over_Q,x1,x2,y1,y2,mode0,mode1,mode2,mode3,log_minus_Q2_Rpp_over_R")
        if grid == "main" and ext_data is not None:
            np.savetxt(archive/f"{model_name}_{source_name}_throat.csv", ext_data,
                       delimiter=",", comments="", header="logu,log_r_over_Q,logz,ell,mode0,mode1,mode2,mode3,dell_dlogu,dmode0_dlogu,dmode1_dlogu,dmode2_dlogu,dmode3_dlogu,log_minus_Q2_Rpp_over_R,rescaled_slow")
        a = ex["A"]
        run_info = describe(model, source_name, cases[source_name], e, quad, params, ex, sections)
        print(model_name, source_name, grid, "xi", tangent[0], "A", a,
              "tidal", ex.get("tidal", [{}])[1:2], flush=True)
        rows = []
        ks = np.geomspace(1e-3, 10.**(-max_decade), count)
        if cold and source_name in ("generic", "eps0.05", "eps0.1"):
            ks = np.r_[ks, 1e-15, 1e-16]
        for k in ks:
            th = RadialProblem(model, src, float(k), **grid_params).solve(ext)
            row = thermal_observables(model, ext, th, ex["mass_over_Q"],
                                      params["quad_order"], params["path_order"])
            row.update(diagnostics(model, th))
            row.update(nodes=len(th.mesh.x), newton_steps=th.newton_steps,
                       newton_residual=th.newton_residual, cold_probe=bool(k < ks[count-1]))
            if a:
                row["horizon_ratio"] = row["mode_h"][0]*alpha/(a*k**c)
            rows.append(row)
        run_info["thermal"] = rows
        tag = archive/f"{model_name}_{source_name}_{grid}"
        write_json(Path(str(tag)+".json"), run_info)
        with Path(str(tag)+".csv").open("w", newline="", encoding="utf-8") as stream:
            flattened = [{**{key: val for key, val in row.items() if key != "mode_h"},
                          **{f"horizon_mode{i}": v for i, v in enumerate(row["mode_h"])}}
                         for row in rows]
            writer = csv.DictWriter(stream, fieldnames=flattened[0].keys())
            writer.writeheader()
            writer.writerows(flattened)
        print(f"  {count} core temperatures, total {len(rows)} points, "
              f"max constraint {max(row['max_constraint'] for row in rows):.2e}, "
              f"seconds {perf_counter()-time:.1f}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=MODELS)
    parser.add_argument("--grid", choices=GRIDS, default="main")
    parser.add_argument("--source", action="append")
    parser.add_argument("--max-decade", type=float, default=14)
    parser.add_argument("--count", type=int, default=56)
    parser.add_argument("--cold", action="store_true")
    args = parser.parse_args()
    run(args.model, args.grid, args.source, args.max_decade, args.count, args.cold)


if __name__ == "__main__":
    main()
