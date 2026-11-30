"""Generate thermal data from an independent, differential ADM calculation."""

import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import argparse
import csv
from time import perf_counter

import numpy as np

from cy_difference import master_mesh, observables, solve_difference
from cy_geometry import Geometry, MODELS
from cy_solver import RadialProblem, diagnostics, extremal_observables
from run_bulk import EPSILONS, ROOT, check_potential, describe, kernel, sources, write_json


LIMIT_EPSILONS = (.000025, .00025)
GRIDS = {
    "matched": dict(order=18, width=1.0, depth=105, path_order=4),
    "matched_fine": dict(order=22, width=.59, depth=113, path_order=6),
}


def run(model_name, names, grid, max_decade=18, count=51, cold=True, start_decade=3):
    model = Geometry(model_name)
    cases, e, quad = sources(model, EPSILONS+LIMIT_EPSILONS)
    params = GRIDS[grid]
    c = model.c[0]
    alpha, _ = kernel(c)
    sections = check_potential(model)
    original = ROOT/"data"
    original.mkdir(exist_ok=True)
    for name in names or ["generic", *(f"eps{x:g}" for x in EPSILONS)]:
        time = perf_counter()
        ks = np.geomspace(10.**(-start_decade), 10.**(-max_decade), count)
        if cold and name in ("generic", "eps0.05", "eps0.1"):
            ks = np.r_[ks, 1e-20, 1e-22, 1e-24]
        mesh = master_mesh(ks, params["width"], params["depth"])
        source = cases[name][0]
        ext = RadialProblem(model, source, 0, order=params["order"], bounds=mesh,
                            coordinate="logu").solve()
        extras, _ = extremal_observables(model, ext)
        extras.update(diagnostics(model, ext))
        extras["newton_residual"] = ext.newton_residual
        extras["nodes"] = len(ext.mesh.x)
        a = extras["A"]
        meta = describe(model, name, cases[name], e, quad, params, extras, sections)
        print(model_name, name, grid, "A", a, "points", len(ks), flush=True)
        rows = []
        for j, k in enumerate(ks):
            sol, delta, v0 = solve_difference(model, source, float(k), ext, params["path_order"])
            row = observables(sol, delta, v0)
            row.update(diagnostics(model, sol))
            row.update(nodes=len(sol.mesh.x), newton_steps=sol.newton_steps,
                       newton_residual=sol.newton_residual, cold_probe=j >= count,
                       horizon_ratio=row["mode_h"][0]*alpha/(a*k**c))
            rows.append(row)
        meta["thermal"] = rows
        path = original/f"{model_name}_{name}_{grid}"
        write_json(original/f"{path.name}.json", meta)
        with (original/f"{path.name}.csv").open("w", newline="", encoding="utf-8") as handle:
            flattened = [{**{key: val for key, val in row.items() if key != "mode_h"},
                          **{f"horizon_mode{i}": v for i, v in enumerate(row["mode_h"])}}
                         for row in rows]
            writer = csv.DictWriter(handle, fieldnames=flattened[0].keys())
            writer.writeheader()
            writer.writerows(flattened)
        print(f"  {count} core temperatures, max constraint "
              f"{max(row['max_constraint'] for row in rows):.2e}, "
              f"seconds {perf_counter()-time:.1f}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=MODELS)
    parser.add_argument("--source", action="append")
    parser.add_argument("--grid", default="matched", choices=GRIDS)
    parser.add_argument("--count", type=int, default=51)
    parser.add_argument("--max-decade", type=float, default=18)
    parser.add_argument("--start-decade", type=float, default=3)
    parser.add_argument("--no-cold", action="store_true")
    args = parser.parse_args()
    run(args.model, args.source, args.grid, args.max_decade, args.count, not args.no_cold,
        args.start_decade)


if __name__ == "__main__":
    main()
