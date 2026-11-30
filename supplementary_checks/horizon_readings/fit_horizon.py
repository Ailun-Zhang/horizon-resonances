"""Fit the logarithmic coefficient of the archived fast horizon scalar."""
import argparse
import csv
import json
from pathlib import Path

import mpmath as mp


HERE = Path(__file__).resolve().parent
FITS = (
    ("central", "0.025", 4),
    ("cooler", "0.020", 4),
    ("warmer", "0.035", 4),
    ("higher", "0.025", 5),
)


def fast_component(row):
    field = list(map(mp.mpf, row["horizon"]))
    if row["model"] != "t3":
        return field[-1]

    # The vertical component of the hyperbolic logarithm at (0,1).
    # The length rescaling sqrt(3)/2 gives an orthonormal component.
    x, y = field
    excess = (x*x + (y-1)**2) / (2*y)
    distance = 2*mp.asinh(mp.sqrt(excess/2))
    vertical = (x*x + (y-1)*(y+1))/(2*y)
    sinc = distance / mp.sinh(distance) if distance else 1
    return mp.sqrt(3)*vertical*sinc/2


def observations(path):
    latest = {}
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            assert row.get("status", "converged") == "converged"
            k = mp.mpf(row["k"])
            latest[row["index"]] = (k, fast_component(row)/k**2)
    assert set(latest) == set(range(48))
    points = [latest[i] for i in range(48)]
    return points


def fit(points, cutoff, order):
    design, data = [], []
    for k, val in points:
        if k <= mp.mpf(cutoff):
            t = mp.log(k)
            terms = [1, t] + [k**j*t**p for j in range(1, order+1) for p in range(3)]
            design.append(terms)
            data.append(val)
    a = mp.matrix(design)
    scaling = [mp.norm(a[:, j]) for j in range(a.cols)]
    for j, scale in enumerate(scaling):
        a[:, j] /= scale
    coeffs, residual = mp.qr_solve(a, mp.matrix(data))
    return coeffs[1]/scaling[1], residual/mp.sqrt(len(data)), len(data)


def write_table(filename, rows):
    with (HERE/filename).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        for row in rows:
            writer.writerow({k: mp.nstr(v, 38) if isinstance(v, mp.mpf) else v
                             for k, v in row.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path,
                        default=next(p for p in HERE.parents if (p / "calabi_yau").is_dir() and (p / "finite_source").is_dir()))
    args = parser.parse_args()
    mp.mp.dps = 90
    folder = args.repo/"finite_source"/"production"/"data"
    validation = args.repo/"finite_source"/"coefficient_validation"/"data"
    with (folder/"coefficients.csv").open(encoding="utf-8") as stream:
        sources = list(csv.DictReader(stream))
    central_rows, fit_rows = [], []
    for source in sources:
        name = source["key"]
        points = observations(folder/(name+".jsonl"))
        cf = mp.mpf(source["C_F"])
        pred = mp.mpf(source["C_predicted"])
        slopes = []
        for label, upper, order in FITS:
            slope, rms, n = fit(points, upper, order)
            slopes.append(slope)
            fit_rows.append(dict(source=name, fit=label, k_max=upper, max_j=order,
                                 points=n, D_h=slope, minus_D_squared=-slope**2,
                                 rms=rms))
        d = slopes[0]
        max_delta = max(abs(y-d) for y in slopes[1:])
        max_delta_c = max(abs(y*y-d*d) for y in slopes[1:])
        refined = validation/(name+"_hi.jsonl")
        mesh_delta = ""
        if refined.is_file():
            higher, _, _ = fit(observations(refined), FITS[0][1], FITS[0][2])
            mesh_delta = abs(higher-d)
        central_rows.append(dict(source=name, points=fit_rows[-4]["points"], Q=1,
                                 D_h=d, D_window_abs=max_delta,
                                 D_mesh_abs=mesh_delta, minus_Q_D_squared=-d*d,
                                 C_h_window_abs=max_delta_c, stored_C_F=cf,
                                 stored_C_F_error=mp.mpf(source["error_estimate"]),
                                 stored_extremal_prediction=pred,
                                 comparison_abs=abs(-d*d-cf),
                                 comparison_fraction=-d*d/cf-1 if pred else ""))
    write_table("central.csv", central_rows)
    write_table("fit_variations.csv", fit_rows)
    print(f"{len(central_rows)} sources, {len(fit_rows)} fits, "
          f"{sum(r['D_mesh_abs'] != '' for r in central_rows)} refined series")
    for row in central_rows:
        if row["source"] in ("exp_axis_0.2", "exp_generic_0.2",
                             "delayed_diagonal_0.2", "delayed_diagonal_0.05"):
            print(row["source"], mp.nstr(row["D_h"], 14),
                  mp.nstr(row["comparison_fraction"], 7))


if __name__ == "__main__":
    main()
