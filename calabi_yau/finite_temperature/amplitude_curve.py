"""Nonlinear extremal amplitude A_c(eps) along the finite-temperature source family, on a dense grid (for the paper figure).

For each model the source family is Phi_inf = Exp_p(eps * e) with the fixed unit direction e of run_bulk.sources;
the linear slow component is xi_c = eps * e[0]. Only extremal (k = 0) exteriors are solved, with the "main" grid of
run_bulk.py. Output: data/amplitude_curve.csv with columns model, eps, xi_c, A_c, A_over_xi, ratio_pred_to_linear
(= (A_c/xi_c)^2, the factor by which the nonlinear prediction for the T^{2c} coefficient exceeds the linear one).
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import csv
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from cy_geometry import Geometry  # noqa: E402
from cy_solver import RadialProblem, exp_source, extremal_observables, family_direction  # noqa: E402

GRID = dict(order=20, width=1.0, depth=105)
EPS = np.geomspace(1e-5, 0.12, 40)
# the eight values of the thermal series, so that the curve passes exactly through the plotted points
EPS = np.unique(np.r_[EPS, [2.5e-5, 2.5e-4, 0.0025, 0.005, 0.01, 0.02, 0.05, 0.1]])

rows = []
for name in ("18-U", "B-U"):
    model = Geometry(name)
    e, _ = family_direction(model)
    for eps in EPS:
        src = exp_source(model, eps * e)
        ext = RadialProblem(model, src, 0, **GRID).solve()
        ex, _ = extremal_observables(model, ext)
        xi = eps * e[0]
        a = ex["A"]
        spread = float(np.ptp(ex["amplitude_estimates"][1:]) / abs(a))
        rows.append(dict(model=name, eps=f"{eps:.10g}", xi_c=f"{xi:.12g}", A_c=f"{a:.15g}",
                         A_over_xi=f"{a / xi:.15g}", ratio_pred_to_linear=f"{(a / xi) ** 2:.15g}",
                         window_spread=f"{spread:.3g}"))
        print(name, f"eps={eps:.4g}", f"A/xi={a / xi:.12f}", f"spread={spread:.1e}", flush=True)

out = ROOT / "data" / "amplitude_curve.csv"
with out.open("w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)
print("wrote", out.relative_to(ROOT).as_posix())
