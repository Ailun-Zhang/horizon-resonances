"""Locate warm-edge crossings of the specified relative-error criteria."""
import sys
from pathlib import Path
from time import perf_counter

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from verify_n1 import build_geometry, coefficients, fit_amplitude, save_json, thermal_row

import mpmath as mp
import numpy as np
from scipy.optimize import brentq
from cy_solver import RadialProblem


def run():
    start = perf_counter()
    mp.mp.dps = 55
    model, source = build_geometry()
    outputs = []
    for order, width, depth in ((12,1.4,105), (16,.86,118)):
        config = dict(order=order,width=width)
        ext = RadialProblem(model, source, 0, order=order, width=width, depth=depth,
                            coordinate="logu").solve()
        amp = fit_amplitude(ext, model.c[0], -76., -57.)
        pred = coefficients(model.mp_c[0], mp.mpf(amp), mp.sqrt(model.mp_Vstar))
        cache = {}

        def calculate(decade):
            if decade not in cache:
                cache[decade] = thermal_row(model, ext, source, config, "direct", 10.**decade, pred)
            return cache[decade]

        # Check the connected component containing the coldest requested k.
        log_grid = np.linspace(-12.,-4.,17)
        grid_results = [calculate(x) for x in log_grid]
        for name, target in (("E_S",1.), ("E_F",1.), ("U",pred["H"])):
            for tolerance in (.01,.001):
                residual = [abs(row[name]/target-1)-tolerance for row in grid_results]
                crossings = np.flatnonzero(np.sign(residual[:-1]) != np.sign(residual[1:]))
                if len(crossings) != 1 or residual[0] > 0:
                    raise RuntimeError(f"Unexpected crossings in {name}, tolerance {tolerance}: {residual}")
                i = crossings[0]
                def criterion(log_k):
                    return abs(calculate(log_k)[name]/target-1)-tolerance
                log_root = brentq(criterion, log_grid[i], log_grid[i+1], xtol=1e-8)
                row = calculate(log_root)
                outputs.append(dict(order=order, width=width, extremal_logu_cutoff=-depth, observable=name,
                                    relative_tolerance=tolerance, k=row["k"], theta=row["theta"],
                                    k_scan_bracket=[10.**log_grid[i],10.**log_grid[i+1]],
                                    fractional_error_at_root=row[name]/target-1))
        print("order", order, "temperatures", len(cache), flush=True)
    save_json(HERE/"temperature_windows.json", dict(crossings=outputs,
             scan_log10k=[-12,-4], scan_interval_dex=.5, runtime_s=perf_counter()-start))


if __name__ == "__main__":
    run()
