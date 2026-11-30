"""Reproduce the nonlinear marginal heat/tide ratio, with two independent meshes."""
import csv
import sys
from pathlib import Path
from time import perf_counter

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from exterior import BoundaryProblem, Potential


def write_csv(name, rows):
    with (HERE / name).open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main():
    start = perf_counter()
    model = Potential(power=4, coefficient=1/3, source=0.4)
    grids = {"coarse": (12, 110, 1.50), "fine": (16, 65, 1.35)}
    central, samples = [], []
    for L in (40, 100, 300, 1000, 10000):
        for label, grid in grids.items():
            result = BoundaryProblem(L, model, *grid).solve()
            row = {"L": L, "grid": label, **result}
            central.append(row)
        # Four additional fine-grid exteriors provide an independent
        # five-point derivative of the EXCESS. The common 1/(12 h)
        # cancels between d(excess)/dL and d(log theta)/dL.
        dL = L * .001
        diff = {}
        for multiple in (-2, -1, 1, 2):
            shifted = L + multiple*dL
            solution = BoundaryProblem(shifted, model, *grids["fine"]).solve()
            samples.append({"L_center": L, "multiple": multiple, "dL": dL,
                            "actual_L": shifted, "log_theta": solution["log_theta"],
                            "relative_entropy": solution["relative_entropy"]})
            diff[multiple] = solution
        def estimate(field):
            return ((diff[-2][field] - diff[2][field]) +
                    8*(diff[1][field] - diff[-1][field]))
        heat_fd = estimate("relative_entropy")/estimate("log_theta")
        def centered_heat(multiple):
            upper, lower = diff[multiple], diff[-multiple]
            return ((upper["relative_entropy"] - lower["relative_entropy"])
                    / (upper["log_theta"] - lower["log_theta"])
                    / central[-1]["scaled_ricci"])
        for multiple in (1, 2):
            key = f"heat_tide_centered_{multiple}e-3L"
            central[-2][key] = ""
            central[-1][key] = centered_heat(multiple)
        central[-2]["heat_tide_fivepoint"] = ""
        central[-1]["heat_tide_fivepoint"] = heat_fd / central[-1]["scaled_ricci"]
        print(f"L={L:5d}  coarse {central[-2]['heat_tide']:.10f}  "
              f"fine {central[-1]['heat_tide']:.10f}  "
              f"five-point {central[-1]['heat_tide_fivepoint']:.10f}")
    write_csv("thermal.csv", central)
    write_csv("difference_samples.csv", samples)
    print(f"Elapsed {perf_counter()-start:.2f} s")


if __name__ == "__main__":
    main()


