"""Read-back checks of completed runs, without dumping large JSONL files."""
import csv
import hashlib
import json
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 160
ROOT = Path(__file__).resolve().parent
PROD = ROOT.parent / "production"
KEYS = ["delayed_diagonal_0.05", "delayed_diagonal_0.3", "exp_axis_0.3",
        "exp_generic_0.02", "t3_axis_0.3"]
D = Decimal


def rows(path):
    result = {}
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            if line.strip():
                item = json.loads(line)
                result[item["index"]] = item
    return result


def main():
    before = json.loads((ROOT / "production_hashes_before.json").read_text(encoding="utf-8-sig"))
    hashes = [{"file": entry["file"],
               "sha256": hashlib.sha256((PROD / entry["file"].replace("\\", "/")).read_bytes()).hexdigest().upper(),
               "unchanged": hashlib.sha256((PROD / entry["file"].replace("\\", "/")).read_bytes()).hexdigest().upper() == entry["sha256"]}
              for entry in before]
    assert all(h["unchanged"] for h in hashes), "Production input changed during validation"
    with (PROD / "data/coefficients.csv").open(encoding="utf-8") as fh:
        csv_rows = {row["key"]: row for row in csv.DictReader(fh)}
    checks = []
    for key in KEYS:
        prod = rows(PROD / "data" / f"{key}.jsonl")
        hi = rows(ROOT / "data" / f"{key}_hi.jsonl")
        summary = json.loads((ROOT / "data" / f"{key}_validation.json").read_text())
        assert sorted(prod) == sorted(hi) == list(range(48))
        assert summary["points"] == 48 and summary["fitted_points"] == 42
        assert D(summary["C_F_production"]) == D(csv_rows[key]["C_F"])
        assert D(summary["C_S_production"]) == D(csv_rows[key]["C_from_S"])
        assert D(summary["C_predicted"]) == D(csv_rows[key]["C_predicted"])
        for i in hi:
            a, b = prod[i], hi[i]
            assert a["model"] == b["model"]
            assert a["theta_target"] == b["theta_target"]
            assert all(abs(D(x) - D(y)) < D("1e-100") for x, y in zip(a["source"], b["source"]))
            assert len(a["source"]) == len(b["source"])
            assert b["n"] - a["n"] == b["refinement_dn"] in (32, 48)
            assert b["dps"] == 110 and b["newton_tol"] == "1e-75"
            assert D(b["newton_step"]) < D("1e-75")
            assert abs(D(b["constraint_max"])) < D("1e-50")
            assert abs(D(b["firstlaw_residual"])) < D("1e-46")
        for channel in ("F", "S"):
            assert summary[f"fixed_theta_bound_holds_{channel}"]
            p = D(summary[f"C_{channel}_production"])
            h = D(summary[f"C_{channel}_high"])
            change = abs(p-h)
            saved = D(summary[f"abs_change_C_{channel}"])
            assert abs(saved-change) <= abs(change)*D("1e-23")
            fitted_indices = [i for i, row in prod.items()
                              if D("0.001")*(1-D("1e-70")) <= D(row["theta"]) <= D("0.06")*(1+D("1e-70"))]
            assert len(fitted_indices) == 42
            max_delta = max(abs(D(prod[i][channel])-D(hi[i][channel])) for i in fitted_indices)
            saved_delta = D(summary[f"max_d{channel}_fitted"])
            assert abs(saved_delta-max_delta) <= max_delta*D("1e-23")
            bound = max_delta*D(summary[f"L1_gain_{channel}"])
            assert abs(D(summary[f"propagated_bound_C_{channel}"])-bound) <= bound*D("1e-23")
            assert summary["fits"][f"production_{channel}"]["columns"] == (37 if channel == "F" else 36)
        checks.append({"key": key, "points": len(hi), "fitted_points": summary["fitted_points"],
                       "production_coefficients_match_csv": True,
                       "metadata_newton_and_resolution_checks": True,
                       "decimal_arithmetic_and_bounds": True,
                       "n_range": [min(r["n"] for r in hi.values()), max(r["n"] for r in hi.values())],
                       "retried_indices": summary["retried_indices"]})
    all_ratios = {key: abs(D(row["C_F"])-D(row["C_predicted"]))/abs(D(row["C_predicted"]))
                  for key, row in csv_rows.items() if D(row["C_predicted"]) != 0}
    worst = max(all_ratios, key=all_ratios.get)
    result = {"status": "PASS", "checks": checks, "production_files": hashes,
              "production_source_count": len(csv_rows), "production_worst_key": worst,
              "production_max_relative_discrepancy": str(all_ratios[worst])}
    (ROOT / "data/readback_audit.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps({k: v for k, v in result.items() if k != "production_files"}, indent=2))


if __name__ == "__main__":
    main()
