"""Coefficient-level convergence check of the finite-source extraction.

For one production series (48 temperatures), recompute every thermal point on a finer
collocation grid (n+32 intervals) with more digits (110) and a tighter Newton tolerance,
then refit both series with the primary fits and compare the extracted coefficients.
The production pointwise errors are also propagated through the regression weights:
|delta C_F| <= ||w||_1 * max_i |F_prod,i - F_hi,i| over the fitted temperatures.

Usage: python -I validate_series.py <key>      e.g. delayed_diagonal_0.05
Writes ./data/<key>_hi.jsonl (resumable) and ./data/<key>_validation.json.
"""
import csv
import json
import sys
from pathlib import Path

# Production modules and their vendored dependencies are read-only.
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
PROD = HERE.parent / "production"
sys.path.insert(0, str(PROD))
from thermal import solve, append_jsonl, arb, ctx, astr  # noqa: E402
from extraction import fit, read_rows  # noqa: E402

DN, DPS, TOL = 32, 110, "1e-75"
PRIMARY = dict(p=27, hi="0.06", logstop=9)  # production primary fit (summarize.py, base (27, 9, '0.06'))

key = sys.argv[1]
prod_rows = read_rows(PROD / "data" / f"{key}.jsonl")
assert len(prod_rows) == 48, len(prod_rows)
out = HERE / "data" / f"{key}_hi.jsonl"
out.parent.mkdir(exist_ok=True)
done = {r["index"] for r in read_rows(out)} if out.exists() else set()

for r in prod_rows:
    if r["index"] in done:
        continue
    ctx.dps = DPS
    attempts = []
    for dn in (DN, 48):
        try:
            res, _ = solve(r["model"], r["k"], r["source"], n=r["n"] + dn,
                           dps=DPS, tol=TOL, target_theta=r["theta_target"])
            break
        except (RuntimeError, ZeroDivisionError) as exc:
            if isinstance(exc, RuntimeError) and "Newton failed" not in str(exc):
                raise
            failure = dict(key=key, index=r["index"], n=r["n"] + dn,
                           dn=dn, dps=DPS, tol=TOL, error=repr(exc))
            attempts.append(failure)
            append_jsonl(HERE / "data" / f"{key}_retries.jsonl", failure)
            print("CONVERGENCE FAILURE", json.dumps(failure), flush=True)
            if dn == 48:
                raise
    res.update(index=r["index"], theta_target=r["theta_target"],
               n_production=r["n"], dps_production=r["dps"],
               refinement_dn=dn, newton_tol=TOL, failed_attempts=attempts)
    append_jsonl(out, res)
    print(key, r["index"], "n", res["n"], "s", round(res["seconds"], 1), flush=True)

hi_rows = read_rows(out)
assert [r["index"] for r in hi_rows] == [r["index"] for r in prod_rows]

ctx.dps = 160
pointwise = []
for a, b in zip(prod_rows, hi_rows):
    pointwise.append(dict(
        index=a["index"], theta=a["theta"],
        dF=astr(abs(arb(a["F"]) - arb(b["F"])), 60),
        dS=astr(abs(arb(a["S"]) - arb(b["S"])), 60),
        dtheta=astr(abs(arb(a["theta"]) - arb(b["theta"])), 60),
        constraint_hi=b["constraint_max"], firstlaw_hi=b["firstlaw_residual"]))

theta_max = arb(PRIMARY["hi"])
fitted = [p for p in pointwise
          if arb(p["theta"]).mid() <= theta_max * (1 + arb("1e-70"))
          and arb(p["theta"]).mid() >= arb("0.001") * (1 - arb("1e-70"))]
assert len(fitted) == 42, len(fitted)
max_dF = max(arb(p["dF"]) for p in fitted)
max_dS = max(arb(p["dS"]) for p in fitted)

fits = {}
# The bound is for fixed regression abscissae. Measure separately the tiny
# effect of the solved temperatures differing from their common targets.
fixed_rows = [dict(b, theta=a["theta"]) for a, b in zip(prod_rows, hi_rows)]
for label, rows in [("production", prod_rows), ("high", hi_rows),
                    ("high_fixed_theta", fixed_rows)]:
    for ch in ["F", "S"]:
        f = fit(rows, PRIMARY["p"], PRIMARY["hi"], channel=ch, logstop=PRIMARY["logstop"])
        assert f is not None and f["points"] == 42
        fits[f"{label}_{ch}"] = dict(C=f["C_equivalent"], L1_gain=f["L1_noise_gain"],
                                    points=f["points"], columns=f["columns"])

c_pred = None
with open(PROD / "data" / "coefficients.csv", encoding="utf-8") as fh:
    for row in csv.DictReader(fh):
        if row.get("key", "").strip('"') == key:
            c_pred = row.get("C_predicted")
ctx.dps = 160
assert c_pred is not None, f"Missing prediction for {key}"
cp = arb(fits["production_F"]["C"])
ch_ = arb(fits["high_F"]["C"])
sp = arb(fits["production_S"]["C"])
sh = arb(fits["high_S"]["C"])
summary = dict(
    key=key, refinement=dict(dn=DN, dps=DPS, newton_tol=TOL),
    points=len(pointwise), fitted_points=len(fitted),
    max_dF_fitted=astr(max_dF, 25), max_dS_fitted=astr(max_dS, 25),
    max_dtheta_fitted=astr(max(arb(p["dtheta"]) for p in fitted), 25),
    C_F_production=fits["production_F"]["C"], C_F_high=fits["high_F"]["C"],
    abs_change_C_F=astr(abs(cp - ch_), 25),
    rel_change_C_F=(astr(abs(cp - ch_) / abs(ch_), 25) if abs(ch_) > 0 else None),
    L1_gain_F=fits["production_F"]["L1_gain"],
    propagated_bound_C_F=astr(arb(fits["production_F"]["L1_gain"]) * max_dF, 25),
    C_S_production=fits["production_S"]["C"], C_S_high=fits["high_S"]["C"],
    abs_change_C_S=astr(abs(sp - sh), 25),
    rel_change_C_S=(astr(abs(sp - sh) / abs(sh), 25) if abs(sh) > 0 else None),
    L1_gain_S=fits["production_S"]["L1_gain"],
    propagated_bound_C_S=astr(arb(fits["production_S"]["L1_gain"]) * max_dS, 25),
    C_predicted=c_pred,
    rel_discrepancy_high_vs_pred=(astr(abs(ch_ - arb(c_pred)) / abs(arb(c_pred)), 25)
                                  if c_pred and abs(arb(c_pred)) > 0 else None),
    abs_C_F_high=astr(abs(ch_), 25),
    retried_indices=[r["index"] for r in hi_rows if r.get("failed_attempts")],
    max_constraint_hi=astr(max(abs(arb(r["constraint_max"])) for r in hi_rows), 25),
    max_firstlaw_hi=astr(max(abs(arb(r["firstlaw_residual"])) for r in hi_rows), 25),
    fits=fits,
    pointwise=pointwise)
for channel, delta in [("F", max_dF), ("S", max_dS)]:
    prod = arb(fits[f"production_{channel}"]["C"])
    high = arb(fits[f"high_{channel}"]["C"])
    fixed = arb(fits[f"high_fixed_theta_{channel}"]["C"])
    bound = arb(fits[f"production_{channel}"]["L1_gain"]) * delta
    summary[f"fixed_theta_change_C_{channel}"] = astr(abs(prod - fixed), 25)
    summary[f"temperature_grid_effect_C_{channel}"] = astr(abs(high - fixed), 25)
    summary[f"fixed_theta_bound_holds_{channel}"] = bool(abs(prod - fixed) <= bound)
(HERE / "data" / f"{key}_validation.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
print(json.dumps({k: v for k, v in summary.items() if k != "pointwise"}, indent=2), flush=True)
