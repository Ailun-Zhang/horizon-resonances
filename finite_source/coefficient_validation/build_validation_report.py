"""Build the requested English report from audited, completed summaries."""
import json
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 160
ROOT = Path(__file__).resolve().parent
KEYS = ["delayed_diagonal_0.05", "delayed_diagonal_0.3", "exp_axis_0.3",
        "exp_generic_0.02", "t3_axis_0.3"]
D = Decimal


def fmt(value, digits=6):
    if value is None:
        return "undefined"
    value = D(value)
    if not value:
        return "0"
    return format(value, f".{digits-1}e")


def table(headers, data):
    headers = [cell.replace("|", "\\|") for cell in headers]
    data = [[cell.replace("|", "\\|") for cell in row] for row in data]
    return "\n".join(["| " + " | ".join(headers) + " |",
                       "| " + " | ".join(["---"]*len(headers)) + " |"] +
                      ["| " + " | ".join(row) + " |" for row in data])


def main():
    audit = json.loads((ROOT / "data/readback_audit.json").read_text())
    assert audit["status"] == "PASS"
    summaries = [json.loads((ROOT / "data" / f"{key}_validation.json").read_text()) for key in KEYS]
    nonzero = [s for s in summaries if D(s["C_predicted"])]
    worst = max(nonzero, key=lambda s: D(s["rel_discrepancy_high_vs_pred"]))
    max_change = max(D(s["rel_change_C_F"]) for s in nonzero)
    max_bound = max(D(s["propagated_bound_C_F"])/abs(D(s["C_predicted"])) for s in nonzero)
    confirmed = all(D(s["rel_discrepancy_high_vs_pred"]) +
                    D(s["propagated_bound_C_F"])/abs(D(s["C_predicted"])) <= D("1.3e-8")
                    for s in nonzero)
    verdict = "Yes" if confirmed else "No"
    retry_count = sum(len(s["retried_indices"]) for s in summaries)
    zero_grid = all(D(s["max_dtheta_fitted"]) == 0 and
                    D(s["temperature_grid_effect_C_F"]) == 0 and
                    D(s["temperature_grid_effect_C_S"]) == 0 for s in summaries)
    grid_statement = (
        "Production and refined temperatures agree at the stored precision; the fixed-temperature refits reproduce both channels' coefficients through all 60 saved digits. "
        if zero_grid else
        f"The largest fitted-temperature difference is {fmt(max(D(s['max_dtheta_fitted']) for s in summaries))}; "
        f"refitting on the production temperature abscissae changes C_F by at most {fmt(max(D(s['temperature_grid_effect_C_F']) for s in summaries))} "
        f"and C_from_S by at most {fmt(max(D(s['temperature_grid_effect_C_S']) for s in summaries))}. ")
    paragraphs = [
        f"**{verdict}: the refined data {'confirm' if confirmed else 'do not confirm'} the production central coefficients at the level needed to support “maximum central relative discrepancy 1.3×10⁻⁸” for the tested series.** "
        f"The largest refined relative discrepancy is {fmt(worst['rel_discrepancy_high_vs_pred'], 9)}, for `{worst['key']}`. "
        f"Across the four nonzero-prediction series, the largest relative change in C_F is {fmt(max_change)}, "
        f"and the largest propagated F bound divided by |C_predicted| is {fmt(max_bound)}. "
        "This validates the stability of the central fits under the requested numerical refinement; it does not turn their agreement with prediction into a certified total error bound.",
        "Run date: 2026-11-03. All five series completed 48/48 refined thermal points in parallel, using the original model, source and target temperature, n+32 collocation intervals, 110 decimal digits and Newton tolerance 1e-75. "
        + ("No point needed the authorized n+48 retry." if retry_count == 0 else
           f"The authorized n+48 retry was used for {retry_count} points; indices and failed attempts are recorded in the per-series JSON files."),
        "For every key, the production and refined series were fitted with the unchanged production primary setting (p, logstop, theta_max) = (27, 9, 0.06), RN subtraction enabled, and 160-digit regression arithmetic. "
        "Each fit uses 42 temperatures in [0.001, 0.06]. F has analytic powers 0–27, theta^5 log(theta), and log/log² terms at orders 6–9 (37 columns); S uses the corresponding powers 0–26, leading order 4, and log orders 5–8 (36 columns). "
        "C_from_S is the entropy logarithm coefficient divided by −10π.",
        "**Pointwise convergence and propagated coefficient bounds.** Maxima are over the 42 fitted temperatures. "
        "G_F and G_S are the production regression-weight L1 norms, including the entropy-to-C normalization. "
        "B_F = G_F max|ΔF| and B_S = G_S max|ΔS|. These bound the coefficient change from the measured data difference on fixed temperature abscissae; they are not bounds on the unknown continuum error.",
        table(["Series", "max|ΔF|", "max|ΔS|", "G_F", "B_F", "G_S", "B_S"],
              [[f"`{s['key']}`"] + [fmt(s[k]) for k in
                ["max_dF_fitted", "max_dS_fitted", "L1_gain_F", "propagated_bound_C_F", "L1_gain_S", "propagated_bound_C_S"]]
               for s in summaries]),
        "**Free-energy coefficients.** Relative change means |C_refined − C_production|/|C_refined|. "
        "Displayed coefficients are rounded; the separate change columns use the full stored precision.",
        table(["Series", "C_F production", "C_F refined", "Absolute change", "Relative change"],
              [[f"`{s['key']}`", fmt(s["C_F_production"], 18), fmt(s["C_F_high"], 18),
                fmt(s["abs_change_C_F"]), fmt(s["rel_change_C_F"])] for s in summaries]),
        "**Independent entropy fits, expressed in C units.** The same relative-change definition applies. "
        "For the protected series, a relative change compares two small fitted residuals; it is not a relative error against the zero prediction.",
        table(["Series", "C_from_S production", "C_from_S refined", "Absolute change", "Relative change"],
              [[f"`{s['key']}`", fmt(s["C_S_production"], 18), fmt(s["C_S_high"], 18),
                fmt(s["abs_change_C_S"]), fmt(s["rel_change_C_S"])] for s in summaries]),
        "**Comparison with prediction.** The last column is |C_F,refined − C_predicted|/|C_predicted| for the four nonzero predictions; the protected t3 row reports |C_F,refined|.",
        table(["Series", "C_predicted", "Refined discrepancy / protected absolute residual"],
              [[f"`{s['key']}`", fmt(s["C_predicted"], 18),
                fmt(s["rel_discrepancy_high_vs_pred"] if D(s["C_predicted"]) else s["abs_C_F_high"], 9)] for s in summaries]),
        "**Verification and scope.** The read-back audit confirms 240 unique refined points, identical sources and target temperatures, the required grids and Newton tolerance, and exact agreement of the recomputed production coefficients with coefficients.csv. "
        f"The maximum refined constraint residual is {fmt(max(D(s['max_constraint_hi']) for s in summaries))}, "
        f"and the maximum absolute first-law residual is {fmt(max(D(s['max_firstlaw_hi']) for s in summaries))}. "
        + grid_statement +
        "All ten measured coefficient changes on those fixed abscissae satisfy their propagated bounds. "
        "SHA-256 checks confirm the four production source files, five input series and coefficients.csv were unchanged.",
        "Mathematica independently verified `FullSimplify[-2 Pi D[c t^5 Log[t],t] + 10 Pi c t^4 Log[t] + 2 Pi c t^4] = 0` for t>0 and real c. "
        "An initial normal-equation gain check raised conditioning warnings; a 160-digit `QRDecomposition` calculation completed without warnings and reproduced the primary F/S gains for `exp_generic_0.02` to relative differences 1.85e-25 and 5.59e-26. "
        "Exact-decimal Mathematica arithmetic also passed all 35 checks of the reported coefficient changes, propagated bounds and prediction comparisons at relative tolerance 1e-23. "
        "Code is in `wolfram_qr_check.wl` and `wolfram_numeric_check.wl`; outputs and the initial warnings are preserved in `data/wolfram_receipts.json` and `data/wolfram_numeric_receipt.json`.",
        f"The production table contains {audit['production_source_count']} series; its largest nonzero-prediction central discrepancy is "
        f"{fmt(audit['production_max_relative_discrepancy'], 9)} at `{audit['production_worst_key']}`, which is included in this refinement. "
        "The other 17 series were not recomputed. Fit-basis/window bias, common solver bias and the predicted coefficient's uncertainty remain outside this two-resolution check; the existing production uncertainty envelope is not replaced by the small central discrepancy.",
        "**Script corrections.** The solver call and primary-fit selection were already correct. "
        "validate_series.py now disables bytecode writes before importing production code; retries a failed n+32 solve once at n+48 and records the failure; preserves numeric exponents instead of slicing strings; retains precision before forming bounds; "
        "matches both fit-window endpoints; and records the requested entropy changes/gains/bounds plus the fixed-temperature check. Production code was not edited.",
        "Reproduce each run with `python -I validate_series.py <key>` from this folder. "
        "The runs are resumable. Full-precision results and pointwise differences are in `data/<key>_validation.json`; refined thermal records are in `data/<key>_hi.jsonl`; "
        "stdout and stderr are in `logs/<key>.log` and `logs/<key>.err.log`. `data/readback_audit.json` records the read-back and hash checks. "
        "Run `audit_results.py` and then `build_validation_report.py` with the same Python interpreter to regenerate this report.",
    ]
    (ROOT / "VALIDATION.md").write_text("\n\n".join(paragraphs) + "\n", encoding="utf-8")
    print("Wrote VALIDATION.md")


if __name__ == "__main__":
    main()
