"""Recompute the finite-source numbers quoted in the manuscript from the stored records.

Added when the reproducibility package was assembled. It reads only CSV/JSON files in
production/, coefficient_validation/ and early_log_test/ (decimal strings, evaluated with
Python's decimal module at 120 digits); it needs no third-party package and runs in a few
seconds. Each manuscript value is compared with the record at the precision quoted in the
manuscript (JHEP numbering: Sec. 3, Fig. 2, App. H, Table 6).

Usage:  python -I derived_numbers.py      (writes derived_numbers.json beside this file)
Exit status 0 when every comparison passes.
"""
import csv
import json
import sys
from decimal import Decimal as D, getcontext
from pathlib import Path

getcontext().prec = 120
HERE = Path(__file__).resolve().parent
PROD = HERE / "production" / "data"
VAL = HERE / "coefficient_validation" / "data"
EARLY = HERE / "early_log_test"


def read_csv(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def sig(x, n):
    """Round a Decimal to n significant digits (returns Decimal)."""
    if x == 0:
        return D(0)
    return D(f"{x:.{n - 1}e}")


results = []


def record(label, location, computed, quoted, ok, note=""):
    results.append(dict(quantity=label, manuscript=location, computed=str(computed), quoted=str(quoted),
                        passed=bool(ok), note=note))


def same_rounding(label, location, computed, quoted, digits, note=""):
    q = D(quoted)
    record(label, location, sig(computed, digits), quoted, sig(computed, digits) == sig(q, digits), note)


def at_most(label, location, computed, bound, note=""):
    record(label, location, sig(computed, 3), "<= " + str(bound), computed <= D(bound), note)


coef = read_csv(PROD / "coefficients.csv")
thermal = read_csv(PROD / "thermal.csv")
fits = read_csv(PROD / "fit_stability.csv")
extremal = read_csv(PROD / "extremal.csv")
nonzero = [r for r in coef if D(r["C_predicted"]) != 0]
protected = [r for r in coef if D(r["C_predicted"]) == 0]

# ---------------- counts, grid, precision (Sec. 3, App. H) ----------------
record("number of boundary sources", "Sec. 3; App. H", len(coef), 22, len(coef) == 22)
per_source = {}
for r in thermal:
    per_source.setdefault((r["model"], r["direction"], r["epsilon"]), set()).add(r["index"])
record("temperatures per source", "Sec. 3; App. H", sorted({len(v) for v in per_source.values()}), 48,
       {len(v) for v in per_source.values()} == {48})
record("accepted thermal points", "App. H", len(thermal), 1056,
       len(thermal) == 1056 and all(r["status"] == "converged" for r in thermal))
tmin, tmax = min(D(r["theta"]) for r in thermal), max(D(r["theta"]) for r in thermal)
record("temperature range", "Sec. 3; App. H", f"[{sig(tmin, 3)}, {sig(tmax, 3)}]", "[1e-3, 1e-1]",
       sig(tmin, 6) == D("0.001") and sig(tmax, 6) == D("0.1"))
dps = sorted({int(r["dps"]) for r in thermal})
record("working precision (decimal digits)", "Sec. 3; App. H", dps, 80, dps == [80])
nmin, nmax = min(int(r["n"]) for r in thermal), max(int(r["n"]) for r in thermal)
record("collocation intervals", "App. H", f"{nmin}-{nmax}", "80-208", (nmin, nmax) == (80, 208))
same_rounding("max constraint residual", "App. H", max(abs(D(r["constraint_max"])) for r in thermal), "9.77e-51", 3)
same_rounding("max first-law residual |dF/dk+S/(2pi) dtheta/dk|", "App. H, eq. (H.6)",
              max(abs(D(r["firstlaw_residual"])) for r in thermal), "1.23e-47", 3)
record("nonzero / protected predictions", "Sec. 3; App. H", f"{len(nonzero)}/{len(protected)}", "19/3",
       (len(nonzero), len(protected)) == (19, 3))

# ---------------- primary fit ----------------
def is_primary(f):
    return (f["role"] == "retained_ensemble" and f["p"] == "27" and f["hi"] == "0.06" and f["lo"] == "0.001"
            and f["subtract_RN"] == "True" and f["lead_log2"] == "False" and f["extra_terms"] == "[]")


prim = [f for f in fits if is_primary(f)]
prim_F = [f for f in prim if f["channel"] == "F"]
prim_S = [f for f in prim if f["channel"] == "S"]
record("primary fit: temperatures in [0.001, 0.06]", "App. H; Table 6 caption",
       sorted({f["points"] for f in prim}), 42, {f["points"] for f in prim} == {"42"} and len(prim_F) == 22)
record("primary F basis functions", "App. H", sorted({f["columns"] for f in prim_F}), 37,
       {f["columns"] for f in prim_F} == {"37"})
gF = max(D(f["L1_noise_gain"]) for f in prim_F)
gS = max(D(f["L1_noise_gain"]) for f in prim_S)
same_rounding("L1 regression gain, primary F fit", "App. H (about 1e31; 2.52e31)", gF, "2.52e31", 3)
same_rounding("L1 regression gain, primary S fit (C units)", "App. H", gS, "2.30e26", 3)
same_rounding("largest L1 gain over all retained/stress fits", "App. H", max(D(f["L1_noise_gain"]) for f in fits),
              "2.21e37", 3)

# ---------------- central discrepancies and envelopes ----------------
relF = {r["key"]: abs(D(r["C_F"]) / D(r["C_predicted"]) - 1) for r in nonzero}
relS = {r["key"]: abs(D(r["C_from_S"]) / D(r["C_predicted"]) - 1) for r in nonzero}
relFS = {r["key"]: abs(D(r["C_F"]) - D(r["C_from_S"])) / abs(D(r["C_predicted"])) for r in nonzero}
env = {r["key"]: D(r["error_estimate"]) / abs(D(r["C_predicted"])) * 100 for r in nonzero}
kF, kS = max(relF, key=relF.get), max(relS, key=relS.get)
same_rounding("max |C_F/C_pred-1| (19 nonzero sources)", "App. H", relF[kF], "1.26e-8", 3, kF)
same_rounding("max |C_F/C_pred-1|, two digits", "Sec. 3; Fig. 2(b)", relF[kF], "1.3e-8", 2, kF)
same_rounding("max |C_S/C_pred-1|", "App. H", relS[kS], "1.87e-8", 3, kS)
same_rounding("max |C_S/C_pred-1|, two digits", "Sec. 3", relS[kS], "1.9e-8", 2, kS)
same_rounding("max |C_F-C_S|/|C_pred|", "App. H", max(relFS.values()), "6.05e-9", 3, max(relFS, key=relFS.get))
kE = max(env, key=env.get)
same_rounding("largest relative envelope (%)", "App. H", env[kE], "4.11", 3, kE)
record("largest relative envelope, rounded (%)", "Sec. 3; Fig. 2(b)", sig(env[kE], 1), "4", sig(env[kE], 1) == 4, kE)
others = max(v for k, v in env.items() if k != "delayed_diagonal_0.05")
at_most("envelope of every other nonzero source (%)", "Sec. 3", others, "0.4")
pbound = max(max(abs(D(r["C_F"])), D(r["error_estimate"])) for r in protected)
same_rounding("protected model bound max(|C_F|, envelope)", "App. H", pbound, "2.84e-9", 3)
at_most("protected model bound", "Sec. 3 (within 3e-9)", pbound, "3e-9")

# ---------------- Table 6 (App. H) ----------------
TABLE5 = [  # key, C_F, C_pred, ratio, Delta C  (as printed)
    ("exp_axis_0.02", "-3.4153509e-8", "-3.4153509e-8", "0.999999999", "4.41e-11"),
    ("exp_axis_0.04", "-5.4742559e-7", "-5.4742559e-7", "0.999999999", "4.41e-11"),
    ("exp_axis_0.08", "-8.8210969e-6", "-8.8210969e-6", "1.000000000", "1.77e-10"),
    ("exp_axis_0.12", "-4.5186748e-5", "-4.5186748e-5", "1.000000000", "4.20e-10"),
    ("exp_axis_0.16", "-1.4518672e-4", "-1.4518672e-4", "1.000000001", "8.04e-10"),
    ("exp_axis_0.2", "-3.6203726e-4", "-3.6203726e-4", "1.000000003", "1.39e-9"),
    ("exp_axis_0.3", "-1.9716888e-3", "-1.9716888e-3", "1.000000008", "4.48e-9"),
    ("exp_generic_0.02", "-1.3528262e-8", "-1.3528262e-8", "0.999999999", "4.41e-11"),
    ("exp_generic_0.04", "-2.0958421e-7", "-2.0958421e-7", "0.999999999", "4.41e-11"),
    ("exp_generic_0.08", "-3.1503495e-6", "-3.1503495e-6", "0.999999999", "1.70e-10"),
    ("exp_generic_0.12", "-1.5024456e-5", "-1.5024456e-5", "1.000000000", "3.97e-10"),
    ("exp_generic_0.16", "-4.4857735e-5", "-4.4857735e-5", "1.000000000", "7.46e-10"),
    ("exp_generic_0.2", "-1.0374875e-4", "-1.0374875e-4", "1.000000001", "1.26e-9"),
    ("exp_generic_0.3", "-4.6455254e-4", "-4.6455254e-4", "1.000000003", "3.72e-9"),
    ("delayed_diagonal_0.05", "-3.3156225e-9", "-3.3156225e-9", "1.000000013", "1.36e-10"),
    ("delayed_diagonal_0.1", "-1.9842755e-7", "-1.9842755e-7", "1.000000001", "5.97e-10"),
    ("delayed_diagonal_0.15", "-2.1451533e-6", "-2.1451533e-6", "1.000000002", "1.58e-9"),
    ("delayed_diagonal_0.2", "-1.1607133e-5", "-1.1607133e-5", "1.000000004", "3.55e-9"),
    ("delayed_diagonal_0.3", "-1.2796178e-4", "-1.2796178e-4", "1.000000011", "1.69e-8"),
    ("t3_axis_0.05", "-1.6334040e-17", "0", None, "5.06e-11"),
    ("t3_axis_0.15", "-1.6213879e-16", "0", None, "5.04e-10"),
    ("t3_axis_0.3", "-9.0017922e-16", "0", None, "2.84e-9"),
]
by_key = {r["key"]: r for r in coef}
bad_cells = []
for key, cf, cp, ratio, dc in TABLE5:
    r = by_key[key]
    if sig(D(r["C_F"]), 8) != D(cf):
        bad_cells.append((key, "C_F"))
    if (D(cp) == 0 and D(r["C_predicted"]) != 0) or (D(cp) != 0 and sig(D(r["C_predicted"]), 8) != D(cp)):
        bad_cells.append((key, "C_pred"))
    if ratio is not None and (D(r["C_F"]) / D(r["C_predicted"])).quantize(D("1e-9")) != D(ratio):
        bad_cells.append((key, "ratio"))
    if sig(D(r["error_estimate"]), 3) != D(dc):
        bad_cells.append((key, "Delta C"))
record("Table 6: all 22 rows x 4 columns at printed precision", "App. H, Table 6", f"{len(bad_cells)} mismatching cells",
       "0", not bad_cells, json.dumps(bad_cells))

# ---------------- truncation of the source expansion (App. H; Sec. 3; Fig. 2) ----------------
def trunc(key, sixth=False):
    r = by_key[key]
    lead = D(r["leading_C"])
    if sixth:  # exponential axis: A = eps + a3 eps^3, a3 = 277/750, so C ~ lead*(1+4 a3 eps^2)
        lead *= 1 + 4 * D(277) / 750 * D(r["epsilon"]) ** 2
    return abs(lead / D(r["C_predicted"]) - 1) * 100


axis = sorted([r for r in coef if r["model"] == "exp" and r["direction"] == "axis"], key=lambda r: D(r["epsilon"]))
first = next(r["epsilon"] for r in axis if trunc(r["key"]) > 1)
record("axis: first epsilon with quartic truncation error > 1%", "App. H", first, "0.12", first == "0.12")
same_rounding("axis quartic truncation at 0.3 (%)", "App. H", trunc("exp_axis_0.3"), "12.36", 4)
same_rounding("axis with sixth-order term at 0.3 (%)", "App. H", trunc("exp_axis_0.3", True), "0.707", 3)
same_rounding("generic quartic truncation at 0.02 (%)", "App. H", trunc("exp_generic_0.02"), "3.35", 3)
same_rounding("generic quartic truncation at 0.3 (%)", "App. H", trunc("exp_generic_0.3"), "52.36", 4)
record("fixed-order expression misses by more than 50% at 0.3", "Sec. 3; Fig. 2(b)",
       sig(trunc("exp_generic_0.3"), 4), "> 50", trunc("exp_generic_0.3") > 50)
lead_d = D(by_key["delayed_diagonal_0.05"]["leading_C"]) / D("0.05") ** 6
same_rounding("delayed leading sixth-order coefficient", "App. H (-0.2304 eps^6)", lead_d, "-0.2304", 4)
same_rounding("delayed truncation at 0.05 (%)", "App. H", trunc("delayed_diagonal_0.05"), "8.58", 3)
same_rounding("delayed truncation at 0.3 (%)", "App. H", trunc("delayed_diagonal_0.3"), "31.26", 4)
same_rounding("restricted-fit leading log^2 coefficient, axis 0.3", "App. H", D(by_key["exp_axis_0.3"]["log2_C"]),
              "-1.36e-11", 3)

# ---------------- extremal amplitudes (App. H, eq. (H.5)) ----------------
ax03 = next(r for r in extremal if r["model"] == "exponential" and r["direction"] == "axis" and D(r["epsilon"]) == D("0.3"))
a = json.loads(ax03["A"])[0]
record("A_Ea(0.3), 38 digits", "App. H, eq. (H.5)", a[:40], "0.31005940695317581180678244915206412311",
       a.startswith("0.31005940695317581180678244915206412311"))
val = json.loads((HERE / "production" / "extremal_validation.json").read_text(encoding="utf-8-sig"))
diff = max(D(x) for rec in val["records"] for x in rec["A_difference_100_140"])
same_rounding("order-100 vs order-140 series difference in A", "App. H", diff, "1.38e-64", 3)

# ---------------- coefficient-level convergence (Sec. 3; App. H) ----------------
vals = [json.loads(p.read_text(encoding="utf-8-sig")) for p in sorted(VAL.glob("*_validation.json"))]
record("refined series", "App. H", sorted(v["key"] for v in vals), "D 0.05, D 0.3, Ea 0.3, Eg 0.02, P 0.3", len(vals) == 5)
at_most("max |Delta F| over fitted temperatures", "App. H (at most 2.5e-52)", max(D(v["max_dF_fitted"]) for v in vals), "2.5e-52")
at_most("max |Delta S| over fitted temperatures", "App. H (at most 3.8e-52)", max(D(v["max_dS_fitted"]) for v in vals), "3.8e-52")
same_rounding("||w||_1 for C_F", "App. H", max(D(v["L1_gain_F"]) for v in vals), "2.52e31", 3)
same_rounding("||w||_1 for C_S", "App. H", max(D(v["L1_gain_S"]) for v in vals), "2.30e26", 3)
same_rounding("propagated bound on |Delta C_F|", "App. H (6.3e-21)", max(D(v["propagated_bound_C_F"]) for v in vals), "6.3e-21", 2)
nz = [v for v in vals if D(v["C_predicted"]) != 0]
prop_rel = max(D(v["propagated_bound_C_F"]) / abs(D(v["C_predicted"])) for v in nz)
at_most("propagated bound / |C_pred|", "App. H and Sec. 3 (1.4e-15)", prop_rel, "1.4e-15")
act = max(D(v["rel_change_C_F"]) for v in nz)
at_most("actual relative change of C_F (nonzero predictions)", "App. H (7.6e-17); Sec. 3 (<1e-16)", act, "7.6e-17")
pv = next(v for v in vals if D(v["C_predicted"]) == 0)
same_rounding("protected coefficient change", "App. H (3e-25)", D(pv["abs_change_C_F"]), "3e-25", 1)
kd = max(nz, key=lambda v: D(v["rel_discrepancy_high_vs_pred"]))
same_rounding("refined central discrepancy reproduces maximum", "App. H", D(kd["rel_discrepancy_high_vs_pred"]),
              "1.26e-8", 3, kd["key"])

# ---------------- earlier logarithms (Sec. 3; App. H) ----------------
early = read_csv(EARLY / "earlylog_coefficients.csv")
ratio_low = max(D(r[c]) for r in early for c in r if c.endswith("_abs_over_low_analytic_scale") and r[c])
at_most("early-log coefficients / low-order analytic scale", "App. H (7.1e-15)", ratio_low, "7.1e-15")
ratio_c = D(0)
for r in early:
    cf = abs(D(r["production_C_F"]))
    if D(by_key[r["key"]]["C_predicted"]) == 0:
        continue
    for c in r:
        if c.endswith("_F_equivalent") and r[c]:
            ratio_c = max(ratio_c, abs(D(r[c])) / cf)
at_most("early-log coefficients / C_F (F units)", "App. H (2e-9)", ratio_c, "2e-9")
chg = max(abs(D(r["relative_delta_C_F_primary"])) for r in early
          if D(by_key[r["key"]]["C_predicted"]) != 0 and r["channel"] == "F")
at_most("max relative change of C_F with early logs", "App. H (at most 8.3e-6)", chg, "8.3e-6")
record("sources in the early-log refits", "App. H", len({r["key"] for r in early}), 22, len({r["key"] for r in early}) == 22)

# ---------------- output ----------------
ok = all(r["passed"] for r in results)
(HERE / "derived_numbers.json").write_text(json.dumps(dict(all_passed=ok, checks=results), indent=1), encoding="utf-8")
w = max(len(r["quantity"]) for r in results)
for r in results:
    print(f"{'PASS' if r['passed'] else 'FAIL'}  {r['quantity']:<{w}}  record={r['computed']}  manuscript={r['quoted']}  [{r['manuscript']}]")
print(f"{sum(r['passed'] for r in results)}/{len(results)} checks passed")
sys.exit(0 if ok else 1)
