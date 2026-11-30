**Yes: the refined data confirm the production central coefficients at the level needed to support “maximum central relative discrepancy 1.3×10⁻⁸” for the tested series.** The largest refined relative discrepancy is 1.26056393e-8, for `delayed_diagonal_0.05`. Across the four nonzero-prediction series, the largest relative change in C_F is 7.52900e-17, and the largest propagated F bound divided by |C_predicted| is 1.33527e-15. This validates the stability of the central fits under the requested numerical refinement; it does not turn their agreement with prediction into a certified total error bound.

Run date: 2026-11-03. All five series completed 48/48 refined thermal points in parallel, using the original model, source and target temperature, n+32 collocation intervals, 110 decimal digits and Newton tolerance 1e-75. No point needed the authorized n+48 retry.

For every key, the production and refined series were fitted with the unchanged production primary setting (p, logstop, theta_max) = (27, 9, 0.06), RN subtraction enabled, and 160-digit regression arithmetic. Each fit uses 42 temperatures in [0.001, 0.06]. F has analytic powers 0–27, theta^5 log(theta), and log/log² terms at orders 6–9 (37 columns); S uses the corresponding powers 0–26, leading order 4, and log orders 5–8 (36 columns). C_from_S is the entropy logarithm coefficient divided by −10π.

**Pointwise convergence and propagated coefficient bounds.** Maxima are over the 42 fitted temperatures. G_F and G_S are the production regression-weight L1 norms, including the entropy-to-C normalization. B_F = G_F max|ΔF| and B_S = G_S max|ΔS|. These bound the coefficient change from the measured data difference on fixed temperature abscissae; they are not bounds on the unknown continuum error.

| Series | max\|ΔF\| | max\|ΔS\| | G_F | B_F | G_S | B_S |
| --- | --- | --- | --- | --- | --- | --- |
| `delayed_diagonal_0.05` | 3.04589e-59 | 4.90428e-59 | 2.51976e+31 | 7.67490e-28 | 2.30136e+26 | 1.12865e-32 |
| `delayed_diagonal_0.3` | 2.49846e-52 | 3.74292e-52 | 2.51976e+31 | 6.29553e-21 | 2.30136e+26 | 8.61380e-26 |
| `exp_axis_0.3` | 1.68258e-52 | 1.08647e-52 | 2.51976e+31 | 4.23971e-21 | 2.30136e+26 | 2.50037e-26 |
| `exp_generic_0.02` | 7.16888e-55 | 9.90869e-55 | 2.51976e+31 | 1.80639e-23 | 2.30136e+26 | 2.28034e-28 |
| `t3_axis_0.3` | 1.21646e-54 | 1.51086e-54 | 2.51976e+31 | 3.06520e-23 | 2.30136e+26 | 3.47702e-28 |

**Free-energy coefficients.** Relative change means |C_refined − C_production|/|C_refined|. Displayed coefficients are rounded; the separate change columns use the full stored precision.

| Series | C_F production | C_F refined | Absolute change | Relative change |
| --- | --- | --- | --- | --- |
| `delayed_diagonal_0.05` | -3.31562252957115227e-9 | -3.31562252957115227e-9 | 3.85980e-29 | 1.16412e-20 |
| `delayed_diagonal_0.3` | -1.27961777731272254e-4 | -1.27961777731272254e-4 | 1.91148e-24 | 1.49379e-20 |
| `exp_axis_0.3` | -1.97168880660885244e-3 | -1.97168880660885244e-3 | 4.37780e-22 | 2.22033e-19 |
| `exp_generic_0.02` | -1.35282619723043361e-8 | -1.35282619723043371e-8 | 1.01854e-24 | 7.52900e-17 |
| `t3_axis_0.3` | -9.00179215813764004e-16 | -9.00179215513830387e-16 | 2.99934e-25 | 3.33193e-10 |

**Independent entropy fits, expressed in C units.** The same relative-change definition applies. For the protected series, a relative change compares two small fitted residuals; it is not a relative error against the zero prediction.

| Series | C_from_S production | C_from_S refined | Absolute change | Relative change |
| --- | --- | --- | --- | --- |
| `delayed_diagonal_0.05` | -3.31562254962363063e-9 | -3.31562254962363063e-9 | 4.43479e-34 | 1.33754e-25 |
| `delayed_diagonal_0.3` | -1.27961777725876914e-4 | -1.27961777725876914e-4 | 7.58716e-30 | 5.92924e-26 |
| `exp_axis_0.3` | -1.97168880651884365e-3 | -1.97168880651884365e-3 | 1.49434e-27 | 7.57898e-25 |
| `exp_generic_0.02` | -1.35282619738627600e-8 | -1.35282619738627600e-8 | 8.91319e-30 | 6.58857e-22 |
| `t3_axis_0.3` | -1.31197876910782214e-15 | -1.31197876910781983e-15 | 2.31729e-30 | 1.76625e-15 |

**Comparison with prediction.** The last column is |C_F,refined − C_predicted|/|C_predicted| for the four nonzero predictions; the protected t3 row reports |C_F,refined|.

| Series | C_predicted | Refined discrepancy / protected absolute residual |
| --- | --- | --- |
| `delayed_diagonal_0.05` | -3.31562248777561104e-9 | 1.26056393e-8 |
| `delayed_diagonal_0.3` | -1.27961776326648599e-4 | 1.09769003e-8 |
| `exp_axis_0.3` | -1.97168879047614465e-3 | 8.18217757e-9 |
| `exp_generic_0.02` | -1.35282619831829963e-8 | 8.04143145e-10 |
| `t3_axis_0.3` | 0 | 9.00179216e-16 |

**Verification and scope.** The read-back audit confirms 240 unique refined points, identical sources and target temperatures, the required grids and Newton tolerance, and exact agreement of the recomputed production coefficients with coefficients.csv. The maximum refined constraint residual is 3.60818e-63, and the maximum absolute first-law residual is 7.20092e-60. Production and refined temperatures agree at the stored precision; the fixed-temperature refits reproduce both channels' coefficients through all 60 saved digits. All ten measured coefficient changes on those fixed abscissae satisfy their propagated bounds. SHA-256 checks confirm the four production source files, five input series and coefficients.csv were unchanged.

Mathematica independently verified `FullSimplify[-2 Pi D[c t^5 Log[t],t] + 10 Pi c t^4 Log[t] + 2 Pi c t^4] = 0` for t>0 and real c. An initial normal-equation gain check raised conditioning warnings; a 160-digit `QRDecomposition` calculation completed without warnings and reproduced the primary F/S gains for `exp_generic_0.02` to relative differences 1.85e-25 and 5.59e-26. Exact-decimal Mathematica arithmetic also passed all 35 checks of the reported coefficient changes, propagated bounds and prediction comparisons at relative tolerance 1e-23. Code is in `wolfram_qr_check.wl` and `wolfram_numeric_check.wl`; outputs and the initial warnings are preserved in `data/wolfram_receipts.json` and `data/wolfram_numeric_receipt.json`.

The production table contains 22 series; its largest nonzero-prediction central discrepancy is 1.26056393e-8 at `delayed_diagonal_0.05`, which is included in this refinement. The other 17 series were not recomputed. Fit-basis/window bias, common solver bias and the predicted coefficient's uncertainty remain outside this two-resolution check; the existing production uncertainty envelope is not replaced by the small central discrepancy.

**Script corrections.** The solver call and primary-fit selection were already correct. validate_series.py now disables bytecode writes before importing production code; retries a failed n+32 solve once at n+48 and records the failure; preserves numeric exponents instead of slicing strings; retains precision before forming bounds; matches both fit-window endpoints; and records the requested entropy changes/gains/bounds plus the fixed-temperature check. Production code was not edited.

Reproduce each run with `python -I validate_series.py <key>` from this folder. The runs are resumable. Full-precision results and pointwise differences are in `data/<key>_validation.json`; refined thermal records are in `data/<key>_hi.jsonl`; stdout and stderr are in `logs/<key>.log` and `logs/<key>.err.log`. `data/readback_audit.json` records the read-back and hash checks. Run `audit_results.py` and then `build_validation_report.py` with the same Python interpreter to regenerate this report.
