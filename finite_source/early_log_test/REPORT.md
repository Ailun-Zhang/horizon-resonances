**Earlier thermal logarithms: finite-source refit results (2026-11-03).**

**The requested refits do not establish a robust logarithm below order five.** All 220 added coefficients are numerically negligible relative to the low-order analytic coefficients: the largest ratio is **7.09e-15**. They are nevertheless nonzero, and many exceed the propagated production data-error floor. Thus these results support a scale-limited numerical null result; they do **not** establish exact absence of earlier logarithms.

**For the 19 sources with a nonzero predicted fifth-order coefficient, the largest relative change in F-derived C_F is 8.22014e-6 = 0.000822014% (8.22 ppm)**, at `delayed_diagonal_0.05` when all three early terms are added. Including the three protected near-zero controls, the literal largest relative change is **622.409 = 62,240.9%**, at `t3_axis_0.3`; its absolute change is only **5.60279e-13**, from a primary coefficient of −9.00179e-16. Relative stability is therefore meaningful separately for the nonzero-signal sources.

The calculation used `python -I`, read-only imports of production `extraction.py`/`thermal.py` and vendored python-flint, and **160 decimal digits**. The last record per temperature index was retained. Each fit uses the same 42 temperatures selected by 0.001 ≤ ϑ ≤ 0.06, RN subtraction, and the production basis with `p=27, logstop=9`. All 44 primary F/S coefficients reproduce the strings in `data/coefficients.csv` exactly.

Variant **A** adds `(3,1),(4,1)` to F; variant **B** adds `(2,1),(3,1),(4,1)`. `basis()` automatically shifts these powers down by one in S. The calls are `fit(rows,27,"0.06",channel=channel,logstop=9,extra_terms=extras)`. F has 39/40 columns and 3/2 residual degrees of freedom in A/B; S has 38/39 columns and 4/3 degrees of freedom. Production rejects F–B solely because its guard requires three residual degrees of freedom. For that case an in-memory copy relaxes only this guard; independent QR verifies full column rank. The production files were unchanged.

For a fitted coefficient a_j, its ℓ¹ regression gain is G_j = Σᵢ|w_ji|, where a_j = Σᵢw_ji y_i for RN-subtracted data y. At fixed temperatures and basis, |δa_j| ≤ G_j‖δy‖∞. Gains below refer to the **raw F/S coefficients**; G_C refers to C_F or the S-derived equivalent C_S = −[ϑ⁴logϑ]S/(10π). Each listed early-term gain applies to **every one of the 22 series** in that row; their stored 40-significant-digit values agree across sources.

| Channel / variant | G₁ | G₂ | G₃ | G₄ | G_C |
|---|---:|---:|---:|---:|---:|
| F / A | — | — | 3.48432e+26 | 6.20503e+30 | 5.65460e+34 |
| F / B | — | 1.22012e+24 | 2.86922e+28 | 2.57770e+32 | 1.58293e+36 |
| S / A | — | 4.59546e+22 | 1.10000e+27 | — | 4.01173e+29 |
| S / B | 9.23663e+19 | 3.27315e+24 | 3.93094e+28 | — | 9.61031e+30 |

The production summary uses an empirical absolute data-error floor of 1e-48. Only **78/220** early coefficients satisfy |a_j| ≤ G_j × 1e-48: F–A 20/44, F–B 58/66, S–A 0/44, S–B 0/66. Consequently, **statistical consistency with exact zero is not demonstrated by that floor**. The floor itself is conditional, and it does not bound omitted asymptotic terms. Small least-squares residuals also do not bound that truncation bias.

For the requested scale comparison, define A_low = max|a_n,analytic| over n=0…5 for F and n=0…4 for S, after RN subtraction, and R = max_j|a_j,early|/A_low. **Every source and variant has R < 1e-12**, a descriptive negligibility tolerance. The largest R is 7.09217e-15 in F and 5.72930e-15 in S. Against the primary nonzero C_F instead, the largest early coefficient ratio is 1.25349e-9 in F, or 1.94172e-9 after converting S coefficients to F units with a_j^F = −a_(j−1)^S/(2πj). These are coefficient-size comparisons, not confidence intervals or asymptotic bounds.

In the tables, `EA` = exponential axis, `EG` = exponential generic, `T3` = protected t³ axis, and `D` = delayed diagonal; the number is the source amplitude. A column a_j denotes the coefficient of ϑʲlogϑ in the indicated channel. **ΔC always uses the production primary F coefficient as reference**: C_F,new − C_F,primary for F and C_S,new − C_F,primary for S. Residuals are absolute, in the fitted channel. All displayed numbers are rounded; full coefficients, gains, scales and residual vectors are saved locally.

F, variant A:

| Source | a3 | a4 | ΔC | R | RMS / max residual |
|---|---:|---:|---:|---:|---:|
| EA 0.02 | -1.49e-25 | 2.09e-21 | 6.13e-17 | 3.49e-19 | 4.39e-52 / 1.12e-51 |
| EA 0.04 | 2.14e-23 | 4.82e-19 | 5.28e-15 | 2.00e-17 | 7.25e-52 / 2.15e-51 |
| EA 0.08 | 3.77e-22 | 8.01e-18 | 8.46e-14 | 8.29e-17 | 3.67e-50 / 9.10e-50 |
| EA 0.12 | 1.43e-21 | 2.85e-17 | 2.87e-13 | 1.30e-16 | 1.71e-49 / 4.18e-49 |
| EA 0.16 | 1.96e-21 | 2.82e-17 | 1.97e-13 | 7.16e-17 | 3.70e-49 / 8.97e-49 |
| EA 0.2 | -3.91e-21 | -1.41e-16 | -1.92e-12 | 2.26e-16 | 2.66e-49 / 6.27e-49 |
| EA 0.3 | -1.98e-19 | -5.01e-15 | -5.88e-11 | 3.39e-15 | 1.22e-47 / 3.02e-47 |
| EG 0.02 | -1.21e-24 | -2.09e-20 | -1.85e-16 | 3.87e-18 | 5.44e-52 / 1.35e-51 |
| EG 0.04 | 4.44e-24 | 1.16e-19 | 1.38e-15 | 5.39e-18 | 1.06e-51 / 2.61e-51 |
| EG 0.08 | 1.45e-22 | 3.16e-18 | 3.40e-14 | 3.71e-17 | 9.81e-51 / 2.56e-50 |
| EG 0.12 | 6.80e-22 | 1.44e-17 | 1.51e-13 | 7.56e-17 | 6.59e-50 / 1.64e-49 |
| EG 0.16 | 1.74e-21 | 3.53e-17 | 3.60e-13 | 1.05e-16 | 1.98e-49 / 4.86e-49 |
| EG 0.2 | 3.02e-21 | 5.64e-17 | 5.38e-13 | 1.08e-16 | 4.10e-49 / 1.00e-48 |
| EG 0.3 | -2.40e-21 | -1.38e-16 | -2.10e-12 | 1.17e-16 | 7.99e-49 / 1.90e-48 |
| T3 0.05 | -9.86e-24 | -1.88e-19 | -1.82e-15 | 6.58e-18 | 3.08e-51 / 7.57e-51 |
| T3 0.15 | -9.79e-23 | -1.86e-18 | -1.80e-14 | 7.00e-18 | 3.05e-50 / 7.51e-50 |
| T3 0.3 | -5.44e-22 | -1.04e-17 | -1.00e-13 | 9.08e-18 | 1.70e-49 / 4.18e-49 |
| D 0.05 | -2.64e-23 | -5.02e-19 | -4.86e-15 | 6.71e-18 | 8.27e-51 / 2.03e-50 |
| D 0.1 | -1.09e-22 | -2.06e-18 | -1.99e-14 | 6.87e-18 | 3.53e-50 / 8.69e-50 |
| D 0.15 | -2.85e-22 | -5.64e-18 | -5.64e-14 | 8.22e-18 | 8.94e-50 / 2.21e-49 |
| D 0.2 | -1.02e-21 | -2.27e-17 | -2.48e-13 | 1.82e-17 | 2.15e-49 / 5.28e-49 |
| D 0.3 | -2.12e-20 | -5.13e-16 | -5.88e-12 | 1.70e-16 | 2.14e-48 / 5.05e-48 |

F, variant B:

| Source | a2 | a3 | a4 | ΔC | R | RMS / max residual |
|---|---:|---:|---:|---:|---:|---:|
| EA 0.02 | -9.14e-28 | -2.16e-23 | -1.90e-19 | -1.12e-15 | 3.17e-17 | 8.62e-53 / 2.26e-52 |
| EA 0.04 | 1.48e-27 | 5.61e-23 | 7.92e-19 | 7.18e-15 | 3.30e-17 | 2.08e-52 / 5.62e-52 |
| EA 0.08 | 7.80e-26 | 2.21e-21 | 2.44e-17 | 1.85e-13 | 2.53e-16 | 1.16e-51 / 3.05e-51 |
| EA 0.12 | 3.63e-25 | 9.95e-21 | 1.05e-16 | 7.56e-13 | 4.79e-16 | 8.28e-51 / 2.10e-50 |
| EA 0.16 | 7.86e-25 | 2.04e-20 | 1.94e-16 | 1.21e-12 | 4.91e-16 | 2.19e-50 / 5.50e-50 |
| EA 0.2 | 5.61e-25 | 9.27e-21 | -2.32e-17 | -1.20e-12 | 3.71e-17 | 2.84e-50 / 7.12e-50 |
| EA 0.3 | -2.60e-23 | -8.08e-19 | -1.05e-14 | -9.24e-11 | 7.09e-15 | 4.54e-49 / 1.13e-48 |
| EG 0.02 | -1.14e-27 | -2.79e-23 | -2.61e-19 | -1.65e-15 | 4.82e-17 | 9.07e-53 / 2.37e-52 |
| EG 0.04 | -2.19e-27 | -4.69e-23 | -3.44e-19 | -1.44e-15 | 1.60e-17 | 2.73e-52 / 8.61e-52 |
| EG 0.08 | 2.08e-26 | 6.33e-22 | 7.54e-18 | 6.08e-14 | 8.86e-17 | 4.06e-52 / 1.16e-51 |
| EG 0.12 | 1.40e-25 | 3.96e-21 | 4.38e-17 | 3.31e-13 | 2.31e-16 | 1.61e-51 / 4.43e-51 |
| EG 0.16 | 4.20e-25 | 1.16e-20 | 1.24e-16 | 9.01e-13 | 3.68e-16 | 8.31e-51 / 2.13e-50 |
| EG 0.2 | 8.69e-25 | 2.34e-20 | 2.39e-16 | 1.66e-12 | 4.58e-16 | 2.06e-50 / 5.21e-50 |
| EG 0.3 | 1.69e-24 | 3.73e-20 | 2.18e-16 | 8.53e-14 | 1.86e-16 | 6.32e-50 / 1.59e-49 |
| T3 0.05 | -6.46e-27 | -1.61e-22 | -1.55e-18 | -1.01e-14 | 5.42e-17 | 4.66e-52 / 1.22e-51 |
| T3 0.15 | -6.41e-26 | -1.60e-21 | -1.54e-17 | -1.01e-13 | 5.77e-17 | 4.63e-51 / 1.21e-50 |
| T3 0.3 | -3.57e-25 | -8.91e-21 | -8.54e-17 | -5.60e-13 | 7.49e-17 | 2.58e-50 / 6.72e-50 |
| D 0.05 | -1.74e-26 | -4.34e-22 | -4.16e-18 | -2.73e-14 | 5.56e-17 | 1.26e-51 / 3.27e-51 |
| D 0.1 | -7.40e-26 | -1.85e-21 | -1.76e-17 | -1.15e-13 | 5.87e-17 | 5.42e-51 / 1.41e-50 |
| D 0.15 | -1.87e-25 | -4.69e-21 | -4.51e-17 | -2.98e-13 | 6.57e-17 | 1.40e-50 / 3.65e-50 |
| D 0.2 | -4.53e-25 | -1.16e-20 | -1.18e-16 | -8.33e-13 | 9.46e-17 | 3.14e-50 / 8.19e-50 |
| D 0.3 | -4.52e-24 | -1.27e-19 | -1.47e-15 | -1.17e-11 | 4.85e-16 | 1.92e-49 / 4.95e-49 |

S, variant A:

| Source | a2 | a3 | ΔC | R | RMS / max residual |
|---|---:|---:|---:|---:|---:|
| EA 0.02 | 2.24e-23 | 4.46e-19 | -1.32e-16 | 2.36e-18 | 1.41e-46 / 3.51e-46 |
| EA 0.04 | -3.27e-22 | -1.02e-17 | 4.56e-15 | 1.35e-17 | 1.52e-46 / 4.67e-46 |
| EA 0.08 | -6.82e-21 | -1.95e-16 | 8.25e-14 | 6.43e-17 | 5.61e-45 / 1.36e-44 |
| EA 0.12 | -2.64e-20 | -7.08e-16 | 2.85e-13 | 1.03e-16 | 2.85e-44 / 6.74e-44 |
| EA 0.16 | -3.64e-20 | -7.03e-16 | 1.98e-13 | 5.68e-17 | 6.26e-44 / 1.46e-43 |
| EA 0.2 | 7.36e-20 | 3.54e-15 | -1.92e-12 | 1.81e-16 | 4.20e-44 / 9.44e-44 |
| EA 0.3 | 3.72e-18 | 1.26e-13 | -5.89e-11 | 2.71e-15 | 2.20e-42 / 5.21e-42 |
| EG 0.02 | 4.20e-23 | 1.02e-18 | -3.77e-16 | 5.99e-18 | 1.58e-46 / 3.88e-46 |
| EG 0.04 | -6.71e-24 | -9.69e-19 | 6.35e-16 | 1.44e-18 | 4.54e-46 / 1.16e-45 |
| EG 0.08 | -2.43e-21 | -7.22e-17 | 3.13e-14 | 2.70e-17 | 8.59e-46 / 2.42e-45 |
| EG 0.12 | -1.22e-20 | -3.47e-16 | 1.46e-13 | 5.81e-17 | 9.64e-45 / 2.37e-44 |
| EG 0.16 | -3.17e-20 | -8.65e-16 | 3.53e-13 | 8.20e-17 | 3.15e-44 / 7.54e-44 |
| EG 0.2 | -5.54e-20 | -1.39e-15 | 5.32e-13 | 8.48e-17 | 6.71e-44 / 1.59e-43 |
| EG 0.3 | 4.68e-20 | 3.48e-15 | -2.10e-12 | 9.44e-17 | 1.28e-43 / 2.94e-43 |
| T3 0.05 | 2.80e-22 | 7.13e-18 | -2.76e-15 | 7.95e-18 | 8.48e-46 / 2.06e-45 |
| T3 0.15 | 2.78e-21 | 7.08e-17 | -2.74e-14 | 8.47e-18 | 8.42e-45 / 2.04e-44 |
| T3 0.3 | 1.55e-20 | 3.94e-16 | -1.53e-13 | 1.10e-17 | 4.69e-44 / 1.14e-43 |
| D 0.05 | 7.51e-22 | 1.91e-17 | -7.40e-15 | 8.14e-18 | 2.28e-45 / 5.54e-45 |
| D 0.1 | 3.16e-21 | 8.02e-17 | -3.10e-14 | 8.50e-18 | 9.81e-45 / 2.39e-44 |
| D 0.15 | 8.26e-21 | 2.16e-16 | -8.54e-14 | 1.00e-17 | 2.52e-44 / 6.13e-44 |
| D 0.2 | 2.55e-20 | 7.36e-16 | -3.13e-13 | 1.88e-17 | 5.90e-44 / 1.43e-43 |
| D 0.3 | 4.29e-19 | 1.37e-14 | -6.18e-12 | 1.44e-16 | 4.76e-43 / 1.09e-42 |

S, variant B:

| Source | a1 | a2 | a3 | ΔC | R | RMS / max residual |
|---|---:|---:|---:|---:|---:|---:|
| EA 0.02 | 2.06e-26 | 7.53e-22 | 9.21e-18 | -2.27e-15 | 4.88e-17 | 3.20e-47 / 8.08e-47 |
| EA 0.04 | 1.76e-26 | 2.95e-22 | -2.74e-18 | 2.74e-15 | 3.63e-18 | 9.76e-47 / 2.52e-46 |
| EA 0.08 | -8.42e-25 | -3.66e-20 | -5.53e-16 | 1.70e-13 | 1.82e-16 | 8.23e-47 / 2.59e-46 |
| EA 0.12 | -4.27e-24 | -1.78e-19 | -2.52e-15 | 7.28e-13 | 3.66e-16 | 1.40e-45 / 3.48e-45 |
| EA 0.16 | -9.38e-24 | -3.68e-19 | -4.69e-15 | 1.17e-12 | 3.79e-16 | 4.07e-45 / 9.79e-45 |
| EA 0.2 | -6.27e-24 | -1.48e-19 | 8.83e-16 | -1.27e-12 | 4.50e-17 | 4.94e-45 / 1.19e-44 |
| EA 0.3 | 3.30e-22 | 1.54e-17 | 2.66e-13 | -9.32e-11 | 5.73e-15 | 1.07e-43 / 2.50e-43 |
| EG 0.02 | 2.33e-26 | 8.65e-22 | 1.09e-17 | -2.79e-15 | 6.42e-17 | 3.28e-47 / 8.24e-47 |
| EG 0.04 | 6.59e-26 | 2.33e-21 | 2.70e-17 | -6.20e-15 | 4.00e-17 | 1.18e-46 / 3.00e-46 |
| EG 0.08 | -1.21e-25 | -6.73e-21 | -1.24e-16 | 4.39e-14 | 4.63e-17 | 2.91e-46 / 7.74e-46 |
| EG 0.12 | -1.45e-24 | -6.34e-20 | -9.61e-16 | 2.96e-13 | 1.61e-16 | 1.43e-46 / 4.30e-46 |
| EG 0.16 | -4.73e-24 | -1.99e-19 | -2.87e-15 | 8.43e-13 | 2.72e-16 | 1.06e-45 / 2.87e-45 |
| EG 0.2 | -1.01e-23 | -4.12e-19 | -5.67e-15 | 1.58e-12 | 3.45e-16 | 3.28e-45 / 8.25e-45 |
| EG 0.3 | -1.91e-23 | -6.29e-19 | -4.63e-15 | -1.21e-13 | 1.25e-16 | 1.04e-44 / 2.56e-44 |
| T3 0.05 | 1.25e-25 | 4.70e-21 | 6.02e-17 | -1.57e-14 | 6.71e-17 | 1.65e-46 / 4.14e-46 |
| T3 0.15 | 1.24e-24 | 4.67e-20 | 5.98e-16 | -1.56e-13 | 7.15e-17 | 1.64e-45 / 4.11e-45 |
| T3 0.3 | 6.90e-24 | 2.60e-19 | 3.33e-15 | -8.69e-13 | 9.28e-17 | 9.13e-45 / 2.29e-44 |
| D 0.05 | 3.36e-25 | 1.26e-20 | 1.62e-16 | -4.22e-14 | 6.89e-17 | 4.44e-46 / 1.11e-45 |
| D 0.1 | 1.44e-24 | 5.43e-20 | 6.94e-16 | -1.81e-13 | 7.35e-17 | 1.93e-45 / 4.84e-45 |
| D 0.15 | 3.71e-24 | 1.39e-19 | 1.79e-15 | -4.70e-13 | 8.30e-17 | 5.00e-45 / 1.26e-44 |
| D 0.2 | 8.70e-24 | 3.34e-19 | 4.43e-15 | -1.22e-12 | 1.13e-16 | 1.12e-44 / 2.82e-44 |
| D 0.3 | 7.09e-23 | 2.94e-18 | 4.38e-14 | -1.35e-11 | 4.61e-16 | 6.24e-44 / 1.54e-43 |

Across the requested refits, the largest relative changes for the 19 nonzero-signal sources all occur at `delayed_diagonal_0.05`:

| Channel / variant | Max relative change | Percent | Largest absolute change, all sources |
|---|---:|---:|---:|
| F / A | 1.46458e-6 | 1.46458e-4% | 5.88247e-11 |
| F / B | 8.22014e-6 | 8.22014e-4% | 9.23562e-11 |
| S / A | 2.23167e-6 | 2.23167e-4% | 5.89403e-11 |
| S / B | 1.27420e-5 | 1.27420e-3% | 9.31601e-11 |

The largest absolute changes above occur at `exp_axis_0.3`. In the protected controls, the maximum absolute shifts are 5.60279e-13 for F and 8.68614e-13 for S. The S-derived largest relative change over all 22 sources is 964.935 at `t3_axis_0.3`, again reflecting division by a near-zero primary coefficient. Using each S primary as its own reference gives a maximum nonzero-signal relative change of 1.27359e-5.

A supplementary truncation check on `exp_axis_0.3`, `delayed_diagonal_0.05`, and `t3_axis_0.3` retained variant B and the same sample/column counts, but replaced the two highest analytic powers with the next two subleading logarithms (`p=25, logstop=10`). The early coefficients grew by factors 11.0–872; at delayed amplitude 0.05, C_F shifted by 0.9233% and C_S by 1.3713% relative to the original F primary. This demonstrates substantial dependence on truncation choices. **The 8.22 ppm stability claim is restricted to the two requested additions to the production basis.** The supplementary check does not identify the correct asymptotic remainder.

Independent 160-digit mpmath Householder QR checked 18 fits: both requested variants and the supplementary truncation basis, both channels, for those three sources. All have full column rank. Early and leading-log coefficients agree with FLINT to at least 55 significant digits; early gains agree within 1e-38 relative, and stored leading gains and RMS residuals within 1e-23. All 132 main fits also passed a regression-weight normalization check. Local Wolfram Language verification returned `True` for `FullSimplify[D[t^j Log[t],t] == t^(j-1)(j Log[t]+1), Assumptions -> t>0 && Element[j,Integers] && j>=2]`, giving entropy factors −4π, −6π, −8π, −10π; an exact pseudoinverse example verified the ℓ¹ sensitivity normalization.

The supported conclusion is that **no stable, appreciable early-log signal is resolved in these fits**. Tiny early logarithms remain unexcluded, particularly outside the sampled temperature window. The requested test strengthens the numerical evidence beyond a basis that forbids early logs, while leaving a uniform fixed-source absence theorem unproved.

Reproduce from this directory with:

```powershell
python -I .\run_earlylog.py
python -I .\check_truncation.py
python -I .\verify_earlylog.py
python -I .\build_report.py
```

Artifacts: [earlylog_coefficients.csv](earlylog_coefficients.csv) contains all 88 requested augmented fits; [results.json](results.json) contains all 132 main fits, full residual vectors, and before/after SHA-256 hashes of the 25 inputs; [verification.json](verification.json), [truncation_check.json](truncation_check.json), and [wolfram_check.json](wolfram_check.json) record the checks. All writes stayed in this folder; Python bytecode generation was disabled before production imports.
