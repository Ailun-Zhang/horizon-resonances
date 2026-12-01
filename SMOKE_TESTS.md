# Smoke tests

Sections 1–3 record version 1.0 and use its paper numbering. Section 4 records version 2.0.

Date: 2026-11-03. Machine: Windows 11 x86-64 workstation. Python 3.12.13 (conda-forge build) with mpmath 1.4.1, SymPy 1.14.0, NumPy 2.5.1, SciPy 1.17.1, Matplotlib 3.11.0; **python-flint not installed**. Wolfram Language 15.0.0 (local kernel, called through wolframscript).

## Procedure

Every test below was run from this repository in its final form (Python tests and Wolfram tests 1–6 after the public-release edits of `PATCHES.md`), from the folder of the script, with `python -I -B` (`-B` only keeps the process from writing bytecode); quick entry points only. Before and after each Python test the SHA-256 of every file was recorded. Files that the run rewrote were compared with the stored copies and then restored, files created by the run (caches) were deleted, and the repository was confirmed to be identical to its committed state after every test.

"Unchanged" below means that after the run every stored file, including the outputs the script rewrites, was byte-identical to the committed version.

## 1. Python entry points

| ID | Folder | Command | Time (s) | Exit | Stored outputs after the run | Result |
|---|---|---|---:|---:|---|---|
| F1 | `finite_source` | `python -I derived_numbers.py` | 0.1 | 0 | unchanged (`derived_numbers.json`) | 51/51 numbers of the paper agree (Sec. 3, Fig. 2, App. H, Table 6) |
| F2 | `finite_source/coefficient_validation` | `python -I audit_results.py` | 0.0 | 0 | unchanged (`data/readback_audit.json`) | production hashes unchanged; refined coefficients and bounds re-derived |
| F3 | `finite_source/coefficient_validation` | `python -I build_validation_report.py` | 0.0 | 0 | unchanged (`VALIDATION.md`) | pass |
| F4 | `finite_source/early_log_test` | `python -I build_report.py` | 0.0 | 0 | unchanged (`REPORT.md`) | pass; 18 QR checks |
| F5 | `finite_source/production` | `python -I build_report.py` | 0.0 | 0 | unchanged (`REPORT.md`) | pass |
| C1 | `calabi_yau` | `python -I derived_numbers.py` | 0.1 | 0 | unchanged (`derived_numbers.json`) | 117/117 numbers agree, no rounding warnings |
| C2 | `calabi_yau/alignment_audit` | `python -I check_alignment.py` | 0.3 | 0 | unchanged (`alignment_audit.json`) | 72+42 aligned with {0,1,1,2}; 51+250 unaligned; 150+161 controls not aligned |
| C3 | `calabi_yau/alignment_audit` | `python -I fourderiv_fullsample.py` | 0.0 | 0 | unchanged (`fourderiv_fullsample.json`) | largest uniform rescaling 2.6313 (D ≥ 100) and 1.3157 (D ≥ 1000) |
| C4 | `calabi_yau/survey` | `python -I rerun_all.py` (default: read-back QA) | 2.7 | 0 | unchanged (`QA.json`, `rerun_logs/verify_delivery.py.log`) | 45/45 delivery checks |
| C5 | `calabi_yau/alpha_full_sample` | `python -I summarize_verify.py` | 1.6 | 0 | unchanged (`summary.json`, `all_results.json`, `verification.json`) | QA PASS, 7,456 nodes; survivors 35/35, 35/35, 37/38, 38/38 |
| C6 | `calabi_yau/alpha_full_sample` | `python -I final_qa.py` | 0.4 | 0 | unchanged (`artifact_manifest.json`, `final_qa.json`) | PASS; hashes of the survey inputs unchanged |
| C7 | `calabi_yau/second_implementation` | `python -I validate.py` | 0.4 | 0 | unchanged (`validate.log`) | potential and jets agree to ≤ 5e−40 |
| C8 | `calabi_yau/second_implementation` | `python -I chunk1.py` | 1.0 | 0 | unchanged (`chunk1_mp.log`, `chunk1_full.log`) | exact Γ = (9 − √33)/15, spectrum confirmed |
| S1 | `symbolic/selection_rule` | `python -I rerun_all.py --validate-only` | 0.7 | 0 | `QA.json` rewritten with 28 checks (stored record: 31, see `PATCHES.md` §2.5); `document_qa.json` with the word counts of the edited documents; run times in `rerun_results.json` and the two `*_rerun.log` | PASS |
| S2 | `symbolic/selection_rule` | `python -I beyond_counterexample.py` | 1.2 | 0 | unchanged (`beyond_counterexample.json`) | assertions passed |
| S3 | `symbolic/unaligned_theorem` | `python -I reproduce_examples.py` | 1.5 | 0 | unchanged (`example_crosschecks.json`) | B-U and 18-U spectra at 85 digits (residuals 3e−86, 4e−85) |
| S4 | `symbolic/unaligned_theorem` | `python -I verify_hessian.py` | 1.7 | 0 | unchanged (`hessian_verification.json`) | exact zero residuals |
| S5 | `symbolic/unaligned_theorem` | `python -I check_unaligned_appendix.py` | 75.1 | 0 | unchanged (prints only) | appendix formulae reproduced; largest min eig S over the stable region 1.99983 < 2 |
| S6 | `symbolic/unaligned_theorem/general_n` | `python -I high_precision.py --n 4 --ensemble broad` | 0.2 | 0 | `*_70digit.jsonl` unchanged; summary differs only in its run-time field | pass |
| S7 | `symbolic/unaligned_theorem/general_n` | `python -I high_precision.py --n 3 --ensemble broad` | 0.9 | 0 | as S6 | pass |
| S8 | `symbolic/unaligned_theorem` | `python -I family_crosschecks.py` | 1.7 | 0 | unchanged (`family_crosschecks.json`) | 35 + 38 minima mapped; errors 7.1e−53, 6.1e−53 |
| S9 | `symbolic/model_probes` | `python -I validate_results.py` | 0.1 | 0 | `QA.json` rewritten with 94 checks (stored record: 96, see `PATCHES.md` §2.5) | PASS, including the 7 report-link checks |
| S10 | `symbolic/model_probes` | `python -I emcs_scan.py` | 10.0 | 0 | unchanged (`emcs_scan.json`, `emcs_symbolic.txt`, `emcs_lambda_scan.png`) | pass |
| S11 | `symbolic/ir_dictionary` | `python -I linear_check.py` | 5.3 | 0 | unchanged (`linear_check.json`) | area and work entropies agree to < 2e−59 |
| S12 | `symbolic/ir_dictionary` | `python -I marginal_numerics.py` | 5.6 | 0 | unchanged (`marginal_numerics.json`) | pass |
| S13 | `symbolic/appendix_checks` | `python -I check_alignment_counterexample.py` | 1.3 | 0 | unchanged (`alignment_counterexample.txt`) | V = 18, h = {0,2,2,6}, alignment wedge ≠ 0 |
| G1 | `figures` | `python -I figA_spectra.py` | 1.0 | 0 | PNGs (300, 600 dpi) and check file unchanged; PDF identical except its creation date | Figure 1 reproduced |
| G2 | `figures` | `python -I figC_finite_source.py` | 1.1 | 0 | as G1 | Figure 2 reproduced |
| G3 | `figures` | `python -I figB_cy_landscape.py` | 2.6 | 0 | as G1 | Figure 3 reproduced; built-in assertions pass |

## 2. Wolfram Language checks

| ID | Folder | Command | Result |
|---|---|---|---|
| W1 | `symbolic/appendix_checks` | `wolframscript -file parent_checks.wl` | `parent_wolfram_results.json` rewritten, identical; all residuals 0; −16k⁵/225, 4/45, −16/11025, 277/750, 0.856… |
| W2 | `symbolic/appendix_checks` | `wolframscript -file selection_recompute.wl` | `selection_recompute_results.json` rewritten, identical; all residuals 0; λ = ±1, ±3/2; Γ to 50 digits |
| W3 | `symbolic/appendix_checks` | `Get` of `thermal_wolfram_checks.wl` | {0, −2πθ⁴(c1 + log θ (5c1 + 2c2 + 5c2 log θ)), 0, 0, −144/625, −0.2304}, as recorded in `thermal_wolfram_checks.md` |
| W4 | `symbolic/ir_dictionary` | `TestReport` of `verification.wlt`, `marginal_checks.wlt` | 21/21 and 12/12 tests succeed |
| W5 | `finite_source/coefficient_validation` | `Get` of `wolfram_qr_check.wl`, then `wolfram_numeric_check.wl` | 35/35 decimal checks pass (7 per refined series) |
| W6 | `symbolic/unaligned_theorem/general_n` | `Get` of `verify_counterexample.wl` | exact counterexample data returned (zero gradient, normalized Hessian), spectrum {2(110∓√2233)/121, 2, 398/121, 6, 3902/121} |
| W7 | all 62 `*.wl`/`*.wlt` files | parsed without evaluation and compared with the original records | every file parses; the parsed expressions are identical to the originals (the public-release edits touch comments only) |

## 3. Other entry points

* `symbolic/author_package/check_author_package.py PATH/TO/Resonance_Reproducibility --workdir <temporary folder>` (needs the earlier package, which is not redistributed): 35/35 hashes match, the 12 regenerated JSON files equal the shipped ones, 32 s. This was run before the public-release edits, which did not touch the checker or its hash list.
* `calabi_yau/alignment_audit/independent_alpha_d0d4.py` was stopped after 200 s (symbolic simplification); it is listed among the long runs in `README.md`.
* Before the public-release edits, the package was also run from an unrelated directory (the tests F1, F2, C1, C2, C6, S3, G2, G3 and W1, with identical outputs), confirming that every cross-folder read (`unaligned_theorem` → `calabi_yau/survey`, `coefficient_validation` → `production`, `alpha_full_sample` → `survey`, figures → data folders) and the Wolfram output paths resolve inside the package.

**Not run.** Everything listed as long in `README.md` (Section 5), and every step that needs python-flint: `finite_source/production/regenerate.py --checks-only` and `finite_source/early_log_test/verify_earlylog.py` stop with `ModuleNotFoundError: No module named 'flint'` when python-flint is not installed. Their stored outputs are checked by F1–F5 and W5.

## 4. Version 2.0 checks

Run date 2026-11-24. The checks used the Python 3.12.13 conda-forge interpreter on Windows 11 x86-64 with the pinned NumPy, SciPy, SymPy, mpmath and Matplotlib versions. The run set `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `MKL_NUM_THREADS=1` and `PYTHONUTF8=1`, with the Matplotlib cache in a temporary directory. Each `python` below denotes that interpreter. Run each command from the given folder. Times are wall seconds.

All commands in the six tables exited 0. Short thermal solves deliberately used two temperatures. Their changed files were compared with the corresponding archived records, then restored byte for byte. The fit, diagnostic plots, string scans and zero-central-charge read-back checks reproduced their stored outputs byte for byte.

### 4.1 Finite-temperature Calabi–Yau

Working directory `calabi_yau/finite_temperature/`.

| Command | Seconds | Output |
|---|---:|---|
| `python -B analyze_thermodynamics.py` | 2.9 | Reproduced the six fit and comparison files. The QA file has 18 source series and 856 primary points. The maximum central discrepancies are 2.24e−8 for entropy and 1.45e−8 for free energy. |
| `python -B run_matched.py 18-U --source generic --start-decade 3 --max-decade 4 --count 2 --no-cold` | 4.6 | Matched ADM solve at two temperatures. A = 0.026325619627756647 and maximum constraint residual 2.39e−16. |
| `python -B plot_thermodynamics.py` | 2.5 | Regenerated both archived diagnostic PNGs byte for byte. |
| `python -B run_bulk.py 18-U --source RN --count 2 --max-decade 4` | 3.7 | A = 0 and the maximum constraint residual across both temperatures is 0. |
| `python -B run_bulk.py B-U --source generic --count 2 --max-decade 4` | 4.2 | On-shell action route and repository exterior comparison. A = 0.023308430894345013 and maximum constraint residual 1.34e−16. |
| `python -B -c "import csv; from pathlib import Path; rows=list(csv.DictReader(Path('data/amplitude_curve.csv').open())); assert len(rows)==96; print('Amplitude rows:', len(rows), sorted({r['model'] for r in rows}))"` | <0.1 | `Amplitude rows: 96 ['18-U', 'B-U']`. |

The bulk driver initially failed at its diagnostic print. The driver now reads the tangent used by the print from the selected source tuple. Both bulk commands in the table are from the corrected driver.

### 4.2 Five-dimensional strings

Working directory `calabi_yau/five_dimensional_strings/`.

| Command | Seconds | Output |
|---|---:|---|
| `python -B 02_scan.py` | 3.0 | `02_scan.json` and `02_scan.log` reproduced. The log includes the four charge rays in Table 1 and both signs of the momentum for degree 18. |
| `python -B 02b_ranges.py` | 33.5 | The range output reproduced, including the degree-18 threshold `psi_c = -83.026646 deg`. |
| `python -B 05_general_n.py` | 3.7 | The JSON and log reproduced, including the four-modulus spectral comparisons. NumPy emitted an invalid-value warning from the fractional-power evaluation. |

### 4.3 Hamilton–Jacobi and renormalization-group form

Folder paths in this table are relative to `symbolic/renormalization_group_form/`.

| Folder | Command | Seconds | Output |
|---|---|---:|---|
| `implementation_a` | `python -B verify_derivations.py` | 5.1 | All assertions passed, including 20/3 for the electric squared-log prefactor and the 95-digit Legendre checks. |
| `implementation_b` | `python -B s1_hj_checks.py` | 4.3 | Zero Hamilton–Jacobi and fixed-temperature Legendre residuals. |
| `implementation_b` | `python -B s3_single_field_checks.py` | 1.0 | Single-field coefficient −16/11025 and half-integer coefficients 1/8, 9/128 and 225/8192. |
| `implementation_b` | `python -B s4_direct_quartic.py` | 5.5 | `k^5 log k` coefficient `-4*gamma**2/9`. |
| `implementation_b` | `python -B s5_nonlinear_law.py` | 4.6 | `ALL OK`. The two numerical cubic coefficients agree with their predictions to 1.76e−11 and 4.54e−9 in relative terms. |
| `implementation_b` | `python -B s6_legendre_conversion.py` | 5.7 | Exact RN residual 0 and successful fractional-power check. |

### 4.4 Vanishing central charge

Folder paths in this table are relative to `symbolic/zero_central_charge/`.

| Folder | Command | Seconds | Output |
|---|---|---:|---|
| `implementation_a/integer_model/scripts` | `python -B check_outputs.py` | 1.4 | Validated 312 flow cases. Largest normalized fast log-coefficient error 2.31e−14. |
| `implementation_a/branch_checks/scripts` | `python -B binary_orbits.py` | 0.4 | 192 charge round trips with maximum error 1.44e−15. |
| `implementation_a/branch_checks/scripts` | `python -B check_spectrum.py` | 0.5 | 132 spectra, maximum Hessian discrepancy 2.13e−14. |
| `implementation_b` | `python -B six_modulus.py` | 2.8 | Recovered the six-modulus spectrum and the covariant derivative `2*eta*(4*sqrt(3) + 7)/L**2`. |
| `implementation_b` | `python -B rational8.py` | 8.7 | Characteristic polynomial `lambda**6*(lambda - 6)**2*(lambda - 2)**8` and zero flat–slow–slow and flat–fast–fast components. |

### 4.5 Manifolds of attractors

Folder paths in this table are relative to `symbolic/manifolds_of_attractors/`.

| Folder | Command | Seconds | Output |
|---|---|---:|---|
| `implementation_a` | `python -B verify_thermal.py` | 2.6 | `PASS`. Includes the two control log coefficients `-K**2/9` and `-4*K**2/9`. |
| `implementation_a` | `python -B verify_models.py` | 1.0 | `PASS`. Exact jets and the flat-direction forcing check. |
| `implementation_b` | `python -B analytic_checks.py` | 0.8 | Fast exchange −4/9, flat exchange in the control and the even mixed cubic input. |
| `implementation_b` | `python -B firstlaw_check.py data_flatA_N120_nk112_2e-4_6e-2.json` | 5.4 | Largest scalar-work versus mass-and-entropy discrepancy 1.84e−58 through fifth source order. |
| `implementation_b` | `python -B fit_log.py data_flatA_N120_nk112_2e-4_6e-2.json 14` | 7.3 | Restricted quartic `k^5 log k` coefficient −0.01777777777777679 and residual 3.92e−48. |

### 4.6 Gauged STU

Folder paths in this table are relative to `symbolic/gauged_stu/`.

| Folder | Command | Seconds | Output |
|---|---|---:|---|
| `implementation_a` | `python -B verify_stu.py` | 3.3 | All exact checks passed. The two electric mass blocks have eigenvalues 14/9, 8/5 and 76/45. |
| `implementation_a` | `python -B check_throat.py` | 1.1 | Unequal-charge exponents 0.843709624716, 0.860147050874 and 0.892439904947, each twice. |
| `implementation_b` | `python -B h_veff_identity.py` | 3.4 | Both gradients vanish and the second- and third-derivative identities are true. |
| `implementation_b` | `python -B -c "import numpy as np; r=np.load('d_scan_rows.npy', allow_pickle=False); print(r.shape); print(r[:2]); print(r.min(axis=0)); print(r.max(axis=0))"` | 0.1 | Stored array shape `(4484, 7)` and largest mass 5.97889127. |

The Table 1 read-back used the full-precision JSON values and the exact first charge ray for its displayed angle. The Table 7 read-back used the `*_main` amplitudes and `*_matched_fine` fit columns. All 80 numeric entries and all five momentum orientations agree at the printed precision.

### 4.7 Wolfram Language and extended runs

The official Wolfram Language 15.0 evaluator ran each `Get` in a separate session. Run the relative command `Get["FILE.wl"]` in a fresh kernel from the folder containing the listed file.

| File | Output |
|---|---|
| `calabi_yau/finite_temperature/legendre_check.wl` | Zero Wronskian, constraint and ADM residuals. At the two physical exponents the asymptotic reflected-branch relative discrepancies are about 2.0e−13 and 2.1e−11. |
| `symbolic/renormalization_group_form/implementation_a/verify_derivations.wl` | `passed = 27` and `failed = {}`. |
| `symbolic/manifolds_of_attractors/implementation_a/verify_legendre.wl` | Five true checks, residues `{-8/225,0,-32/2025,-2/9,-2/9}`, slopes `{1,1/3,4/45}`. |
| `symbolic/zero_central_charge/implementation_a/branch_checks/scripts/verify.wl` | Three zero quadratic residuals and zero remaining-channel and RN residuals. |
| `symbolic/zero_central_charge/implementation_a/branch_checks/scripts/optional_nonzero.wl` | Six zero gradient components and the tuned characteristic polynomial `h (h-2)^3 (h-6)^2`. |
| `symbolic/zero_central_charge/implementation_a/integer_model/scripts/verify.wl` | V = 2, linear term 0, characteristic polynomial `h^6 (h-2)^8 (h-6)^2`, and coupling-map determinants `{3,3}`. |
| `symbolic/gauged_stu/implementation_a/crosscheck.wl` | All seven identities returned True. |

Two extended checks reached the 90 s limit. `python -B 01_verify.py` in `calabi_yau/five_dimensional_strings/` printed zero potential residuals for both geometries and a maximum relative discrepancy of 3.25e−15 on 94 random samples before timing out. `python -B s2_recursion_12.py` in `symbolic/renormalization_group_form/implementation_b/` timed out before producing stdout. The completed reference outputs are `01_verify.log`, `01_verify.json` and `s2_recursion_12.log`. Full production runs are listed in the folder READMEs.

### 4.8 Consistency scripts and Figure 3

| Folder | Command | Seconds | Output |
|---|---|---:|---|
| `finite_source` | `python -I -B derived_numbers.py` | 0.06 | 51/51 checks pass. `derived_numbers.json` differs from the version 1.0 file only in the table labels, which now follow the numbering of the arXiv version (`PATCHES.md`, Section 3). |
| `calabi_yau` | `python -I -B derived_numbers.py` | 0.13 | 117/117 checks pass with no rounding warnings; table labels as above. |
| `figures` | `python -I figB_cy_landscape.py` | 2.7 | Figure 3 with all three panels, panel (c) drawn from `calabi_yau/finite_temperature/data`. The PNGs (300 and 600 dpi) and the check file are identical to those of the figure in the paper, and the PDF differs only in its creation date. The built-in assertions pass, and the plotted fits lie within 2.24e−8 of the nonlinear prediction. |

## 5. Additions of 2026-11-27

Date: 2026-11-27, same machine and Python packages as Section 4. The folder `symbolic/matching_proofs/` was copied to a scratch directory and every entry point below was run there with `python -B` from its folder; the regenerated outputs were compared with the stored ones after removing lines that report timings or software versions. Every run exited with 0 and every compared output is identical.

| ID | Folder | Command | Time (s) | Exit | Compared outputs |
|---|---|---|---:|---:|---|
| N1 | `symbolic/matching_proofs/implementation_a` | `python -B check_inner.py` | 2.0 | 0 | identical: `inner.log` |
| N2 | `symbolic/matching_proofs/implementation_a` | `python -B check_real.py` | 2.2 | 0 | identical: `real.log` |
| N3 | `symbolic/matching_proofs/implementation_b` | `python -B ref_flux.py` | 0.4 | 0 | identical: `ref_flux.log` |
| N4 | `symbolic/matching_proofs/implementation_b` | `python -B ref_inner.py` | 2.4 | 0 | identical: `ref_inner.log` |
| N5 | `symbolic/matching_proofs/implementation_b` | `python -B ref_model.py` | 109.4 | 0 | identical: `ref_model.log` |
| N6 | `symbolic/matching_proofs/implementation_b` | `python -B ref_real.py` | 1.4 | 0 | identical: `ref_real.log` |
| N7 | `symbolic/matching_proofs/implementation_b` | `python -B ref_real_num.py` | 62.1 | 0 | identical: `ref_real_num.log` |

## 6. Additions of 2026-11-28 (version 2.1)

Run from the folder given, on the machine of Section 1. Every script finished with exit code 0; the regenerated
CSV and JSON files in `supplementary_checks/` equal the stored ones apart from run-time fields, and
`parent_wolfram_results.json` differs from version 2.0 only in `quantum_prefactor_conditional`, now
(27/8π)^{1/4} = 1.01807782….

| ID | Folder | Command | Seconds | Exit |
|---|---|---|---:|---:|
| S1 | `supplementary_checks/soft_minima` | `python -I verify_p1.py` | 2 | 0 |
| S2 | `supplementary_checks/fixed_source` | `wolframscript -file identities.wl` | 3 | 0 |
| S3 | `supplementary_checks/horizon_readings` | `python -I check.py` | 1 | 0 |
| S4 | `supplementary_checks/horizon_readings` | `python -I horizon_fit.py` | 0 | 0 |
| S5 | `supplementary_checks/horizon_readings` | `python -I fit_horizon.py` | 4 | 0 |
| S6 | `supplementary_checks/tau_zero` | `python -I verify_p4.py` | 4 | 0 |
| S7 | `supplementary_checks/tau_zero` | `wolframscript -file check_quartic.wl` | 3 | 0 |
| S8 | `supplementary_checks/tau_zero` | `python -I verify.py` | 2 | 0 |
| S9 | `supplementary_checks/tau_zero` | `wolframscript -file critical.wl` | 2 | 0 |
| S10 | `supplementary_checks/corrected_spectrum` | `python -I spectrum.py` | 2 | 0 |
| S11 | `supplementary_checks/emcs_shifted_charge` | `python -I emcs.py` | 1 | 0 |
| S12 | `supplementary_checks/entropy_tide_ratio` | `python -I check.py` | 1 | 0 |
| S13 | `supplementary_checks/entropy_tide_ratio` | `python -I cy_horizons.py` | 0 | 0 |
| S14 | `supplementary_checks/entropy_tide_ratio` | `python -I quartic_branch.py` | 7 | 0 |
| S15 | `supplementary_checks/entropy_tide_ratio` | `python -I horizon_tides.py` | 13 | 0 |
| S16 | `supplementary_checks/entropy_tide_ratio` | `python -I continue_weak.py` | 32 | 0 |
| S17 | `supplementary_checks/marginal_heat` | `python -I reproduce.py` | 2 | 0 |
| S18 | `supplementary_checks/critical_slope` | `python -I reproduce.py` | 2 | 0 |
| S19 | `supplementary_checks/critical_slope` | `python -I crosscheck.py` | 1 | 0 |
| S20 | `supplementary_checks/integral_d0d4` | `python -I verify_p8.py` | 7 | 0 |
| S21 | `supplementary_checks/integral_d0d4` | `wolframscript -file check_sequence.wl` | 4 | 0 |
| S22 | `supplementary_checks/integral_d0d4` | `python -I verify_n1.py` | 7 | 0 |
| S23 | `supplementary_checks/integral_d0d4` | `python -I precision_check.py` | 22 | 0 |
| S24 | `supplementary_checks/integral_d0d4` | `python -I temperature_windows.py` | 15 | 0 |
| S25 | `symbolic/appendix_checks` | `wolframscript -file parent_checks.wl` | 5 | 0 |

## 7. Manifest check in a working folder (2026-12-01)

`make_manifest.py` leaves out the local files that `.gitignore` lists: virtual environments, caches, LaTeX build files, and files of operating systems and editors. Before this date the check reported 450 files of the `.venv/` that the Quick start creates as extra and ended with exit code 1. The states below were set up in fresh clones, each followed by `python -I make_manifest.py --check`.

| ID | State of the folder | Result | Exit code |
|---|---|---|---:|
| M1 | fresh clone | 950 listed, 0 changed, 0 missing, 0 extra | 0 |
| M2 | after `python -m venv .venv` | 950 listed, 0 changed, 0 missing, 0 extra | 0 |
| M3 | M2 plus a second environment `myenv/`, `__pycache__/`, `.DS_Store`, `.vscode/`, `.ipynb_checkpoints/` and a LaTeX `.aux` file | 950 listed, 0 changed, 0 missing, 0 extra | 0 |
| M4 | M3 plus a stray `notes.txt`, one listed file edited and one deleted | 950 listed, 1 changed, 1 missing, 1 extra | 1 |
| M5 | fresh clone after the remaining commands of the Quick start | 950 listed, 3 changed, 0 missing, 0 extra: the three redrawn PDFs in `figures/out/`, which differ from the released files only in the creation date (7 to 9 bytes each) | 1 |
