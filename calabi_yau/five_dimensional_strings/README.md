# D0–D4 attractors and five-dimensional strings

The scripts verify the relation between the four-dimensional axion-free D0–D4 edge and the five-dimensional string equations in Appendix D.6, including the potential (D.64), the magnetic critical point (D.65)–(D.66), the oriented spectra (D.67) and Table 1 (`tab:fived`). Run the Python commands from this folder with the [repository requirements](../../requirements.txt).

| Command | Calculation and recorded output | Run time |
|---|---|---|
| `python -B 01_verify.py` | Exact D0–D4 potential checks, higher-precision critical-point checks and comparisons with the four-dimensional Hessian. Writes `01_verify.json` and prints the checks retained in `01_verify.log`. | Extended symbolic run, more than 90 s in the smoke-test environment. |
| `python -B 02_scan.py` | Scans charge rays in the bicubic and degree-18 models and computes the string modulus, central charge, oriented exponents, and tension and decay ratios. Writes `02_scan.json` and `02_scan.log`. | About 3 s. |
| `python -B 02b_ranges.py` | Refines the existence and stability windows in charge angle using the closed forms. Writes `02b_ranges.json` and `02b_ranges.log`. | About 34 s. |
| `python -B 03_decay.py` | Reads `02_scan.json` and screens elementary constituents and additional two-body BPS splits. Writes `03_decay.json` and `03_decay.log`. The paper's `R_dec` is the constituent comparison tabulated by `02_scan.py`. | Extended numerical search, with cost depending on the number of candidate splits. |
| `python -B 03b_decay_flow.py` | Reads `02_scan.json` and screens the two-body candidates with constituent-attractor flow checks. Writes `03b_decay_flow.json` and `03b_decay_flow.log`. | Extended numerical search with thousands of candidate flows. |
| `python -B 04_edge_plus.py` | Checks the opposite edge of the two-modulus family as a comparison. Writes `04_edge_plus.json` and `04_edge_plus.log`. | Full angle sweep, time unmeasured. |
| `python -B 05_general_n.py` | Tests the block Hessian relation on seeded three- and four-modulus cubics. Writes `05_general_n.json` and `05_general_n.log`. | About 4 s. |

`cubic4d.py` supplies the symbolic cubic prepotential, central charges and potential. `numcore.py` provides independent NumPy and mpmath evaluations used in the Hessian and spectrum comparisons.

For Table 1 round the full-precision rows in `02_scan.json` to the table precision. The first bicubic row uses the numerical scan at −18.435° and displays the angle of the exact ray `(3,-1)`, arctan(−1/3) = −18.43° at the printed precision. For degree 18 choose the −85° solution with `Y_ratio` near 7.5494 and include both orientations. The `R` field gives `R_dec`. The three bicubic rays have `R_dec` = 0.893, 0.857 and 0.866 at printed precision, and the degree-18 row has `R_dec` = 1.164. The degree-18 scan gives the existence threshold `psi_c = -83.026646 deg`.
