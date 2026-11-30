# Finite-temperature Calabi–Yau solutions

This record supports Sec. 5, Eq. (5.2), Fig. 3(c), and Appendix H.4 and its Table 7 (`tab:cythermo`). It tests the nonlinear entropy and free-energy law (G.29) and the horizon value (G.33) on the 18-U and B-U branches. The solvers read the generic boundary moduli and exterior comparisons from the repository's [survey flows](../survey/flows/).

Run the commands below from this folder using the Python environment in the [repository requirements](../../requirements.txt). The Python entry points import sibling modules. The commands use `-B` to keep bytecode caches out of the checkout.

| Entry point | Calculation and output | Run time |
|---|---|---|
| `python -B run_matched.py 18-U` | Solves for the thermal-minus-extremal profile on a shared mesh and extracts the differential ADM mass. Writes `data/18-U_*_matched.{csv,json}` with horizon values, thermodynamics and residuals. Use `B-U` for the bicubic. | Two temperatures for one source took about 5 s. Full grids solve 51 temperatures per standard source plus selected colder points. |
| `python -B run_bulk.py 18-U --cold` | Independent collocation and on-shell action quadrature. Writes `data/*_main.{csv,json}`, the extremal comparisons and throat profiles. The `fine` grid supplies resolution checks. | Two temperatures for one source took about 4 s. The full command runs 56 temperatures per source and adds colder points. |
| `python -B cy_precision.py 18-U --source generic --decade 12` | Direct subtraction of high-precision ADM masses from separate extremal and thermal solutions. Writes `data/18-U_mp_direct.json`, keyed by source, decade, precision and order. | High-precision run, with cost depending on mesh and precision. |
| `python -B analyze_thermodynamics.py` | Fits entropy and free energy separately in physical temperature after exact RN subtraction. Reads the archived data and writes `fit_summary.csv`, `fits.json`, `qa_summary.json`, `resolution.json`, `bulk_vs_matched.json` and `precision_comparison.json` under `data/`. | About 3 s. |
| `python -B amplitude_curve.py` | Solves 96 extremal exteriors along the two source families. Writes `data/amplitude_curve.csv` with the nonlinear line input for Fig. 3(c), including `ratio_pred_to_linear = (A_c/xi_c)^2`. Prints one line per sample. | Full extremal grid with one boundary-value solve per sample. |
| `python -B plot_thermodynamics.py` | Plots the thermal convergence and source-family diagnostics from the fit archive. Writes `plots/thermal_convergence.png` and `plots/source_family.png`. | About 3 s. |
| `Get["legendre_check.wl"]` | In a fresh Wolfram kernel, prints the Legendre Wronskian and reflected-branch checks, then two zero residuals for the constraint and ADM identities. The numerical record is `data/wolfram_checks.json`. | Seconds. |

`cy_geometry.py` defines the classical special geometry and its attractor eigenframes. `cy_solver.py` supplies the radial collocation and extremal-amplitude extraction. `cy_difference.py` implements the differential problem and `cy_thermo.py` supplies the thermodynamic observables. These modules are loaded by the entry points above.

For the production settings, run the following with each model in place of `MODEL`. The main and finer grids supply the comparisons in Appendix H.4.

```sh
python -B run_matched.py MODEL
python -B run_matched.py MODEL --grid matched_fine --source generic --source eps0.05 --source eps0.1
python -B run_matched.py MODEL --source eps2.5e-05 --source eps0.00025 --start-decade 8 --count 31 --no-cold
python -B run_bulk.py MODEL --cold
python -B run_bulk.py MODEL --grid fine --source generic --source eps0.05 --source eps0.1 --cold
python -B cy_precision.py MODEL --source generic --source eps0.05 --decade 12 --decade 15 --decade 18
python -B cy_precision.py MODEL --source generic --source eps0.05 --decade 24 --dps 64 --order 23 --width 0.9 --tag cold64
```

Generate the shared RN reference with `python -B run_bulk.py 18-U --source RN --count 21 --max-decade 16`, then run the fit, curve and diagnostic commands in the table. The 18 fitted source series give a maximum central coefficient discrepancy of 2.3e−8 at the paper's precision. For Table 7 use `A` from the six `*_main` rows and `xi_c`, `ratio_S`, `ratio_F`, `p_S_free` and `p_F_free` from their `*_matched_fine` rows in `data/fit_summary.csv`. The choice of grid for `A` affects the final printed digit in three rows. For Fig. 3(c) the marker ordinate is `ratio_S_to_linear - 1` in that CSV and the line ordinate is `ratio_pred_to_linear - 1` in `data/amplitude_curve.csv`.
