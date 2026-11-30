# Thermal logarithms on manifolds of attractors

These calculations support Appendix B.9 and Eq. (B.25), used for the isospectral attractor manifold in Sec. 4 and Appendix D.7. They check the absence of diagonal flat-mode couplings, the dependence of the thermal logarithm on the selected endpoint and the change in the logarithms in a control with varying masses.

Run the commands from their implementation folders using the [repository requirements](../../requirements.txt).

## Implementation A

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B verify_models.py` | Derives fixed-charge directional jets for the six- and eight-modulus examples. Checks the flat blocks, the fast coupling and the quadratic flat-direction forcing. Ends with `PASS`. | About 1 s. |
| `python -B verify_thermal.py` | Checks all 45 bilinear Legendre residues, moving-horizon data, flat scalar work and the non-isospectral control. Prints `-K**2/9` at quartic source order and `-4*K**2/9` for the lower mixed logarithm in the control. | About 3 s. |
| `Get["verify_legendre.wl"]` | A fresh Wolfram kernel returns five true checks, the exchange residues `{-8/225,0,-32/2025,-2/9,-2/9}` and response slopes `{1,1/3,4/45}`. | Seconds. |

## Implementation B

Use the stored `data_*_N120_nk112_2e-4_6e-2.json` files for fit and thermodynamic read-back. Replace `MODEL` with one of `circ`, `ctrlK`, `ctrlKs`, `delayed`, `flat0`, `flatA` or `flatB`, and replace `DATA.json` with its stored file. `symgen.py` supplies the symbolic perturbation hierarchy.

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B analytic_checks.py` | Tests the resonance and parity rules, the flat exchange and the non-isospectral control. Prints the fast coefficient `-4/9` and the expected control coefficients. | About 1 s. |
| `python -B extremal_sym.py MODEL` | Solves the extremal perturbation hierarchy and prints the endpoint shift and predicted log coefficients for comparison with the fits. | Varies with model, time unmeasured. |
| `python -B thermal_num.py MODEL 120 112 2e-4 6e-2` | Generates the thermal data at fixed `k` and reports the constraint residual by order. Writes one `data_*.json` file per model. | Production run, 112 high-precision collocation solves per series. |
| `python -B test_one.py MODEL` | Runs one temperature at 50, 70 and 90 collocation points. Prints residuals and changes between resolutions. | Three collocation solves, time unmeasured. |
| `python -B fit_log.py DATA.json 14 16` | Fits the scalar-work potential to logarithmic and analytic powers at two orders. Prints the extracted coefficients and residuals. | One fit order for `flatA` took about 7 s. |
| `python -B firstlaw_check.py DATA.json` | Compares the potential reconstructed from mass and entropy with the scalar work. For `flatA`, the maximum discrepancy through fifth order is 1.84e−58. | About 5 s for `flatA`. |
| `python -B horizon_shift.py DATA.json` | Fits the thermal flat coordinate at the horizon and compares its constant term with the extremal endpoint. Prints the fitted shifts. | Numerical read-back, time unmeasured. |
