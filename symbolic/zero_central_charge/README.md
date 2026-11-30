# Attractors with vanishing central charge

This record supports Sec. 4, “Vanishing central charge,” and Appendix D.7. It checks the eight-modulus integer cubic, its Hessian and its resonant tensor in Eqs. (D.69)–(D.71), the six-modulus restriction, and the drift along the three-modulus critical curve with nonzero central charge.

Run the commands from the directory indicated for each group. Python uses the [repository requirements](../../requirements.txt). Evaluate each Wolfram file with `Get` in a fresh kernel.

## Implementation A

From `implementation_a/integer_model/scripts/`:

| Command | Check and output | Run time |
|---|---|---|
| `python -B exact_model.py --points` | Derives the fixed-charge jet and all covariant cubic components for the integer family. Writes `../data/covariant_cubic.csv` and `../data/exact_points.csv`. The normalized Hessian has multiplicities 6, 8 and 2 at eigenvalues 0, 2 and 6. | Full symbolic jet and five exact points, time unmeasured. |
| `python -B flow_runs.py` | Integrates the outward constrained flow for two couplings, two endpoint values, pure, random and control directions, and three amplitudes. Writes `../data/flow_*.csv` with measured and predicted log coefficients, trajectories and flat-mode fits. The `--pilot` flag writes a small run to `../qa/`. | Full run covers 312 cases. |
| `python -B flow_crosschecks.py` | Checks the result using the original complex-potential formula, unseeded fast profiles and shifted initial conditions. Writes `../qa/independent_flow_checks.csv`. | Runs additional nonlinear flows, time unmeasured. |
| `python -B check_outputs.py` | Reads the CSVs and checks the tensor identities, coverage and flow fits. Prints the record in `../qa/check_outputs.txt`, including a maximum normalized fast log-coefficient error of 2.31e−14. | About 1–2 s. |
| `Get["verify.wl"]` | Exact spectator Schur-complement check. Returns zero linear term, characteristic polynomial `h^6 (h-2)^8 (h-6)^2` and coupling-map block determinants `{3,3}`. | Seconds. |

`exact_point.py` supplies checks at axion-shifted endpoints and `flow_model.py` supplies the constrained flow equations.

From `implementation_a/branch_checks/scripts/`, run `python -B FILE.py` or evaluate the Wolfram files. The saved results are in `../data/`. The census scripts also use the cubic geometry from [the general-dimension implementation](../unaligned_theorem/general_n/).

| File | Check and output | Run time |
|---|---|---|
| `census.py` then `singular_charge_search.py` | Seeded random-charge and conditional searches, and local charge searches for singular cubics. Write the trial JSONL files and the census and singular-charge summaries. | Full search over many starts, time unmeasured. |
| `binary_orbits.py` and `check_spectrum.py` | Read the census outputs, check 192 charge round trips and cross-check Hessians on 132 cases. Write `binary_orbits.json` and `spectrum_check.json`. | Under 1 s each. |
| `exact_witness.py` and `precision_witness.py` | Independent exact jets and 110-digit finite differences for the six-modulus model. Write `exact_witness.json` and `precision_witness.json` with zero gradient, the mass spectrum and the resonant-tensor check. | Exact and high-precision checks, time unmeasured. |
| `verify.wl` | Verifies the six-modulus tensor, the binary case and the RN differential equation. Residuals are zero, as in `wolfram_result.txt`. | Seconds. |
| `optional_check.py` and `optional_nonzero.wl` | Recompute the three-modulus example with nonzero central charge. The spectrum is `c = (0,1,1,1,2,2)` at the tuned point and the selected resonance has norm approximately 2.67324. See `optional_check.json` and `optional_wolfram_result.txt`. | Exact and high-precision checks, time unmeasured for Python. |

## Implementation B

Run from `implementation_b/`. The two model scripts use the independently written `engine.py` Taylor-jet and covariant derivative routines. Other spectrum checks use `analyze.py` for eigensystems and projections.

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B rational8.py` | Prints the integer cubic, both nonzero Hessian blocks and the projected tensor for general couplings and endpoint modulus. The flat–slow–slow and flat–fast–fast components vanish. | About 9 s. |
| `python -B six_modulus.py` | Prints the six-modulus metric, mass spectrum and ordinary and covariant cubic checks. The Hessian eigenvalues are `(0^4,2^7,6)`. | About 3 s. |
| `python -B flow_check.py 1 1 pure` and `python -B flow_check.py 1 2 generic` | Integrate independent six-modulus exteriors and print the running fast coefficient and flat displacement. The recorded slopes are near 1.392820 and 0.696410 in `flow_pure.txt` and `flow_generic.txt`. | High-precision nonlinear flows, time unmeasured. |
| `python -B five_modulus_and_critical_curve.py` and `python -B offpoint_spectrum.py` | Check the five-modulus comparison and the three-modulus tuned point, then print the change in spectrum along its critical curve. | Symbolic and high-precision checks, time unmeasured. |
| `python -B rationality_obstruction.py` | Prints the singular-locus and rational-form checks for the specific six-modulus cubic. | Symbolic check, time unmeasured. |
