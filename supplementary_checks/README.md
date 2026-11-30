# Supplementary checks

Independent checks of the results added in version 2.1 of the paper: soft minima in every Kähler sector, the
τ = 0 edge of the D0–D4 branch, integral D0–D4 charges with arbitrarily small exponents, the closed-form corrected
D0–D4 spectrum, the EM–CS charge condition, the horizon readings of the thermal coefficient, the amplitude-free
entropy–tide ratio and the fixed-source limits. Each folder is self-contained. Run the commands from that folder
with the environment of `requirements.txt` (Python 3.12 with NumPy, SciPy, SymPy and mpmath; `wolframscript` for the
`.wl` files). The scripts locate the repository root themselves; run times are listed in `SMOKE_TESTS.md`, Section 6.

| Folder | Paper element | Commands | What is checked |
|---|---|---|---|
| `soft_minima/` | Sec. 5; App. D.5, "Soft minima in every sector", Eq. (D.63) | `python -I verify_p1.py` | Hessian of the two-modulus normal form rebuilt from the cubic; Δ = ½[(1+χ)P + (1−χ)M]; the relations for P(−u), M(−u); the simple zero χ_*; the exceptional shapes b² = 0, 56/135, 16/27; a fixed-charge example at b = −2/9 in 90 digits |
| `tau_zero/` | App. D.6, τ = 0: V_eff/V_* = 1 − f⁴/21; saddles with f²/h → 21/2 and (V_sad/V_min − 1)/h² → 21/4 | `python -I verify_p4.py`; `wolframscript -file check_quartic.wl`; `python -I verify.py`; `wolframscript -file critical.wl` | exact relaxed quartic −1/21; stationary points and Hessian signatures at t = 0.99, 0.999, 0.9999 in 55 and 85 digits (`stationary.csv`, `summary.json`) |
| `integral_d0d4/` | Sec. 5 and App. D.6: charges (2KN,0,0;0,2N,2−2N), c_min ≃ 9√6/(56N), the representative (1440,0,0;0,8,−6); App. H.4, its thermal solutions | `python -I verify_p8.py`; `wolframscript -file check_sequence.wl`; `python -I verify_n1.py`; `python -I precision_check.py`; `python -I temperature_windows.py` | shape equation, sequence asymptotics, R_dec limit and lattice charge; exact attractor; extremal amplitude, E_S, E_F and the entropy–tide ratio at k = 10⁻⁴, 10⁻⁸, 10⁻¹² on two meshes and at 48 digits (`thermal.csv`, `precision.json`); 1% and 0.1% crossings (`temperature_windows.json`) |
| `corrected_spectrum/` | App. E.6, Eq. (E.18) | `python -I spectrum.py` | the closed-form corrected D0–D4 spectrum by exact cancellation, and the D0–D4 rows of Table 5 at 65 digits |
| `emcs_shifted_charge/` | Sec. 4 and App. F.1, the condition p¹ − x_* p⁰ ≠ 0 | `python -I emcs.py` | the attractor of λ = 0, (q₀,q₁;p⁰,p¹) = (1,0;1,1) with spectrum (1,2); the elimination (λ² − 1)(4λ² − 9) = 0 in the shifted frame |
| `horizon_readings/` | Sec. 3 and App. G.3, C_α = −(Q⁵/36)[ξ^α]K_ext = −Q[ξ^α]‖D_h‖², Eq. (G.36) | `python -I check.py`; `python -I horizon_fit.py`; `python -I fit_horizon.py` | curvature jet and inner fast solution; fits of the stored warm-horizon fields of `finite_source/production` against log k, four windows and bases (`central.csv`, `fit_variations.csv`) |
| `entropy_tide_ratio/` | Sec. 5, Eq. (5.3); App. G.3, Eq. (G.35); App. H.4 | `python -I check.py`; `python -I cy_horizons.py`; `python -I quartic_branch.py`; `python -I horizon_tides.py`; `python -I continue_weak.py` | R(c)/N_c² = tan(πc)/[π(2c+1)], H(c) and its limits; the ratio formed from the stored Calabi–Yau thermal solutions and from colder continuations (`generic.csv`, `source_limits.csv`, `weak_continuation.csv`) |
| `marginal_heat/` | App. G.3, ratio 4 on the quartically lifted direction | `python -I reproduce.py` | single-scalar thermal solutions with v = 1 + f⁴/3 (`thermal.csv`, `difference_samples.csv`) |
| `critical_slope/` | Sec. 5 and App. G.3, slope 128/(9π²) at c = 1/2 | `python -I reproduce.py`; `python -I crosscheck.py` | single-scalar thermal solutions with v = 1 + 3f²/4 and an independent Chebyshev solve (`thermal.csv`, `slopes.csv`, `crosscheck.csv`) |
| `fixed_source/` | App. G.4, "Fixed small source" | `wolframscript -file identities.wl` | metric-inverse, constraint, primitive and cross-coefficient identities used in the uniform estimates |
