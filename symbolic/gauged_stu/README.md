# Gauged SO(8) STU attractors

This record supports Appendix F.2, Eqs. (F.9)–(F.12), and the Sec. 6 Outlook. It verifies the spherical attractor equations, the two equivalent mass matrices, the electric spectra and the strict upper bound on all six scalar masses at nonzero gauging. The dyonic sample is a numerical check of the analytic bound.

Run each command from its implementation folder using the [repository requirements](../../requirements.txt).

## Implementation A

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B verify_stu.py` | Checks the gauged equations, electric and dyonic Hessians, the strict mass bound and quadratic radial forcing. Prints the checks in `data/verify_stu.txt`, ending with `All exact checks passed`. | About 3 s. |
| `python -B check_throat.py` | Independently checks throat transfer exponents, the sourced RN mode and an unequal-charge analytic exterior. Prints the results in `data/check_throat.txt`. The unequal-charge exponents are approximately 0.8437, 0.8601 and 0.8924, each twice. | About 1 s. |
| `Get["crosscheck.wl"]` | Returns seven true checks in a fresh Wolfram kernel, including the coset determinant, the axion mass spectrum, the strict bound and the resonant divisor. | Seconds. |

## Implementation B

Run `python -B FILE.py` for each row. `stu.py` provides the symplectic sections, black-hole potential, scalar metric and gauging; it can also be run directly to print sample geometry checks.

| File | Check and expected output | Run time |
|---|---|---|
| `a_dufflu_check.py` | Checks the four-charge analytic exterior and its horizon conditions. Prints residuals for the radii and the stationarity equations. | Numerical check, time unmeasured. |
| `b_spectrum.py`, `c0_probe.py` | Compute example spectra using numerical derivatives and compare the zero-dilaton axion block for charge signs. Print the masses and block comparisons. | Numerical checks, time unmeasured. |
| `c_electric_scan.py` | Scans electric solutions and tests the closed-form electric mass matrices. Prints spectral ranges and limits at small gauging. | Full electric scan, time unmeasured. |
| `d_dyonic_scan.py` | Samples dyonic attractors, prints mass statistics and writes `d_scan_rows.npy`. The stored shape is `(4484, 7)`, with columns `g^2 R_h^2` and the six ordered `m^2 L_2^2`; the largest mass is 5.97889127. | Full scan, 1,500 horizon proposals with up to three charge solves each. |
| `e_second_order.py`, `f_dyonic_mixing.py` | Test quadratic radial forcing and axionic mixing on example horizons. Print the radial coefficients and selected mixed entries and spectra. | Numerical checks, time unmeasured. |
| `h_veff_identity.py` | Independently checks stationarity and the second- and third-derivative identities for `V_eff`. Prints two zero gradients and two true identities. | About 3 s. |
