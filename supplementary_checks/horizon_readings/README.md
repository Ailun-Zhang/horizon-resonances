# Warm-horizon fast logarithm

From this directory run **python -I fit_horizon.py** with Python 3.12 and mpmath. Runtime here was 4.4 seconds. The script defaults to ../../inputs/horizon-resonances. A relocated record accepts **--repo PATH**.

Expected output is 22 central comparisons in central.csv and 88 fits in fit_variations.csv. The terminal prints the four slopes of Appendix G.3. For example the exponential axis source 0.2 gives \(D_h=0.019027276698032\) and \(-D_h^2/C_F-1=-6.949875\times10^{-10}\).

## Inputs and calculation

Production JSONL files in finite_source/production/data provide decimal strings k and horizon for each accepted solution. We follow ARTIFACTS.md and retain the last row for each of the 48 indices, since some JSONL files also contain superseded resolutions. The read-only thermal archive is sufficient. The exponential and delayed models have unit flat target metric and the final listed scalar is the fast component. The protected \(t^3\) control uses the vertical orthonormal component of the hyperbolic logarithm at \((0,1)\). With \(\cosh d=(x^2+y^2+1)/(2y)\) this is \((\sqrt3/2)(d/\sinh d)(x^2+y^2-1)/(2y)\).

The fit target is \(q_{h,2}/k^2\). Column-normalized Householder QR at 90 decimal digits fits \(1,\log k,k^j(\log k)^p\), with \(0\le p\le2\). The central choice is \(k\le0.025,\ j\le4\) (33 points). The cooler and warmer choices change the cutoff to 0.020 and 0.035. The higher-order choice uses \(j\le5\) in the central window. Input values go directly from decimal strings to mpmath. The fit uses horizon data only.

The fields stored_C_F, stored_C_F_error and stored_extremal_prediction in central.csv are the independent channel, its uncertainty estimate, and the archived theoretical prediction, all from finite_source/production/data/coefficients.csv. Q=1 for every source. C_h_window_abs and D_window_abs are the maxima of the three absolute changes away from the central horizon fit. D_mesh_abs compares the central slope on the 110-digit mesh with 32 more intervals wherever finite_source/coefficient_validation/data includes that source. Blank mesh entries indicate unavailable finer series. For the protected sources the predicted signal vanishes and comparison_fraction is left blank.

The repository's `summarize.py` sets the coefficient error to twice the larger of the maximum departure from the central free-energy coefficient across its retained and stress fits (free-energy and entropy channels) and the fit-amplified noise estimate. The latter uses the repository's assumed 1e-48 input floor.
