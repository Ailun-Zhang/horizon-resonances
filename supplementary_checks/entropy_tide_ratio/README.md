# Entropy excess divided by the normalized horizon tide

Run both scripts from this folder with the Python 3.12, NumPy, SciPy, SymPy and mpmath versions used by the repository.

1. **python -I horizon_tides.py**. Runtime here was 16 s. It reads all 856 matched archive points in 18 nonzero source sequences. The coldest generic output is \(U=10.066366793656\) for B-U and \(11.819926959247\) for 18-U.
2. **python -I continue_weak.py**. Runtime here was 37 s. This repeats the thermal solve on two grids for the six source families with a cold-end deviation greater than 1% on the archive. At \(k=10^{-38}\) all six are within \(2.42\times10^{-8}\) in fractional terms of \(H(c)\).

The default repository is ../../inputs/horizon-resonances. Both scripts accept **--repo PATH** for a relocated copy. The only runtime output files are the CSVs in this directory.

## Normalization and evaluation

The stored four-vector is the displacement in a fixed, metric-orthonormal eigenframe at the attractor. We reconstruct the attractor and frame at 80 decimal digits with the package’s cy_geometry.Geometry. Evaluation uses 65-digit arithmetic, retaining the decimal archive values of k, the full horizon-mode vector and \(\ell_h=\log g_h\). The inverse metric has the Kähler \(2\times 2\) block repeated on the two pairs of coordinates. At the six generic comparison points, high-precision numerical differentiation of the potential constructed from complex periods checks the derivative of the rational potential. Neither gradient uses the predicted entropy or tide.

With \(\eta=\mathrm{expm1}(2\ell_h+2\mathrm{atanh}\,k)\), set \(\vartheta=k/(\sqrt{1-k^2}(1+\eta))\). Appendix A gives \(\partial_u\phi_h=\mathrm{grad}\,v/(4ke^{2\ell_h})\) and \(Q(du/d\rho)_h=(1-k)^2/\sqrt{1-k^2}\), for \(v=V/Q^2\). We compute \(Q^2 R_{\ell\ell,h}=2[Q(du/d\rho)_h]^2|\partial_u\phi_h|_G^2\) and \(U=\eta/(\vartheta^2Q^2R_{\ell\ell,h})\). The independent simplification \(U=8\eta(1+\eta)^4/|\mathrm{grad}\,v|_G^2\) is checked for every row. The signed comparison is \(U/H(c)-1\) with \(H(c)=2(2c+1)\tan(\pi c)/[\pi c^2(c+1)^2]\).

Primary inputs are the model and source **matched.json** entries in calabi_yau/finite_temperature/data. The RN controls have exactly zero gradient, so \(U\) is undefined. Comparing the main matched grid (order 18, maximum log-width 1.0) against the finer matched grid (order 22, width 0.59) checks the discretization. For source series with a separate bulk grid we also compare common temperatures. The archived multiprecision reference rows (48 and 64 decimal digits) include only the slow horizon component and the total area. We compare these two observables directly. Their largest fractional differences from the matched grid are \(1.23\times10^{-11}\) for the slow horizon component and \(2.44\times10^{-11}\) for the entropy excess. They do not contain the other three components needed to evaluate the full gradient.

The additional cold solutions use the archived xi_affine_modes as fixed boundary conditions for fresh, direct RadialProblem solves on log u. We used piecewise Chebyshev orders 16 and 22 with maximum interval widths 1.25 and 0.8. The differential solver represents \(\log g\), scalar displacements and the shifted potential in binary64. Horizon observables use the same 65-digit function as the archive. Across the 12 new temperatures/sources, grid changes were at most \(1.21\times10^{-11}\) relative in the full entropy excess and \(5.98\times10^{-12}\) relative in the gradient norm.

## Output files

| File | Contents |
|---|---|
| all_temperatures.csv | All 856 primary rows with k, natural log k, full area excess, scalar gradient norm, affine \(Q^2R_{\ell\ell,h}\), \(U\) and relative deviation from \(H\) |
| generic.csv | Six direct comparisons of the ratio with H(c) and separate mesh and complex-period checks |
| source_limits.csv | Last stored point for each of the 18 sources, with \(2k/\eta\) as a measure of the analytic background |
| grid_checks.csv | Differences on 596 shared points of the alternative archived grids |
| high_precision_checks.csv | Sixteen comparisons against the stored 48/64-digit direct runs |
| weak_continuation.csv | Twelve additional \((\text{source},k)\) values with two-grid differences |
