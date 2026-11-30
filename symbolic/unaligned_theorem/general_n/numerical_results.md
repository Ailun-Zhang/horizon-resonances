The general-n work proves at least one subunit exponent and disproves the proposed n-1 count. `THEOREM.md` gives the proof, exact counterexample, and conventions. The numerical work below supports the theorem but is not needed for its proof.

| Moduli | Ensemble | Independent random draws | Converged strict unaligned minima | Refined at70 digits | Minimum c_min | Maximum c_min |
|---:|---|---:|---:|---:|---:|---:|
|3|targeted|500|418|418|0.04267443121827631749|0.99405332037635078604|
|3|broad|3000|26|26|0.00008790256455371502030|0.96802495714447876224|
|4|targeted|500|387|387|0.03865691919973250981|0.99731833916140614636|
|4|broad|3000|1|1|0.11445784539355577425|0.11445784539355577425|

Each draw is a new cubic and a new charge vector. The method starts Newton at x=0,y=(1,0,...,0), with D=r^3-r sum(z_A^2)+A_ABC z_A z_B z_C/6. Thus every drawn cubic has D=1 and a positive-definite metric at the starting point. Independent unordered transverse tensor entries are then symmetrized. Broad draws use A_ABC~N(0,5^2), each charge component~N(0,10^2); seeds are2026110313 (n3) and2026110314 (n4). Targeted draws use independent unit-variance Gaussian entries around A_111=10/3, A_1alphaalpha=-10, all other transverse entries0, with independent unit-variance Gaussian charges around (0,-15,24,0,...;11,0,...); seeds are2026110303 and2026110304. Targeting improves discovery near an explicitly established stable family; it is not an unbiased distribution over models or moduli space.

The broad n3 run converged622 times:26 strict unaligned minima,542 saddles,29 numerically degenerate points,25 other strict points;2235 line searches stalled and143 reached the iteration limit. Broad n4 converged215 times:1 strict unaligned minimum,210 saddles,3 numerically degenerate points,1 other strict point;2754 line searches stalled and31 reached the iteration limit. Targeted n3 converged439 times (418 strict unaligned,21 saddles),61 searches stalled. Targeted n4 converged426 times (387 strict unaligned,39 saddles),74 stalled. The non-minimum classification is at discovery precision only.

Discovery uses analytic first and second derivatives of the dressed-charge potential, never finite-difference Newton derivatives. Steps are limited in target-space norm and backtracked to reduce ||gradient||_(G^-1)/V while retaining D>1e-10, positive metric, metric condition number<1e10, and coordinate magnitudes<1e5. The stopping tolerance is2e-11, maximum65 iterations. A preliminary broad n4 run exposed an ill-conditioned metric near the boundary; the final archived broad runs use a Cholesky residual and the stated condition-number exclusion. Excluded boundary searches supply no evidence either way.

All832 retained minima (444 with n3,388 with n4) were re-solved at70 decimal digits, treating every archived decimal cubic coefficient and charge as an exact real input. No refinement failed. Every refined root has positive metric, D>0, f!=0, Z!=0, nonzero unalignment, and a positive Hessian. Maximum normalized criticality residuals are9.050e-59 (n3 targeted),2.933e-59 (n3 broad),9.603e-59 (n4 targeted), and1.145e-70 (n4 broad). Generalized Hessian eigenvalues are computed with Cholesky whitening and mpmath eigsy. This is arbitrary-precision verification, not interval certification or exhaustive coverage. Full70-digit inputs, points, spectra, residual histories, and source SHA-256 hashes are saved.

Using h<2-1e-40 for the subunit count, the refined distributions are:

|Moduli|1 below2|2 below2|3 below2|4 below2|Total|
|---:|---:|---:|---:|---:|---:|
|3|361|48|30|5|444|
|4|327|37|1|23|388|

No retained minimum violates h_min<2. All805 targeted minima have common-phase f and a closest eigenvalue to2 within2.34e-59. The broad n3 ensemble contains three genuinely non-common-phase minima. These need not have an eigenvalue2. `noncommon_phase_witness.json` contains one full such model and charge/point witness (seed2026110313, attempt375), whose eigenvalues are approximately {0.038725376668948853,0.437897858533762250,1.567678822021660220,2.046567866677791260,4.038011169986541452,6.218692346074379324}; the nearest eigenvalue misses2 by0.046567866677791260. Its phase defect1-|f^T g^-1 f|/(f^dagger g^-1 f) is0.505780586230632355, and |Z|^2/V is0.267590797878633416. This illustrates why the general-n proof must include non-common-phase directions.

Validation has three independent layers. First, direct differentiation of the real dressed-charge potential agrees with the supplied special-geometry gradient/Hessian formulae at30 arbitrary noncritical points in n2,3,4: relative errors below3.73e-15 and2.42e-15 respectively. Second, original V=|Z|^2+g^-1 f fbar was independently differentiated at80 digits at ten representative accepted minima; agreement with the analytic dressed-charge derivatives is below3.46e-81 for V,1.63e-77 for gradient/V,3.01e-80 for the relative Hessian. Re-solving those ten examples at90 digits changes the reported eigenvalues by at most7.03e-69. Third, official Wolfram Language exact computation directly differentiates the explicit rational n3 counterexample potential, returning gradient0 and the exact spectrum in `THEOREM.md`. A separate generic-cubic Wolfram calculation verifies the E_ABCD covariant derivative identity and the decisive binary determinant identity with residual0.

Files produced in this subdirectory:

- `THEOREM.md`: full general-n proof and exact stronger-count counterexample.
- `general_n_core.py`: canonical cubic tensors, charge reconstruction, independent analytic potential/gradient/Hessian, special-geometry comparison, Newton solver, and classification.
- `random_newton.py`: reproducible two-ensemble random cubic/charge searches.
- `high_precision.py`:70-digit arbitrary-precision re-solving and spectral analysis.
- `validate_derivatives.py`, `derivative_validation.json`:30 off-critical derivative comparisons and finite-difference auxiliary checks.
- `validate_original_potential.py`, `original_potential_validation.json`: ten original K,W potential checks at80 digits and90-digit repeats.
- `verify_counterexample.wl`, `wolfram_counterexample_results.txt`, `wolfram_counterexample_tool_result.json`: exact Wolfram counterexample input, output, and raw tool return.
- `verify_geometry.wl`, `wolfram_geometry_results.txt`: exact canonical covariant derivative and determinant checks.
- `newton_n{3,4}_{targeted,broad}.jsonl`: all7000 draw records, including rejected searches and full cubic tensors/charges.
- `newton_n{3,4}_{targeted,broad}_{summary,status,minima}.json`: discovery summaries, restart status, and retained full witnesses.
- `newton_n{3,4}_{targeted,broad}_70digit.jsonl` and matching `_70digit_summary.json`: all832 refined points/spectra and summary/source hashes.
- `noncommon_phase_witness.json`: full higher-dimensional witness without an exact h=2 eigenvalue.
- `counterexample_n_minus_one_float.json`, `counterexample_candidates.json`: initial floating-point exploration witnesses; the exact Wolfram result supersedes their precision.
