# Independent extremal amplitudes

Date: 2026-11-03. Scope: T2 and the source-dependent predictions for T4. All 22 requested source points have been checkpointed in `extremal_results.jsonl`. The 100th-order, 110-decimal-digit production series were recomputed at order 140 and 150 digits in `extremal_validation.json`.

## Definition and independent extremal equations

At k=0 set W=g-u g', p_i=u g G_ij phi'^j, and z=u/g. The regular positive branch has W(0)=sqrt(v_attractor)=1. A local Hamilton--Jacobi generating function obeys

    v = W^2 + G^{ij} W_i W_j,
    d phi^i / d log(z) = G^{ij} W_j / W.

These equations imply the supplied second-order equations and the constraint. In particular g can be reconstructed after the scalar trajectory: with s=log(z), h=1/g obeys h'=h-1/W, h(0)=1, and h approaches 1 at the horizon. Thus the common outer data u=g=z=1 introduce no extra amplitude renormalization. We choose the regular eigenvalues (1,2), or (1,1,2) for the delayed model, and positive W throughout the small-source branch sampled here.

The nonlinear amplitude function H is defined by

    G^{ij} W_i H_j = W H,   H=slow scalar+O(phi^2).

Along an extremal trajectory H(phi(z))/z is constant. Since z=1 at the outer boundary, A=H(xi). This gives an independent extremal stable-manifold solver; no finite-temperature output is used. The resonant fast scalar still has the required z^2 log(z) term. H itself has an ordinary analytic expansion because the slow eigenvalue is nonresonant with positive-degree monomials of degree at least two.

For the exponential model use a=sqrt(2)x and b=sqrt(3)y, so G^{-1}=diag(2,3) and v=(exp(2b)cosh(2a)+exp(-2b))/2. Homogeneous W_n coefficients are determined by division by 2(1+i+2j), where i+j=n; H_n coefficients by i+2j-1. H starts with a, so physical A=H/sqrt(2). All convolutions use python-flint `arb_poly` at arbitrary precision. For the protected model use a=x, b=y-1 and G^{-1}=4(1+b)^2/3. Its reported amplitude is in the canonical tangent normalization A=(sqrt(3)/2)H; C_predicted=0 exactly.

For the delayed model the supplied polynomial w is already the exact W. Both slow amplitude functions obey the same linear PDE with Euler weights (1,1,2). Only three consecutive lower homogeneous orders enter their recurrence. The resonant norm is

    Gamma(A,A)=gamma(A1^2-A2^2),   gamma=3/5,
    C_predicted=-(4/9) gamma^2 (A1^2-A2^2)^2.

At small diagonal source A1=epsilon-3 lambda epsilon^2+O(epsilon^3), A2=epsilon+O(epsilon^3); hence the prediction begins with -(4/9)(6 gamma lambda)^2 epsilon^6 as required.

## Verification

1. Every production record includes amplitudes at orders 50, 75, 90, 100 and the last-order change. The largest order-90 to order-100 change is 3.12e-58 (delayed epsilon=0.3). The maximum difference between the stored production value and the order-140/150-digit result is 1.38e-64. Production values are serialized at all 110 working digits; these trailing computational digits do not constitute a claim of 110-digit truncation accuracy.
2. At the exponential source points, the order-140 exact-potential Hamilton--Jacobi residual is at most 2.97e-98 and the amplitude-PDE residual at most 2.21e-96. These checks use the original exponential potential, not its truncated Taylor polynomial.
3. Wolfram Language symbolic verification gives W=1+x^2/2+y^2+(2 sqrt(3)/5)x^2 y+(181/3000)x^4+(227/350)x^2y^2+(5/18)y^4+..., and H=x-(2 sqrt(3)/5)xy+(277/750)x^3+(29/175)xy^2+.... `FullSimplify[coefficient==277/750]` returns `True`.
4. Independent official-Wolfram `NDSolveValue` of the exact delayed first-order flow at epsilon=0.3, WorkingPrecision=80 and AccuracyGoal=PrecisionGoal=45, integrated to -log(z)=120, returns A1=0.26529312334997014287000796311605801854013794057 and A2=0.31410267281536149709221935012401360157838523376. These agree with the independent homogeneous-PDE solver to about 41 digits. Scaled unknowns (x1/z,x2/z,y/z^2) avoid amplification of absolute integration errors by tiny z.
5. A separate exact-potential, second-order extremal shooting check uses the reduced system q_s=p/W, p_s=-p+grad(v)/(2W), W_s=|p|^2/W, with scaled variables x=e^s X, y=e^(2s)Y, p_x=e^s P, p_y=e^(2s)Q, W=1+e^(2s)R. Shooting from s=-35 with leading regular horizon data gives A=0.31005940695317581180678244915151359508 at the exponential axis source epsilon=0.3. This differs from the series amplitude by 5.51e-31; both horizon truncation and finite integration tolerance contribute. Moving the start to s=-30 and relaxing the integration tolerance changes the discrepancy to 1.84e-27, consistently exposing the expected lower accuracy. For the generic epsilon=0.3 source, the independent shooting amplitude is 0.21602003393065061934696719124334649170, differing by 4.04e-30. These checks evaluate the full exponential field equations, not the Hamilton--Jacobi series, and verify that the interpolation domain reaches the outer boundary before accepting the values.
6. A separate exact Wolfram expansion for the protected model gives W=1+3x^2/8+3(y-1)^2/4-x^3/8-3(y-1)^3/4+..., with the x^2(y-1) coefficient exactly zero. The nonlinear target-metric terms supply the ordinary potential cubic coupling; it does not produce a resonant term in the covariant first-order flow.

Arithmetic balls bound finite-polynomial rounding only. These are very strong numerical convergence and independent-equation checks; an analytic bound on the infinite-series tail has not been established. The 20-digit target is comfortably supported numerically, without claiming rigorous interval certification.

## Reproduction and data schema

Run from this directory:

    python extremal.py --model all --order 100 --dps 110
    python extremal.py --validate --order 140 --dps 150
    python extremal.py --wolfram-code

The original runs used a vendored python-flint (not redistributed; install python-flint 0.9.0 from PyPI). Each JSONL record contains model, epsilon, direction, source, A, C_predicted, mass_extremal, numerical precision, and truncation checks. Exponential generic direction is (4 epsilon/5,3 epsilon/5). Protected sources are (epsilon,1), epsilon=0.05,0.15,0.3. Delayed sources are (epsilon,epsilon,0). Results contain full-precision decimal strings, not binary64 numbers. Every record is flushed immediately.

`extremal_validation.json` records the higher-order values, exact-potential residuals, and independent Wolfram commands/results. Exploratory over-strict/automatic-differentiation Wolfram attempts reached tool time limits; they produced no accepted data and were replaced by scaled integrations and an explicit finite-difference Jacobian. An attempted start at s=-40 also produced an integration-domain failure and was rejected in its entirety; no extrapolated output enters the data. This does not affect the completed checks listed above.
