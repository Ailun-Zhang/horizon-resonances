# Nonsymmetric cubic survey: definitions, evidence and limits

Date: 2026-11-03. Charge order is `(q0,q_a;p0,p^a)`, coordinate order `(x^a,y^a)`. All potentials and target metrics use the specified normalization.

## Independent implementation

`survey_core.py` implements real derivative jets through third order, with actual derivatives rather than Taylor coefficients. It uses the algebraically derived dressed-charge potential

\[
V={\widetilde q_0^2\over2D}+{\widetilde q_a g^{ab}\widetilde q_b\over8D}+{D(p^0)^2\over2}+2Dg_{ab}\widetilde p^a\widetilde p^b,
\]
\[
\widetilde p^a=p^a-p^0x^a,\quad
\widetilde q_a=q_a+d_{abc}p^b x^c-\tfrac12p^0d_{abc}x^b x^c,\quad
\widetilde q_0=q_0+q_ax^a+\tfrac12d_{abc}p^ax^bx^c-\tfrac16p^0d_{abc}x^ax^bx^c.
\]

Here `D=d y y y/6`, `g=(D_a D_b/D²−D_ab/D)/4`. Inverse-metric simplification `g^-1=−4D(D_ab)^−1+2yy^T` makes this independent of a large symbolic expression. The Hessian eigenproblem is whitened with Cholesky; eigenvectors are G-orthonormal. All three Levi-Civita corrections are included. Frobenius norms sum ordered pairs of slow indices. The official Wolfram independent check in `survey_wolfram.wl` reconstructs K,W directly, without this dressed formula or jet implementation, and confirms the noninteger binary example to 60-digit working precision.

## Models and physical domains

With D written in real imaginary-part variables:

- B1 / `binary_1231`: D=(y1³+6y1²y2+9y1y2²+y2³)/6; d=(1,2,3,1).
- B2 / `binary_st2plus`: D=y1y2²−y1³/20; d=(−3/10,0,2,0).
- B2h / `binary_Z0_deform` endpoint: D=y1y2²/2−y1³/20; d=(−3/10,0,1,0). This is linearly equivalent to B2 by rescaling y2, but the numerical coordinates/charges below use B2h.
- C1 / `ternary_stuplus`: D=y1y2y3−y1³/20−y2³/50−3y3³/100.
- C2 / `ternary_stuplus2`: D=y1y2y3−y1³/10−y2³/20−y3³/50+y1²y2/50.
- `binary_8100`: D=4y1³/3+2y1²y2=2y1²(y2+2y1/3). This is a linear reparametrization of st² and is not a genuinely nonsymmetric control.

Each accepted point has D>0 and positive definite g. We use the connected local positive-metric region containing the listed point, not the assertion that the entire positive octant is a Kähler cone. These are locally consistent N=2 cubic models; no claim is made that each intersection tensor has a demonstrated Calabi–Yau realization. The smoothness Groebner computations in `survey_smoothness.wl/.log` exclude projective singular points for B1, B2h, C1 and C2. Thus none supports a regular non-BPS Z=0 attractor: special-geometry criticality at Z=0 requires d_abc v^b v^c=0 for nonzero complex v. This is a necessary condition, not a sufficient construction for singular cubics. The singular, genuinely nonsymmetric STU+U³ examples are separately in `base_u3_results.md`.

## Full-charge aligned family

Choose x=(1/5,−1/7,1/11), y=(1,6/5,4/5), truncated to n moduli. At this point set

\[
\widetilde p=y,\quad\widetilde q=D_a/4,\quad
\widetilde q_0=19D/15,\quad p^0=49/60.
\]

The inverse dressing above gives all charges, rational and nonzero. `survey_precision.json` records each exact rational charge and coordinate, the full spectrum and contractions. The result is `(0^(n−1),1^n,2)`, covariant norm below 1.1e−70, ordinary norm 0.153693474056984 for n=2 and 0.188235294117647 for n=3. The general aligned-family proof supplied in `corr_results.md` and its Wolfram scripts makes the zero exact, rather than relying on these decimal checks.

The massless Hessian modes need nonlinear stability analysis. Eliminating massive displacements gives effective quartic coefficient along a unit null direction f:

\[
{V_{ffff}\over24}-{1\over8}\,V_{aff}(V_{ab}|_{\mathrm{massive}})^{-1}V_{bff}.
\]

At 70 digits the flat cubic is below 5e−69. The quartic divided by V is 0.0180558988 for B1 and 0.1485859531 for B2. For C1,C2 the quartic was reconstructed as a homogeneous polynomial on the two-dimensional null space, and its entire unit-circle minimum is respectively 0.0714842906 and 0.0469281109 (stationary polynomial roots evaluated in double precision after 70-digit coefficients). This is strong numerical evidence of local minima, not an exact polynomial positivity certificate. For the relabelled symmetric st² model the effective quartic is zero at 70 digits, consistent with exact flat moduli. Calling every Hessian zero a flat modulus would therefore be incorrect.

## Other stable non-BPS branches: integer spectrum fails

`survey_other.py` holds the generic symmetric Z=0 charge vectors fixed and continues the cubic coefficients away from st²/STU. The resulting regular minima have Z nonzero, as required for a smooth cubic. At the B2h endpoint use

`(55/54,19/18,5/9;−13/16,−23/48,5/3)`.

The attractor is

`x=(−0.00484493316863411,−1.20773759877244)`, `y=(0.391599030358472,0.166324658377932)`, V=0.954284502143096.

Its spectrum is

`(0.00117083227506593,0.994110786216185,1,1.94517832294161)`.

At C1 use

`(95/36,35/12,59/96,35/36;−35/32,−25/96,23/12,71/32)`.

The attractor is

`x=(−0.343956597260009,−0.967587758100561,−1.47301125131054)`,

`y=(0.582404063686959,0.244227660944537,0.177303737569729)`, V=1.97479536202452,

with spectrum `(0.00716114033909678,0.0572860892983589,0.964319660681840,1,1.08935636006991,1.86659447379263)`.

These are strict minima. They have E1 dimension one, E2 dimension zero; a continued-mode coupling must not be called a resonance tensor. At fixed C1 model, multiplying q0 by 0.99 gives `(0.00835455,0.06581629,0.95768216,1,1.09121005,1.85302603)`; multiplying it by 1.01 gives `(0.00622152,0.05040907,0.96953992,1,1.08737891,1.87828022)`. This demonstrates charge dependence without changing the theory. The complete 70-digit values, charges, points and gradient residuals (<7e−69 for accepted refinements) are in `survey_refined.json`.

## Search scope and unsuccessful attempts

`survey_run.py` used 21 continuation steps and ten deterministic independent starts per target (seed 20261103), across five cubic tensors and three targets, producing 97 retained records, including repeated basins/continuation points, and four recorded failed continuations. These are not 97 inequivalent attractors. Additional unaligned branches were reached by geometry continuation; the C2 Z=0-derived branch failed beyond deformation 0.5. Failed starts or continuations do not establish absence of an attractor. Near zero Hessian eigenvalues, double-precision Newton stopping is insufficient for exact-zero claims; the constructed rational points and high-precision refinements supply the stronger evidence.

`survey_tune.py` and the `corr_resonance_*` exploratory scripts search possible accidental partial resonances. Their raw logs are retained, including ill-conditioned and unsuccessful regions. They do not establish an exhaustive no-go theorem for all nonsymmetric cubics. Exact bounded protection statements are in the accompanying evidence reports of this folder.

## Optional EMDA check

Take `G=dphi²+exp(4phi) da²/4`, `V=exp(2phi)|Q−aP|²+exp(−2phi)|P|²`, with two Abelian fields and nonparallel real charge vectors. Then `a*=Q.P/P²`, `exp(4phi*)=P^4/[P²Q²−(P.Q)²]`, and both h equal 2. `optional_emda.wl/.log` checks the positive-charge example Q=(3,1),P=(1,2), a*=1,phi*=0,V*=10 exactly. There is no E2. The optional separate mixed string/KK two-dilaton family was not studied.
