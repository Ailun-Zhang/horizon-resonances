# Exact independent verification: D=stu+alpha u^3, non-BPS Z=0

2026-11-03. Independent direct differentiation was performed both in SymPy and in Wolfram Language, starting from `K=-log(8D)` and `W=q0+q_a t^a-p0 D(t)+p^a D_a(t)`. The scalar metric is `G=g⊕g`, and all three connection terms are included in the covariant cubic. These results confirm and strengthen the root survey's numerical observations.

## Explicit exact family

At `t=(i,i,i)`, choose `g^{-1} conjugate(DW)=(A+iB,0,0)`, where A,B are real and not both zero. Set

\[
k=\frac1{8(1+\alpha)^2},\qquad
q_0=-Bk(1+\alpha),\quad
(q_1,q_2,q_3)=Ak(1,-1-2\alpha,\alpha-1),
\]
\[
p^0=Ak,\qquad
(p^1,p^2,p^3)=Bk(1+2\alpha,-1,-1).
\]

Then `W=0`, `dV=0` exactly and

\[
Q^2=\frac{A^2+B^2}{32(1+\alpha)^3}.
\]

For A=1 and B=2/5 every charge is nonzero at the two resonance points below. Thus these are explicit D0–D2–D4–D6 examples, even though the chosen scalar coordinates are axion-free. The criticality follows already from the Z=0 attractor equation: all `C_{i11}` vanish for this cubic.

The exact Hessian characteristic polynomial is phase independent:

\[
\det(hI-H)=(h-2)^4
\left(h-\frac{2(1+\alpha)}{1-3\alpha}\right)
\left(h-\frac{2(1+\alpha)(1+5\alpha)}{(1-3\alpha)^2}\right).
\]

The identity was verified symbolically for arbitrary real `alpha` and arbitrary real `beta=B/A`; charge homogeneity and continuity cover A=0. At general positive y, replace alpha by the dimensionless combination

\[
\rho=\frac{\alpha y_3^2}{y_1y_2}.
\]

This follows by the linear rescaling `t^a=y_a T^a`, which changes the cubic to an overall positive factor times `T1 T2 T3+rho T3^3`. Axion translations with the corresponding induced charge transformation also preserve the result.

In the stable range `-1/5<rho<1/3`, the full exponent spectrum is

\[
\{1^4,c_A,c_B\},\qquad
c_B=\frac{1+5\rho}{1-3\rho},\qquad
c_A(c_A+1)=1+c_B,
\quad c_A=\frac{\sqrt{5+4c_B}-1}{2}.
\]

Near rho=0, `cA=1+(8/3)rho+O(rho^2)` and `cB=1+8rho+O(rho^2)`. Therefore the integer spectrum does not persist even under arbitrarily small deformation away from the STU value on this non-BPS Z=0 family.

| rho | h | c | Covariant Gamma norm | Ordinary norm | Stability |
|---|---|---|---|---|---|
| 0 | `2^6` | `1^6` | 0, E2 absent | 0, E2 absent | strict minimum |
| 1/11 | `2^4,3,6` | `1^4,(sqrt(13)-1)/2,2` | 0 exact, every phase | 0 exact in these coordinates | strict minimum |
| 1/5 | `2^4,6,30` | `1^4,2,5` | 0 exact, every phase | 0 exact in these coordinates | strict minimum |

At rho=1/11 the irrational exponent is approximately 1.3027756377. At rho=1/5 the full spectrum is integer but includes 5 in addition to 1 and 2. The projected (1,2) tensor vanishes in both cases, so neither is a nonzero-resonance example. The 1/5 case has other possible higher resonances not investigated here.

The metric is positive definite in the chosen positive-y region precisely for `-1<rho<1/3`; its determinant at unit y is `(1-3rho)/[64(1+rho)^3]`. For `rho<-1/5` within this metric domain, one Hessian eigenvalue is negative. At rho=-1/5 there is a zero eigenvalue whose nonlinear stability is not established here. For the open stable interval all six Hessian eigenvalues are strictly positive, so no higher-order flat-direction analysis is needed.

## Stronger exact tensor identity: no phase accident

For alpha≠0 in the physical domain, define the four-dimensional slow space

\[
E_1=\operatorname{span}\{\partial_{x_1},\partial_{x_2}+\partial_{x_3},
\partial_{y_1},\partial_{y_2}+\partial_{y_3}\}.
\]

Its G-orthogonal complement is

\[
N=\operatorname{span}\{3\alpha\partial_{x_1}+\partial_{x_2}-\partial_{x_3},
3\alpha\partial_{y_1}+\partial_{y_2}-\partial_{y_3}\}.
\]

Official Wolfram symbolic differentiation verifies identically in real alpha and beta that

\[
(H-2)E_1=0,\quad G(N,E_1)=0,\quad
(\nabla^3V)(N,E_1,E_1)=0,
\quad (\partial^3V)(N,E_1,E_1)=0.
\]

The output contains all 32 projected components for each cubic tensor, all exactly zero. At the two tuning points E2 is a one-dimensional subspace of N; hence Gamma vanishes for every phase. At alpha=0, E1 enlarges to all six real directions and the displayed four-dimensional-space identity remains valid but is not the complete eigenspace. This is a direct exact statement about this constructed charge family, not a theorem for arbitrary non-BPS attractors in arbitrary cubic theories.

## The geometry is genuinely nonsymmetric

The complex Kähler scalar curvature is

\[
R_K(\rho)=-6\frac{-1+13\rho-27\rho^2+39\rho^3}{(-1+3\rho)^3},
\qquad
\frac{dR_K}{d\rho}=\frac{24(1+3\rho)^2}{(1-3\rho)^4}.
\]

At rho=0, `R_K=-6`, the STU value. For fixed alpha≠0, rho varies with the scalars, and the scalar curvature is not constant. Thus the model is neither homogeneous nor locally symmetric on an open region for alpha≠0. This curvature computation is included in the reproducible Wolfram script.

## Files and rerun

- `base_u3_exact.py`: independent exact charge solve, potential, Hessian and covariant cubic.
- `base_u3_resonances.json`, `base_u3_resonances.log`: exact alpha=1/11 and1/5 checks at phases 1 and1+2i/5.
- `base_u3_general.json`, `base_u3_general.log`: exact symbolic-alpha Hessian at phase1+2i/5.
- `base_u3_phase.py`, `base_u3_phase.json`, `base_u3_phase.log`: independent SymPy arbitrary-phase checks at both tuning points.
- `base_u3_wolfram.wl`, `base_u3_wolfram.log`: independent Wolfram general-alpha/general-phase spectrum, all projected cubic identities, and curvature.
- `base_u3_results.md`: this report.

Run `python base_u3_exact.py`, then add `--general` for the symbolic-alpha run, and run `python base_u3_phase.py` for arbitrary-phase checks. The Wolfram check is rerun with `Get["<absolute path>/base_u3_wolfram.wl"]`. These are exact rational/symbolic checks, not small numerical residuals.
