# Independent exact binary-cubic calculation

All statements below assume a regular point with `D>0` and positive-definite Kahler metric, real cubic coefficients and real electromagnetic charges. The normalized cubic is

\[
D(r,z)=r^3-rz^2+bz^3,\qquad (x^1,x^2;y^1,y^2)=(0,0;1,0).
\]

The calculations use the specified conventions for `G=g direct-sum g` and `H=G^{-1} Hess_R(V)/(2V)`. Wolfram inputs `01_...wl` through `14_...wl` were evaluated sequentially in one Wolfram Language session. Their retained variables are deliberately shared in that order. `wolfram_verification.json` records the decisive outputs.

## 1. Local geometry and Hessian convention

Direct differentiation gives

\[
g=\operatorname{diag}(3/4,1/2),\quad
C_{111}=3/4,\quad C_{122}=-1/4,\quad C_{222}=3b/4,
\]

with all other independent components zero. The only nonzero component of the completely symmetric covariant derivative is

\[
\mathcal D_2C_{222}=\frac{i}{8}(4-27b^2).
\]

This follows using `partial_i=-i partial_yi/2`,
`Gamma^k_ij=g^{kl} partial_i g_jl`, and
`D_i C_jkl=(partial_i+K_i)C_jkl-Gamma^m_ij C_mkl-Gamma^m_ik C_jml-Gamma^m_il C_jkm`.

The special-geometry identities in these signs are

\[
\mathcal D_i f_j=-iC_{ijk}\bar f^k,\qquad
\mathcal D_i\bar f^k=\delta_i^k\bar Z,
\]

so `partial_i V=2 barZ f_i-i C_ijk barf^j barf^k`. Differentiating this identity gives the two Hessian blocks supplied in the question, including the minus signs in `M`. For a complex Hermitian `N`, the real Hessian is

\[
\frac12\operatorname{Hess}_{\mathbb R}V=
\begin{pmatrix}
\Re(N+M)&\Im(N-M)\\
-\Im(N+M)&\Re(N-M)
\end{pmatrix}.
\]

The lower-left block equals the transpose of the upper-right block. In the generic common-phase family `N` is real, reducing the off-diagonal blocks to `-Im M`.

## 2. Complete projective classification

The direction `f_2=0` is aligned. Otherwise write

\[
f=\rho e^{i\theta}(s+it,1),\qquad \rho>0.
\]

Eliminating `Z` from criticality yields

\[
8s^2-9bs-3=0,\qquad t(8s+9b)=0.
\]

If `t` is nonzero, the two equations imply `27b^2=4`. Thus every direction of a nondegenerate binary cubic is real up to a common phase. For the generic family put `p=s`, so

\[
8p^2-9bp-3=0,\quad
b=\frac{8p^2-3}{9p},\quad
k=\frac{4p^2-3}{3p},\quad
f=\rho e^{i\theta}(p,1),\quad
Z=-\frac{i\rho k}{2}e^{3i\theta}.
\]

Here `p` is nonzero and `k` is nonzero for the `Z != 0` problem. There is no further charge-reality constraint: every pair `(Z,f)` determines a unique real charge vector. At the normalized point the explicit inverse map is

\[
\begin{aligned}
q_0&=\sqrt2\left(\tfrac12\Re Z+\Im f_1\right),&
q_1&=\sqrt2\left(\tfrac32\Im Z-\Re f_1\right),&
q_2&=2\sqrt2\Re f_2,\\
p^0&=\sqrt2\left(\Re f_1+\tfrac12\Im Z\right),&
p^1&=\sqrt2\left(\tfrac13\Im f_1-\tfrac12\Re Z\right),&
p^2&=-\sqrt2\Im f_2.
\end{aligned}
\]

Direct substitution gives `W=q0-3p1+i(q1+p0)`,
`2sqrt(2) f1=(-q1+3p0)/2+(3i/2)(q0+p1)`,
and `2sqrt(2) f2=q2-2ip2`, proving the inverse map.

Reflection of the transverse real coordinate sends `(b,p)` to `(-b,-p)`. Modulo that reflection, take `p>0`. Quotienting the irrelevant positive charge scale, use

\[
a=\frac{4p^2-3}{8p^2+3}\in(-1,1/2),\qquad
p=\frac{\sqrt3}{2}\sqrt{\frac{1+a}{1-2a}},\qquad
b=\frac{2(1+4a)}{3\sqrt3\sqrt{(1+a)(1-2a)}}.
\]

Then

\[
V/\rho^2=\frac3{(1+a)(1-2a)},\qquad |Z|^2/V=a^2.
\]

The generic family excludes `a=0` (`Z=0`) and `a=-1/2` (degenerate cubic). The common phase has period `pi` after charge reversal is identified. The spectrum depends only on `u=cos(2theta) in [-1,1]`; signs of `sin(2theta)` are related by a real orthogonal conjugation of the mass matrix. Thus `(a,u)` is a compactifiable spectral parameter space. This is stronger and more precise than treating `b`, root and a phase as independent unconstrained quantities. At a fixed `b`, exchanging roots induces `a -> -a-1/2` after transverse reflection; it is a different branch, not generally an identical spectrum.

## 3. Exact spectrum and the radial eigenvector

Rotate complex tangent vectors by `delta t=e^(2i theta) v`. This is a real isometry of `G`. The holomorphic block becomes

\[
M'=M_0+\gamma e^{2i\theta}E_{22},\qquad
\gamma=\frac{4-27b^2}{2}.
\]

The exact identities

\[
N_{11}-(M_0)_{11}=2g_{11}V,\qquad
N_{12}-(M_0)_{12}=0
\]

make `v=i(1,0)` an eigenvector of eigenvalue 2. In original real coordinates it is

\[
(\delta x,\delta y)=(-\sin2\theta\,y,\cos2\theta\,y),
\qquad \delta t=i e^{2i\theta}y.
\]

This is a homogeneity identity; it need not be a symmetry of the potential at fixed charges.

After metric normalization the other three eigenvalues are the eigenvalues of

\[
S=\begin{pmatrix}
A&k_0&0\\
k_0&d+e+\beta u&-\beta v\\
0&-\beta v&d-e-\beta u
\end{pmatrix},\qquad u^2+v^2=1,
\]

where

\[
\begin{aligned}
A&=2+\frac{16}{3}a(1+a),\\
d&=\frac23(3+2a+14a^2)=2+e,\\
e&=\frac43a(1+7a),\\
\beta&=-12a(1+2a),\\
k_0&=-\frac{8\sqrt2}{3}a\sqrt{(1+a)(1-2a)}.
\end{aligned}
\]

An exact compact spectral equation is

\[
\det(hI_4-\mathsf H)=(h-2)P(h),
\]

\[
P(h)=(h-A)\big[(h-d)^2-e^2-\beta^2-2e\beta u\big]
-k_0^2(h-2+\beta u).
\]

At the two phase endpoints this cubic factors explicitly:

\[
u=1:\quad h\in\left\{2+12a+24a^2,\;2-2a\pm2|a|\sqrt{17+16a}\right\},
\]

\[
u=-1:\quad h\in\left\{2-12a-24a^2,\;2+10a+24a^2\pm2|a|\sqrt{9+40a+80a^2}\right\}.
\]

## 4. Exact minimum region

Define

\[
\begin{aligned}
\Delta_+(a)&=-8(1+2a)(-1+4a+8a^2)(1+6a+12a^2),\\
\Delta_-(a)&=-8(1+2a)(1+4a)(1+4a+8a^2)(-1+6a+12a^2),\\
\Delta(a,u)&=\frac{1+u}{2}\Delta_+(a)+\frac{1-u}{2}\Delta_-(a).
\end{aligned}
\]

**The strict-minimum condition is exactly `Delta(a,u)>0`.** No supplementary principal-minor condition is needed. Indeed `A>0`, and the trace of the Schur complement of `A` is

\[
2d-k_0^2/A=
\frac{4(3+10a+22a^2+48a^3+48a^4)}{3+8a+8a^2}>0.
\]

The numerator polynomial has the manifest decomposition

\[
3+10a+22a^2+48a^3+48a^4
=\tfrac12+(a+\tfrac12)^2(48a^2+10).
\]

For a real symmetric two-by-two matrix, positive trace and determinant are equivalent to positive definiteness. Since `det S=Delta`, the assertion follows.

There exists at least one admissible phase precisely for

\[
a\in
\left(-1,\frac{-1-\sqrt3}{4}\right)
\;\cup\;
\left(\frac{-3-\sqrt{21}}{12},-\frac12\right)
\;\cup\;
\left(-\frac12,0\right)
\;\cup\;
\left(0,\frac{-1+\sqrt3}{4}\right).
\]

The determinant inequality specifies the full phase interval at every such `a`, including endpoints `u=+/-1` when their determinant is positive. The relevant thresholds are approximately `-0.68301270189221932338`, `-0.63188130791298666722`, and `0.18301270189221932338`.

Metric positivity and `D>0` require no further local parameter restriction: at the constructed point they are `D=1` and `g=diag(3/4,1/2)` for every finite real `b`. Every point has an open positive-volume, positive-metric neighborhood. Whether that neighborhood belongs to a specified compact Calabi-Yau Kahler cone is separate global information.

## 5. Proof of the exponent statement and its sharp range

For `a<0`, the radial real Rayleigh quotient is

\[
A=2+\frac{16}{3}a(1+a)<2,
\]

so `h_min<2`. For `a>0`, the decisive exact identity is

\[
P(2)=768a^3(1+a)(1+2a)[1+2a(1-u)]>0.
\]

All three roots of `P` are real because `S` is real symmetric. If all of them exceeded 2, `P(2)` would be negative. Equality is ruled out by the strict inequality above. Therefore at least one is below 2. At a strict local minimum all eigenvalues are positive, proving

\[
0<h_{\min}<2,\qquad 0<c_{\min}<1.
\]

The range of `c_min` is exactly the open interval `(0,1)`. Along `u=1` and `0<a<(sqrt(3)-1)/4`, all points are strict minima, and

\[
h_{\min}=2-2a-2a\sqrt{17+16a}
\]

continuously decreases from 2 to 0. Thus the infimum is 0 and the supremum is 1, neither attained. At the zero endpoint the full limiting spectrum is `{0,2,5-sqrt(3),5}`; at `a->0` it is `{2,2,2,2}`, but `Z=0` at the limiting point.

The exact eigenvalue 2 is simple at every generic strict minimum. In the first and fourth `a` intervals displayed above there is exactly one eigenvalue below 2; in the second and third there are exactly two. At least one eigenvalue always exceeds 2. One convenient verification uses the Schur complement of `S-2I` at its radial pivot:

\[
\begin{pmatrix}
24a^2+\beta u&-\beta v\\
-\beta v&-\beta u
\end{pmatrix},
\]

whose trace is `24a^2>0` and determinant is

\[
-144a^2(1+2a)[1+2a(1-u)].
\]

An extra eigenvalue 2 would require `u=1+1/(2a)`, but at that phase

\[
\Delta=8(1+2a)^2(1+4a)\le0
\]

whenever the phase is admissible in the negative-`a` domain. Equality occurs at `a=-1/4, u=-1` (and at the excluded generic value `a=-1/2`). It therefore cannot occur at a strict minimum.

The largest exponent has infimum 1 and supremum 4. To see the upper bound, in the first minimum component the residual middle eigenvalue exceeds 2, while `tr S=6+8a+24a^2<22`, giving `h_max<20`. In the other components `tr S<9+sqrt(21)/3<11`, which is stronger. The upper bound is approached as `a->-1` and `u->9/16` from the minimum region. The lower bound is approached as `a->0`.

## 6. All boundaries and the degenerate cubic

The two infinite-shape limits are:

\[
a\to-1:\quad \operatorname{spec}\mathsf H\to
\{2,2,10\pm\sqrt{208-192u}\}.
\]

The limiting nonnegative region has `u>=9/16`; strictly positive limiting eigenvalues require `u>9/16`. This branch contains the supremum `h_max=20` at its zero-mode boundary.

\[
a\to1/2:\quad \operatorname{spec}\mathsf H\to
\{2,6,5\pm\sqrt{153-72u}\}.
\]

One root is negative for every `u in [-1,1]`, and in fact no minima exist for `a> (sqrt(3)-1)/4`.

The cubic-discriminant limits are `a=0` and `a=-1/2`. The former has `Z=0` on the real-direction branch. At the latter the generic spectrum is `{0,2,2,6}` independently of phase.

For completeness, the extra complex directions at `b=2/(3sqrt(3))` are

\[
f=\rho e^{i\theta}(-\sqrt3/4+i\eta,1),\quad \eta\in\mathbb R,
\]

\[
\bar Z=\frac{i\rho}{2}e^{-3i\theta}
\left(\sqrt3+\frac{4i\eta}{3}\right),\qquad
|Z|^2/\rho^2=\frac34+\frac49\eta^2.
\]

Here `D C=0`, `|f|^2=3|Z|^2`, and direct exact computation gives

\[
\det(hI-\mathsf H)=h(h-2)^2(h-6)
\]

for every real `eta` and every phase. The opposite sign of `b` follows by transverse reflection. There are therefore no strict minima anywhere on the degenerate-cubic non-BPS `Z != 0` family. Together with the given aligned zero modes, this closes the potentially omitted exceptional cases for the two-modulus theorem.

## 7. Independent direct-potential check

For `p=1`, `b=5/9`, `exp(i theta)=(3+4i)/5`, `rho=1`, and `Z=-i exp(3i theta)/6`, the charge reconstruction was substituted into the full cubic potential before any Hessian-block formula was used. Exact differentiation in the four real scalar coordinates returned

- gradient `{0,0,0,0}`;
- `V=121/36`;
- characteristic polynomial minus the block-derived characteristic polynomial: exactly `0`;
- direct radial eigenvector residual at `(-24/25,0,-7/25,0)`: `{0,0,0,0}`.

The numerical eigenvalues are approximately `0.82177582199312649405`, `2`, `2.47902233254054939765`, and `3.62482168017706790996`. This is an independent convention check; the main calculation separately handles the survey models and all 73 certified minima.

No numerical scan is required to cover the binary parameter space: the exact determinant inequality, compact parameterization and explicit boundary treatment provide analytic coverage.
