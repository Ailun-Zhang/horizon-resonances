**Yes: every unaligned non-BPS \(Z\neq0\) attractor with a positive-definite scalar Hessian has an exponent strictly between zero and one. This holds for arbitrary finite \(n\), not only for two moduli.** The two-modulus problem admits a complete analytic solution. Its \(c=1\) mode is exact, its minimum region is given below by one explicit polynomial inequality, and the range of \(c_{\min}\) is exactly \((0,1)\). The stronger conjecture of at least \(n-1\) subunit exponents is false; an exact counterexample is supplied for every \(n\ge3\).

This report uses “strict minimum” in the specified sense: **all normalized Hessian eigenvalues are positive**. A strict minimum with a zero Hessian eigenvalue and positive higher-order lifting is outside that hypothesis.

**Theorem 1 — arbitrary number of moduli.** Let \(D\) be a real homogeneous cubic, and let \(p\) be a regular critical point of the classical black-hole potential specified in the question, with \(D(p)>0\), positive-definite \(g(p)\), \(Z(p)\neq0\), and unaligned \(f(p)\). Then
\[
\lambda_{\min}\!\left(\frac{G^{-1}\nabla^2V}{2V}\right)<2.
\]
If the scalar Hessian is positive definite, it follows that
\[
\boxed{0<h_{\min}<2,\qquad 0<c_{\min}<1.}
\]
No assumption of a compact Calabi–Yau realization, integral charges, or symmetric scalar manifold is needed.

**Theorem 2 — complete binary result.** For \(n=2\), all nondegenerate unaligned non-BPS \(Z\neq0\) critical points are described by the family below, up to real changes of special coordinates, axionic translation, and charge scale. Every strict minimum has exactly one \(h=2\) eigenvalue. Depending on its connected minimum component, it has either one or two eigenvalues below \(2\). Across this family,
\[
\{c_{\min}\}=(0,1),\qquad \inf c_{\max}=1,\qquad \sup c_{\max}=4,
\]
and neither endpoint is attained. The exceptional degenerate binary cubics have non-BPS \(Z\neq0\) spectrum \(\{0,2,2,6\}\), so they supply no strict Hessian minima.

The numerical evidence is separate from these proofs: the two requested examples were reproduced at 85-digit working precision; all 73 supplied strict unaligned minima agree with the analytic family; and new random-charge searches produced **444 three-modulus and 388 four-modulus strict unaligned minima**, all refined at 70 digits. These are high-precision consistency checks, not interval certificates. An exhaustive numerical scan is unnecessary because the binary parameter space and its boundaries are treated analytically.

The Hessian conventions were checked before using them. With the question’s sign for \(F\) and positive tensor \(C=e^K d\), the relevant identities are
\[
\mathcal D_i f_j=-iC_{ijk}\bar f^k,\qquad
\mathcal D_i\bar f^k=\delta_i^k\bar Z,
\]
and consequently
\[
\partial_iV=2\bar Z f_i-iC_{ijk}\bar f^j\bar f^k.
\]
Differentiating gives exactly the two blocks in the question:
\[
\begin{aligned}
M_{ij}&=-4i\bar ZC_{ijk}\bar f^k
       -i(\mathcal D_iC_{jkl})\bar f^k\bar f^l,\\
N_{i\bar j}&=2g_{i\bar j}|Z|^2+2f_i\bar f_j
 +2C_{ikl}\bar C_{\bar j}^{\;km}\bar f^l f_m.
\end{aligned}
\]
Their real conversion, including the possible imaginary part of \(N\), is
\[
\frac12\operatorname{Hess}_{\mathbb R}V=
\begin{pmatrix}
\Re(N+M)&\Im(N-M)\\
-\Im(N+M)&\Re(N-M)
\end{pmatrix}
\]
at a critical point. Away from criticality, \(\Gamma^k_{ij}\partial_kV\) must first be added to the covariant \(M\) to compare with ordinary coordinate derivatives. Direct symbolic differentiation of the supplied binary potential gives identically zero residuals for the gradient and both Hessian identities, for arbitrary real charges and arbitrary real local shape \(b\). This also fixes the factor of \(2\) in the question’s normalization.

To construct the binary family, work at
\[
D(r,z)=r^3-rz^2+bz^3,\qquad
(x^1,x^2;y^1,y^2)=(0,0;1,0).
\]
Direct differentiation gives
\[
g=\operatorname{diag}\!\left(\frac34,\frac12\right),\quad
C_{111}=\frac34,\quad C_{112}=0,\quad
C_{122}=-\frac14,\quad C_{222}=\frac{3b}{4},
\]
and
\[
\mathcal D_2C_{222}=\frac{i}{8}(4-27b^2),
\]
with every other independent component of \(\mathcal D C\) zero.

This normal form is available at every positive-metric, positive-volume point: choose the radial vector \(y\), choose a transverse vector orthogonal to it in \(g\), and normalize the transverse metric to \(1/2\). Cubic homogeneity removes the \(r^2z\) term and fixes the \(rz^2\) coefficient. A real homogeneous coordinate change \(X=HX'\) acts on periods through the symplectic matrix \(\operatorname{diag}(H,H^{-T})\). Axionic translation additionally introduces a real quadratic prepotential term, removed by a symplectic shear. An overall positive prepotential coefficient can be removed by inverse electric/magnetic scaling and a constant normalization of the section. Thus the local construction preserves the normalized spectrum. These transformations need not preserve an integral charge lattice.

There is no additional local metric restriction on finite \(b\): the constructed point has \(D=1\) and the positive metric above. More explicitly, throughout the binary coordinates,
\[
\det g=\frac{3r^2-9brz+z^2}{8D^2},\qquad
g_{ab}y^ay^b=\frac34.
\]
Hence the positive-metric region with \(D>0\) is exactly
\[
D(r,z)>0,\qquad 3r^2-9brz+z^2>0.
\]
Every constructed point lies inside an open such region. Membership in a particular Calabi–Yau Kähler cone requires that compactification’s additional global information.

For an unaligned direction \(f_2\neq0\), write
\[
f=\rho e^{i\theta}(s+i\tau,1),\qquad \rho>0.
\]
Eliminating \(Z\) from the criticality equations gives
\[
8s^2-9bs-3=0,\qquad \tau(8s+9b)=0.
\]
Therefore \(\tau\neq0\) requires \(27b^2=4\). For a nondegenerate cubic, every unaligned critical direction is real up to one common phase. Put \(\xi=f_1/f_2\in\mathbb R\). The full family is
\[
\boxed{
\begin{aligned}
&8\xi^2-9b\xi-3=0,\qquad
\xi_\pm=\frac{9b\pm\sqrt{81b^2+96}}{16},\\
&k=\frac{4\xi^2-3}{3\xi}=-\frac43\xi+3b,\\
&f=\rho e^{i\theta}(\xi,1),\qquad
Z=-\frac{i\rho k}{2}e^{3i\theta}.
\end{aligned}}
\]
Here \(\xi\neq0\), and \(k\neq0\) is required by \(Z\neq0\). The central-charge phase is fixed by criticality once \(\theta\) is chosen; it is not an additional independent phase.

Every such \(Z,f\) determines a unique real charge vector. At the normalized point the inverse map is explicitly
\[
\begin{aligned}
q_0&=\sqrt2\left(\frac12\Re Z+\Im f_1\right),&
q_1&=\sqrt2\left(\frac32\Im Z-\Re f_1\right),&
q_2&=2\sqrt2\,\Re f_2,\\
p^0&=\sqrt2\left(\Re f_1+\frac12\Im Z\right),&
p^1&=\sqrt2\left(\frac13\Im f_1-\frac12\Re Z\right),&
p^2&=-\sqrt2\,\Im f_2.
\end{aligned}
\]
Substitution into \(W\) and its first derivatives verifies this map directly. Thus there is no hidden charge-reality constraint on the family.

The true spectral parameter space is particularly simple. Reflection of the transverse coordinate sends \((b,\xi)\) to \((-b,-\xi)\), so choose \(\xi>0\) after identifying that reflection. Define
\[
a=\frac{4\xi^2-3}{8\xi^2+3}\in\left(-1,\frac12\right),\qquad
\chi=\cos(2\theta)\in[-1,1].
\]
The inverse relations and invariant central-charge ratio are
\[
\xi=\frac{\sqrt3}{2}\sqrt{\frac{1+a}{1-2a}},\qquad
b=\frac{2(1+4a)}{3\sqrt3\sqrt{(1+a)(1-2a)}},
\]
\[
\frac{V}{\rho^2}=\frac3{(1+a)(1-2a)},\qquad
\boxed{\frac{|Z|^2}{V}=a^2},\qquad
27b^2-4=\frac{36a(1+2a)}{(1+a)(1-2a)}.
\]
The scale \(\rho\) drops out of the spectrum. Identifying overall charge reversal makes \(\theta\) periodic modulo \(\pi\); opposite signs of \(\sin2\theta\) give orthogonally conjugate Hessians. Thus \((a,\chi)\) covers the spectra, while \((\rho,\theta)\) retains the charge information. The two roots at fixed shape correspond to \(a\mapsto-a-\tfrac12\), after the reflection needed to restore \(\xi>0\); their spectra are generally different. Exclude \(a=0\), where \(Z=0\), and treat \(a=-1/2\) separately as the degenerate cubic.

The exact spectrum is \(h=2\) together with the three eigenvalues of the real symmetric matrix
\[
S(a,\theta)=
\begin{pmatrix}
A&\kappa&0\\
\kappa&2+2e+\beta\chi&-\beta\sin2\theta\\
0&-\beta\sin2\theta&2-\beta\chi
\end{pmatrix},
\]
where
\[
A=2+\frac{16}{3}a(1+a),\qquad
e=\frac43a(1+7a),\qquad
\beta=-12a(1+2a),
\]
\[
\kappa=-\frac{8\sqrt2}{3}a\sqrt{(1+a)(1-2a)}.
\]
Equivalently, with \(d=2+e\),
\[
\det(hI-\mathsf H)=(h-2)P(h),
\]
\[
\boxed{
P(h)=(h-A)\big[(h-d)^2-e^2-\beta^2-2e\beta\chi\big]
      -\kappa^2(h-2+\beta\chi).
}
\]
These equations determine the full spectrum exactly without choosing cubic-radical branches. Each scalar exponent is \(c=(\sqrt{1+4h}-1)/2\).

The exact \(h=2\) eigenvector has a simple geometric interpretation. Rotate tangent vectors by \(\delta t=e^{2i\theta}v\). In this frame \(N\) is real and
\[
M'=M_0+\frac{4-27b^2}{2}e^{2i\theta}E_{22}.
\]
Homogeneity and criticality give
\[
N_{11}-(M_0)_{11}=2g_{11}V,\qquad
N_{12}-(M_0)_{12}=0.
\]
Consequently \(v=i(1,0)\) decouples with eigenvalue \(2\). In the original special coordinates,
\[
\boxed{\delta t^a=i e^{2i\theta}y^a},
\qquad
(\delta x,\delta y)=(-\sin2\theta\,y,\ \cos2\theta\,y).
\]
Here \(\theta\) is the common phase in the fixed real-cubic section convention. This is a radial Hessian identity; it does not assert a continuous symmetry of \(V\) at fixed charges.

The complete minimum region follows from a determinant. Define
\[
\begin{aligned}
\Delta_+(a)&=-8(1+2a)(-1+4a+8a^2)(1+6a+12a^2),\\
\Delta_-(a)&=-8(1+2a)(1+4a)(1+4a+8a^2)(-1+6a+12a^2),\\
\Delta(a,\chi)&=\frac{1+\chi}{2}\Delta_+(a)
              +\frac{1-\chi}{2}\Delta_-(a).
\end{aligned}
\]
Then, on the generic parameter domain,
\[
\boxed{\text{strict minimum}\quad\Longleftrightarrow\quad \Delta(a,\chi)>0.}
\]
This is necessary and sufficient, with no omitted principal-minor condition. Indeed \(A>0\), \(\det S=\Delta\), and the trace of the Schur complement of \(A\) is
\[
2d-\frac{\kappa^2}{A}
=\frac{4(3+10a+22a^2+48a^3+48a^4)}{3+8a+8a^2}>0,
\]
because
\[
3+10a+22a^2+48a^3+48a^4
=\frac12+\left(a+\frac12\right)^2(48a^2+10).
\]
A symmetric \(2\times2\) matrix with positive trace is positive definite exactly when its determinant is positive.

Some phase is stable precisely in the following four intervals. The inequality \(\Delta>0\) supplies the exact allowed phase interval at each \(a\), including \(\chi=\pm1\) whenever their determinant is positive.

| Minimum component | Allowed \(a\) for existence of some stable phase | Number of \(h<2\) at a strict minimum |
|---|---|---:|
| I | \(\displaystyle -1<a<\frac{-1-\sqrt3}{4}\) | 1 |
| II | \(\displaystyle \frac{-3-\sqrt{21}}{12}<a<-\frac12\) | 2 |
| III | \(\displaystyle -\frac12<a<0\) | 2 |
| IV | \(\displaystyle 0<a<\frac{-1+\sqrt3}{4}\) | 1 |

The three nontrivial endpoints are approximately \(-0.6830127018922193\), \(-0.6318813079129867\), and \(0.1830127018922193\). A visualization of this exact inequality and \(c_{\min}\) is saved as [minimum_region.png](minimum_region.png).

The binary exponent bound has a short proof. For \(a<0\), the first diagonal entry of \(S\) is a Rayleigh quotient satisfying
\[
A=2+\frac{16}{3}a(1+a)<2.
\]
For \(a>0\), exact factorization gives
\[
\boxed{
P(2)=768a^3(1+a)(1+2a)\,[1+2a(1-\chi)]>0.
}
\]
Since \(S\) is symmetric, its three eigenvalues are real. If they were all at least \(2\), \(\det(2I-S)\) would be nonpositive, contradicting this identity. Thus \(h_{\min}<2\) on both branches. Positive definiteness gives the other half, \(h_{\min}>0\).

The sharp range is realized within a simple one-parameter subfamily. At \(\chi=1\),
\[
\operatorname{spec}S=
\left\{2+12a+24a^2,\;
2-2a\pm2|a|\sqrt{17+16a}\right\}.
\]
For \(0<a<(\sqrt3-1)/4\), these are strict minima and
\[
h_{\min}=2-2a-2a\sqrt{17+16a}
\]
decreases continuously from \(2\) to \(0\). Therefore every value \(0<c_{\min}<1\) occurs. The endpoints are limits, not strict minima with \(Z\neq0\).

The remaining modes are also controlled. The Schur complement of \(S-2I\) at its radial pivot is
\[
\begin{pmatrix}
24a^2+\beta\chi&-\beta\sin2\theta\\
-\beta\sin2\theta&-\beta\chi
\end{pmatrix}.
\]
Its trace is \(24a^2>0\) and its determinant is
\[
-144a^2(1+2a)[1+2a(1-\chi)].
\]
This gives the mode counts in the table and shows that some eigenvalue always exceeds \(2\). An additional \(h=2\) would require \(\chi=1+1/(2a)\); at that phase,
\[
\Delta=8(1+2a)^2(1+4a)\le0
\]
whenever the phase is admissible in the generic negative-\(a\) domain. Equality at \(a=-1/4,\chi=-1\) is a zero-mode boundary. Hence \(h=2\) is simple at every generic strict minimum.

For binary strict minima, \(2<h_{\max}<20\), so \(1<c_{\max}<4\). In component I, the residual middle eigenvalue exceeds \(2\), while \(\operatorname{tr}S=6+8a+24a^2<22\), proving \(h_{\max}<20\). In the other components the trace itself is below \(11\). The upper and lower limits are attained as limits described next.

All limiting regions are covered analytically:

- **\(a\to0\):** \(\operatorname{spec}\mathsf H\to\{2,2,2,2\}\) for every phase. This supplies \(\sup c_{\min}=1\) and \(\inf c_{\max}=1\), but \(Z=0\) at the limiting point.
- **Finite phase-degeneracy boundaries:** \(\Delta=0\) gives a zero eigenvalue. Approaching from a minimum gives \(c_{\min}\to0\). For example, \(\chi=1,\ a\to(\sqrt3-1)/4\) gives \(\{0,2,5-\sqrt3,5\}\).
- **Infinite shape, \(a\to-1\):**
  \[
  \operatorname{spec}\mathsf H\to
  \{2,2,10-\sqrt{208-192\chi},10+\sqrt{208-192\chi}\}.
  \]
  The limiting spectrum is positive for \(\chi>9/16\), and becomes semidefinite at \(\chi=9/16\). Approaching that corner from strict minima gives \(h_{\max}\to20\), hence \(\sup c_{\max}=4\).
- **The other infinite-shape branch, \(a\to1/2\):**
  \[
  \operatorname{spec}\mathsf H\to
  \{2,6,5-\sqrt{153-72\chi},5+\sqrt{153-72\chi}\}.
  \]
  One eigenvalue is negative for every \(\chi\in[-1,1]\); indeed no strict minima exist beyond the upper endpoint of component IV.
- **Degenerate cubic, \(27b^2=4\):** the real branch \(a=-1/2\) has \(\{0,2,2,6\}\). The extra complex directions must also be included. For \(b=2/(3\sqrt3)\), they are
  \[
  f=\rho e^{i\theta}\left(-\frac{\sqrt3}{4}+i\eta,1\right),\qquad
  \bar Z=\frac{i\rho}{2}e^{-3i\theta}
  \left(\sqrt3+\frac{4i\eta}{3}\right),\quad \eta\in\mathbb R.
  \]
  Here \(\mathcal D C=0\), \(g^{i\bar j}f_i\bar f_j=3|Z|^2\), and exact computation gives
  \[
  \det(hI-\mathsf H)=h(h-2)^2(h-6)
  \]
  for every \(\eta,\theta\). The opposite sign of \(b\) follows by reflection. Thus no exceptional non-BPS \(Z\neq0\) strict minimum was omitted.

For arbitrary \(n\), the proof uses a radial test direction and resolves its equality case. Normalize the cubic locally to
\[
D=r^3-r\sum_A z_A^2+\frac16d^\perp_{ABC}z_Az_Bz_C.
\]
In a real orthonormal complex tangent frame,
\[
C_{000}=\frac2{\sqrt3},\qquad
C_{0AB}=-\frac{\delta_{AB}}{\sqrt3},\qquad C_{00A}=0,
\qquad C_{ABC}=T_{ABC}.
\]
Every component of \(\mathcal D_iC_{jkl}\) with a radial index vanishes. Its transverse components are \(iE_{ABCD}\), where
\[
E_{ABCD}=
\frac23(\delta_{AB}\delta_{CD}+\delta_{AC}\delta_{BD}+\delta_{AD}\delta_{BC})
-\sum_E(T_{ABE}T_{CDE}+T_{ACE}T_{BDE}+T_{ADE}T_{BCE}).
\]
These follow directly from differentiating the canonical cubic metric and connection; they were also checked symbolically in Wolfram Language.

Write the orthonormal matter charge as \(F=(u,v)\), with \(v\in\mathbb C^{n-1}\). The smallest Rayleigh quotient on the two real radial directions is
\[
R=\frac{N_{00}-|M_{00}|}{V}
=\frac{2|Z|^2+\frac{14}{3}|u|^2+\frac23\|v\|^2
 -\frac8{\sqrt3}|Zu|}{V}.
\]
Radial criticality gives
\[
|2u^2-v\cdot v|=2\sqrt3\,|Zu|.
\]
Consequently,
\[
R-2=\frac4{3V}
\left(2|u|^2-\|v\|^2-|2u^2-v\cdot v|\right)\le0,
\]
using
\[
|2u^2-v\cdot v|\ge2|u|^2-|v\cdot v|
\ge2|u|^2-\|v\|^2.
\]
If the inequality is strict, the minimum-eigenvalue principle immediately proves \(h_{\min}<2\).

If \(R=2\), equality in both triangle inequalities, together with \(Z\neq0\) and unalignment, forces a common phase:
\[
F=e^{i\theta}(U,v_0),\qquad U>0,\quad v_0\in\mathbb R^{n-1},
\qquad 0<\|v_0\|^2<2U^2.
\]
A real transverse rotation makes \(v_0=(v_1,0,\ldots,0)\), \(v_1>0\). The transverse criticality equations then require
\[
T_{\alpha11}=0\quad(\alpha\ge2),\qquad
T_{111}=\frac{4U^2-v_1^2}{\sqrt3\,Uv_1}.
\]
The restriction of both Hessian blocks to the radial and first transverse complex directions is therefore precisely a binary Hessian. The displayed formula for \(E\) shows explicitly why spectator couplings do not enter this restriction.

Writing \(s=v_1^2/U^2\in(0,2)\), its binary parameter is
\[
a=\frac{2-s}{4+s}>0,\qquad
27b^2-4=\frac{2(s-2)(s-8)}s>0.
\]
Thus the exceptional degenerate binary case cannot occur here. The positive determinant \(P(2)\) already proved forces an eigenvalue below \(2\) on this four-real-dimensional restriction. The full minimum eigenvalue is no larger. This proves Theorem 1, including the saturated radial case.

The proposed \(n-1\) strengthening fails at an exact rational cubic. For \(n=3\), take
\[
D=r^3-r(z^2+w^2)+\frac59z^3-5zw^2,
\]
\[
x=(0,0,0),\qquad y=(1,0,0),
\]
\[
(q_0,q_r,q_z,q_w;\ p^0,p^r,p^z,p^w)
=(0,-15,24,0;\ 11,0,0,0).
\]
Direct evaluation gives
\[
D=1,\quad g=\operatorname{diag}\!\left(\frac34,\frac12,\frac12\right),
\quad V=242,\quad Z=-i\sqrt2,\quad
f=(6\sqrt2,6\sqrt2,0).
\]
The gradient is exactly zero, and \(f\) is unaligned. Direct differentiation of the full potential gives
\[
\boxed{
\operatorname{spec}\mathsf H=
\left\{
\frac{2(110-\sqrt{2233})}{121},\
2,\
\frac{2(110+\sqrt{2233})}{121},\
\frac{398}{121},\
6,\
\frac{3902}{121}
\right\}.
}
\]
Numerically this is
\[
\{1.0371135635893778791,\ 2,\ 2.5992500727742584845,\
3.2892561983471074380,\ 6,\ 32.247933884297520661\}.
\]
All six eigenvalues are positive, and **only one is below \(2\)**. For \(n=4\), add \(-rs^2-5zs^2\) and set the additional electric and magnetic charges to zero. This adds the eigenvalues \(\{6,3902/121\}\). Repeating that construction gives exactly one subunit exponent for every \(n\ge3\).

The supplied survey examples were reproduced first, using the original, unmodified cy_core.py and 85-digit refinement:

| Model and specified charges | Reproduced exponent spectrum |
|---|---|
| Bicubic: \((-5000,600,-400;6,30,-20)\) | \((0.2367652142954404455643306,\ 0.5325677191524438083546735,\ 1,\ 1.7612480619650278515398262)\) |
| Degree 18: \((0,-252,-288;-4,48,-42)\) | \((0.1870464548191498942732317,\ 1,\ 1.3701755920029484137722318,\ 3.0761956879532070190784289)\) |

Their respective normalized gradient residuals were \(3.28\times10^{-86}\) and \(4.24\times10^{-85}\). The recovered points, charges, full spectra, and source hash are saved in example_crosschecks.json.

For all 73 supplied strict unaligned minima, the original point was converted to the canonical real frame and its actual complex \(Z,f\) were used to recover \(b,\xi,\theta,a\). Across the 35 bicubic and 38 degree-18 points, the maximum discrepancies were:

| Check against the stored 65-digit data | Maximum absolute discrepancy |
|---|---:|
| Imaginary part of \(f_1/f_2\) in the canonical frame | \(4.34\times10^{-53}\) |
| Projective equation \(8\xi^2-9b\xi-3\) | \(7.12\times10^{-53}\) |
| Analytic versus stored normalized eigenvalues | \(6.14\times10^{-53}\) |
| Identity \(|Z|^2/V=a^2\) | \(1.34\times10^{-54}\) |

All 35 bicubic minima have two subunit exponents. Among the 38 degree-18 minima, 35 have one and three have two. Separately, 112 explicitly constructed family points, including both root signs, four phases, and parameters close to the limiting regions, were converted back to real charges and evaluated through the original core’s differentiated potential. At 85 digits the maximum normalized gradient residual was \(9.25\times10^{-86}\), the spectral discrepancy was \(3.24\times10^{-66}\), and the explicit \(h=2\) eigenvector residual was \(2.76\times10^{-77}\).

An independent exact Wolfram check used \(\xi=1\), \(b=5/9\), \(\rho=1\), \(e^{i\theta}=(3+4i)/5\). Substitution of reconstructed charges into the full potential, followed by differentiation, returned gradient \(\{0,0,0,0\}\), \(V=121/36\), zero difference between the direct and predicted characteristic polynomials, and zero \(h=2\) eigenvector residual. The decisive general identities were checked with Factor, FullSimplify, polynomial reduction using \(\sin^22\theta+\cos^22\theta=1\), and real-domain Reduce. The actual Wolfram inputs and outputs are retained.

The new general-\(n\) tests used genuinely random cubics and charges followed by Newton search in all \(2n\) real coordinates. Every cubic was normalized to have \(D=1\), \(g=\operatorname{diag}(3/4,1/2,\ldots)\) at the starting point. Two explicitly different ensembles were used:

- **Broad:** independent symmetric transverse tensor coefficients from \(N(0,5^2)\), and all \(2n+2\) charges independently from \(N(0,10^2)\).
- **Targeted:** independent unit-width Gaussian perturbations of the exact counterexample’s transverse tensor coefficients and of every charge. This increases the yield of unaligned minima without setting criticality by construction.

All starts were \(x=0,\ y=(1,0,\ldots)\). Discovery used analytic real gradients and Hessians, damped Newton iteration, positive-volume/positive-metric checks, and normalized residual tolerance \(2\times10^{-11}\). Initial retention required \(h_{\min}>10^{-7}\), nonzero \(Z\), non-BPS character, and unalignment above \(10^{-7}\). Failed searches and all accepted inputs are archived. Seeds are 2026110303/04 for the targeted \(n=3/4\) ensembles and 2026110313/14 for the broad ensembles.

| \(n\) | Ensemble | Draws | Strict unaligned minima | Refined observed \(c_{\min}\) range |
|---:|---|---:|---:|---|
| 3 | Targeted | 500 | 418 | \(0.0426744312182763\)–\(0.994053320376351\) |
| 3 | Broad | 3,000 | 26 | \(0.0000879025645537150\)–\(0.968024957144479\) |
| 4 | Targeted | 500 | 387 | \(0.0386569191997325\)–\(0.997318339161406\) |
| 4 | Broad | 3,000 | 1 | \(0.114457845393556\) |

All **832** retained minima were re-solved at 70 decimal digits, treating the archived decimal coefficients and charges as exact real inputs. No refinement failed. The largest normalized criticality residual was \(9.603\times10^{-59}\). With the counting threshold \(h<2-10^{-40}\), the distributions were:

| Number of eigenvalues below \(2\) | \(n=3\) minima | \(n=4\) minima |
|---:|---:|---:|
| 1 | 361 | 327 |
| 2 | 48 | 37 |
| 3 | 30 | 1 |
| 4 | 5 | 23 |

Three broad-ensemble \(n=3\) minima have genuinely different matter-charge phases. They need not contain \(h=2\): a saved full witness has its nearest eigenvalue to \(2\) separated by \(0.04656786667779126035\). Thus the binary exact \(c=1\) observation does not extend to every higher-dimensional branch.

For independent numerical validation, the analytic dressed-charge derivatives were compared with the special-geometry blocks at 30 arbitrary noncritical points in \(n=2,3,4\), with relative Hessian discrepancy below \(2.42\times10^{-15}\). At ten retained minima, independent 80-digit differentiation of the original \(V=|Z|^2+g^{-1}f\bar f\) agreed with the dressed-potential Hessian to relative error below \(3.01\times10^{-80}\). Refinement of those representatives at 90 digits changed the 70-digit eigenvalues by at most \(7.03\times10^{-69}\).

These finite samples describe the stated search distributions; they are not an invariant measure on cubic models or a complete enumeration of attractors. Their residual and precision checks are not interval existence proofs. The universal conclusion instead rests on the analytic arguments above, which cover all binary phases, both infinite-shape limits, both discriminant limits, and the arbitrary-\(n\) equality case.

The calculations concern the classical two-derivative cubic theory and local scalar stability. They do not establish global black-hole flows or a compactification of every constructed cubic. Related non-BPS Hessian analyses in magic supergravities are discussed by [Ferrara and Marrani, “N=8 non-BPS Attractors, Fixed Scalars and Magic Supergravities”](https://arxiv.org/abs/0705.3866); the derivations here are independently checked calculations, and this work did not perform an exhaustive literature-priority review.

All files are in this folder. The principal files are:

| Files | Contents |
|---|---|
| REPORT.md | This report. |
| [REPRODUCE.md](REPRODUCE.md) | Exact Python commands, seeds, and Wolfram execution order. |
| SOURCE_HASHES.json; ARTIFACT_MANIFEST.json; DELIVERY_CHECK.json | Original-source hashes, package versions, produced-file inventory/hashes, and final consistency checks. |
| reproduce_examples.py; example_crosschecks.json | Independent refinement of the two requested charge examples. |
| verify_hessian.py; hessian_verification.json | Exact arbitrary-charge binary gradient and Hessian checks. |
| family_crosschecks.py; family_crosschecks.json | Canonical parameter recovery and spectral checks for all 73 survey minima. |
| constructed_family_checks.py; constructed_family_checks.json | Real-charge reconstruction and original-core checks at 112 family points. |
| wolfram_checks.wl | Saved Wolfram Language inputs of the main calculation. |
| plot_minimum_region.py; minimum_region.png | Plot of the analytic stability region and \(c_{\min}\). |
| binary_independent/NOTES.md; 01_geometry.wl through 14_radial_eigenvector_crosscheck.wl; wolfram_verification.json | Independent binary derivation, exceptional cases, exact inputs and decisive outputs. |
| general_n/THEOREM.md; numerical_results.md | General theorem, counterexample, and detailed numerical methodology/results. |
| general_n/general_n_core.py; random_newton.py; high_precision.py | Analytic derivatives, random-charge discovery, and arbitrary-precision refinement. |
| general_n/newton_n3_* and newton_n4_* | Full trial logs, accepted inputs, statuses, summaries, and 70-digit JSONL results for both ensembles. |
| general_n/verify_geometry.wl; verify_counterexample.wl; wolfram_*results.txt; wolfram_counterexample_tool_result.json | Exact geometry and direct-potential counterexample verification, including returned outputs. |
| general_n/validate_derivatives.py; derivative_validation.json; validate_original_potential.py; original_potential_validation.json | Independent derivative and precision comparisons. |
| general_n/noncommon_phase_witness.json; counterexample*.json | Full numerical non-common-phase witness and retained counterexample exploration data. |
| proof_audit/ | Independent audit of the radial inequality, equality case, active binary restriction, and exact determinant, with its Wolfram inputs/results. |

No older scientific result was assumed in these proofs.
