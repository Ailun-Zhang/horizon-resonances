# Independent audit of the universal subunit-exponent theorem

The proposed proof is valid, provided the theorem explicitly retains **unaligned**, `D>0`, positive-definite scalar metric, real cubic coefficients, `Z != 0`, and `f != 0`. The proof establishes the stronger statement `h_min < 2` at every such critical point, without assuming stability. A positive-definite real Hessian then gives `0 < c_min < 1`.

This is an independent algebraic audit of the proposed proof, using the specified conventions and the files of the main calculation as claims to check. It is not a literature novelty assessment. I independently reconstructed the canonical tensors, radial bound, equality classification, active-sector Hessian, and decisive determinant. All exact Wolfram checks described below were evaluated in Wolfram Language. No numerical search was needed for this proof.

## 1. Conventions and Hessian normalization

In a real orthonormal frame for the Kahler metric, write the matter-charge covector as `F=(u,v_A)`. The real target metric is the identity on the doubled real tangent space. From

\[
\mathcal D_i f_j=-iC_{ijk}\bar f^k,
\qquad \mathcal D_i\bar f^k=\delta_i^k\bar Z,
\qquad \partial_iV=2\bar Zf_i-iC_{ijk}\bar f^j\bar f^k,
\]

covariantly differentiating once gives exactly the two Hessian blocks stated in the specification:

\[
M_{ij}=-4i\bar ZC_{ijk}\bar f^k-i(\mathcal D_iC_{jkl})\bar f^k\bar f^l,
\]

\[
N_{i\bar j}=2\delta_{ij}|Z|^2+2f_i\bar f_j
+2C_{ikl}\bar C_j{}^{km}\bar f^lf_m.
\]

For Hermitian `N` and symmetric `M`, expansion in `delta t=delta x+i delta y` gives

\[
\frac12\operatorname{Hess}_{\mathbb R}V
=\begin{pmatrix}
\Re(N+M)&\Im(N-M)\\
-\Im(N+M)&\Re(N-M)
\end{pmatrix}.
\]

Thus the mass matrix uses the displayed block matrix divided by `V`, not by `2V`. In particular a one-complex-dimensional restriction has smallest Rayleigh quotient `(N_00-|M_00|)/V`. I inspected `verify_hessian.py` of the main calculation: it consistently subtracts the Christoffel-gradient term when checking the holomorphic covariant Hessian away from stationarity, and its conversion factors agree with this derivation.

## 2. Canonical cubic geometry for arbitrary n

At a regular positive-volume, positive-metric point choose the radial unit vector `e_0=2y/sqrt(3)` and real orthonormal transverse vectors. Euler homogeneity gives `L_0=sqrt(3)`, `L_A=0` and

\[
C_{000}=\frac2{\sqrt3},\qquad C_{00A}=0,
\qquad C_{0AB}=-\frac{\delta_{AB}}{\sqrt3}.
\]

The remaining real symmetric tensor `C_ABC` is arbitrary. In constant real linear coordinates representing this frame at the point,

\[
\Gamma^k{}_{ij}
=iC_{ijk}+i\sqrt3(\delta_{ij}\delta_{k0}
+\delta_{ik}\delta_{j0}+\delta_{jk}\delta_{i0})
-3i\sqrt3\delta_{i0}\delta_{j0}\delta_{k0},
\qquad K_i=i\sqrt3\delta_{i0}.
\]

These formulas follow directly by differentiating
`g_ij=(D_i D_j/D^2-D_ij/D)/4`; they are valid for arbitrary transverse dimension. Substitution in `D_i C_jkl=2K_i C_jkl-Gamma C-Gamma C-Gamma C` gives

\[
\mathcal D_0C_{ijk}=0,
\]

and every component with any radial index vanishes. For purely transverse indices,

\[
\begin{aligned}
\mathcal D_A C_{BCD}
={}&\frac{2i}{3}(\delta_{AB}\delta_{CD}
+\delta_{AC}\delta_{BD}+\delta_{AD}\delta_{BC})\\
&-i\sum_E\left(C_{ABE}C_{ECD}
+C_{ACE}C_{EBD}+C_{ADE}C_{EBC}\right).
\end{aligned}
\]

The sum is over transverse indices. The result is manifestly completely symmetric. A direct symbolic three-modulus check, retaining every coefficient of the transverse cubic, independently reproduced these identities; see `02_geometry_and_spectators.wl`.

## 3. Radial bound and all equality cases

Set `B=||v||^2`, `S=v dot v`, and `V=|Z|^2+|u|^2+B`. The radial entries are

\[
N_{0\bar0}=2|Z|^2+\frac{14}{3}|u|^2+\frac23B,
\qquad M_{00}=-\frac{8i}{\sqrt3}\bar Z\bar u.
\]

Radial stationarity reads

\[
2\bar Zu=\frac i{\sqrt3}(2\bar u^2-\bar S).
\]

It follows, without dividing by `u`, that

\[
R_{\mathrm{rad,min}}-2
=\frac4{3V}\left(2|u|^2-B-|2u^2-S|\right)\le0.
\]

Indeed `|2u^2-S| >= 2|u|^2-|S| >= 2|u|^2-B`. If either inequality is strict, the minimum eigenvalue of the full mass matrix is already below two. If `u=0`, the inequality is strict for every nonzero `f`.

At an unaligned equality point, `B>0`. Equality forces `|S|=B` and equal phases of `S` and `u^2`, with `B<=2|u|^2`. The endpoint `B=2|u|^2` would imply `Z u=0`; since `Z != 0`, this would imply `f=0`, a contradiction. Therefore

\[
0<B<2|u|^2,
\qquad F=e^{i\theta}(U,V_t,0,\ldots,0),
\qquad U,V_t>0,
\]

after a real transverse rotation. The common phase follows because equality in `|sum_A v_A^2|<=sum_A|v_A|^2` makes all `v_A^2` share a phase. Signs are absorbed into the real transverse vector.

## 4. The active sector really is binary

Put `s=V_t^2/U^2`, so `0<s<2`. The two active stationarity equations give

\[
\bar Z=\frac{iU(2-s)}{2\sqrt3}e^{-3i\theta},
\qquad C_{111}=\frac{4-s}{\sqrt{3s}}.
\]

For every spectator `alpha`, stationarity gives `C_{alpha 11}=0`. This condition is decisive: one must not omit spectator contractions merely because `f_alpha=0`.

The canonical radial tensor and `C_{alpha 11}=0` eliminate every spectator contribution to the active `N` block. They also give

\[
\mathcal D_1 C_{111}=i(2-3C_{111}^2),
\]

because the otherwise present term `-3i sum_alpha C_{11alpha}^2` vanishes. Thus the active holomorphic block is exactly the binary block. In fact all active-spectator entries of both `M` and `N` vanish: in the only nontrivial derivative term,

\[
\mathcal D_1 C_{\alpha11}
=-3i\sum_E C_{11E}C_{1\alpha E}=0.
\]

Consequently the active real four-plane is invariant, a stronger fact than the compression argument needed for the Rayleigh proof. Arbitrary spectator-only coefficients cannot modify these four eigenvalues. This was independently checked for an arbitrary three-modulus cubic with the spectator coefficients left symbolic in `03_full_active_block_check.wl`.

## 5. Independent active-matrix and determinant check

Scale `U=1` and rotate tangent vectors by `delta t=e^(2i theta) eta`. Then

\[
V=\frac{(s+4)^2}{12},\qquad
M'=M_0+(2-3C_{111}^2)s\,e^{2i\theta}E_{11}.
\]

Direct contraction yields
`N_00-(M_0)_00=2V` and `N_01-(M_0)_01=0`, so the imaginary radial vector has exact eigenvalue two. Define

\[
a=\frac{2-s}{4+s}\in(0,1/2),\quad
u_\theta=\cos2\theta,\quad v_\theta=\sin2\theta.
\]

The other three eigenvalues belong to the symmetric matrix

\[
T=\begin{pmatrix}
A&k&0\\
k&2+2e+\beta u_\theta&-\beta v_\theta\\
0&-\beta v_\theta&2-\beta u_\theta
\end{pmatrix},
\]

\[
A=2+\frac{16}3a(1+a),\quad
e=\frac43a(1+7a),\quad
\beta=-12a(1+2a),\quad
k=-\frac{8\sqrt2}3a\sqrt{(1+a)(1-2a)}.
\]

An independent Wolfram construction from the canonical `C`, `D C`, `M`, and `N` gave a zero matrix residual against this `T`. It also returned

\[
\det(2I-T)
=768a^3(1+a)(1+2a)
\left[1+2a(1-u_\theta)\right]>0.
\]

Since `T` is real symmetric, its eigenvalues are real. If all three were at least two, the determinant would be nonpositive. At least one is therefore strictly below two. This finishes the equality case and hence the universal theorem.

## 6. Reporting qualifications

- Do not remove the unaligned hypothesis in an all-dimensions statement: the one-modulus non-BPS branch has spectrum `{2,6}`, is positive definite, and has no exponent below one.
- The conclusion `0<c_min<1` uses positive-definite Hessian explicitly. Mathematical strict local minima with a degenerate Hessian can require higher-order analysis; the specification itself defines the relevant strict-minimum region by all `h>0`.
- The proof is local and applies to any real cubic with `D>0,g>0`. It supplies no additional statement about membership in a chosen compactification's global Kahler cone.
- A minor endpoint wording issue in the binary notes: at the putative extra-`h=2` phase, `Delta=8(1+2a)^2(1+4a)` is **nonpositive**, rather than strictly negative, throughout its admissible negative-`a` interval. It vanishes at `a=-1/4,u=-1` and at the degenerate `a=-1/2`. This still excludes strict minima and does not alter any theorem.

No unresolved algebraic or equality-case gap was found in the universal at-least-one theorem. This audit does not establish the stronger at-least-`n-1` claim.

## 7. Verification files and outputs

Run the following Wolfram files in order, in one session:

1. `01_radial_and_active_sector.wl`: `V=(s+4)^2/12`; radial eigenvector residual `{0,0}`; canonical `T` residual zero; determinant residual `0`; strict positivity assertion `True` under `0<a<1/2,-1<=u_theta<=1`.
2. `02_geometry_and_spectators.wl`: direct metric `diag(3/4,1/2,1/2)`; radial covariant derivative components all zero; complete symmetry `True`; transverse derivative formula residual zero; spectator-free active derivative residual `0`.
3. `03_full_active_block_check.wl`: active `N`, `M_0`, and derivative-term residuals all zero matrices; all active-spectator mixing entries zero.

The essential outputs are additionally recorded in `wolfram_verification.json`. All three input files are self-contained apart from the explicitly documented sequential variable reuse.
