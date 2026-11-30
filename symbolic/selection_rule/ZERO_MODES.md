# Aligned cubic zero modes: exact result and proof

Date: 2026-11-03. This file addresses T3 and the requested quartic qualification. All formulae use the real metric \(G=g\oplus g\), as specified. In particular, no extra factor of two is absorbed into the zero-mode amplitudes. The symbol \(\mathcal C\) below denotes the transverse cubic polynomial; \(C_{abc}=e^K d_{abc}\) denotes the special-geometry Yukawa tensor.

## 1. Frame, phase, and theorem

Normalize at the critical point to
\[
D(r,s)=r^3-r|s|^2+\mathcal C(s),\qquad x=0,\quad y=(1,0),
\qquad g(p)=\operatorname{diag}(3/4,1/2,\ldots,1/2).
\]
The normal form is available for every real cubic at a point where \(D>0\) and \(g>0\). The positive metric is used to split the radial direction and choose an orthonormal shape basis. No assumption that the scalar manifold is symmetric is made.

Let \(c_\phi^2+s_\phi^2=1\) be the aligned phase, and write a real tangent vector as
\[
\delta x=c_\phi A+s_\phi B,\qquad
\delta y=-s_\phi A+c_\phi B,
\quad A=(h,a),\quad B=(t,b).
\]
Then \(h\) spans \(E_2\), \(a\in\mathbb R^{n-1}\) spans \(E_0\), and \(B\) spans \(E_1\). These are coordinate amplitudes: \(\|a\|_G^2=|a|^2/2\), \(\|h\|_G^2=3h^2/4\). The quadratic Taylor polynomial is
\[
V_2=\frac{Q^2}{2}\bigl(9h^2+3t^2+2|b|^2\bigr).
\]
The main calculation proves the stronger cubic identity
\[
(\nabla^3V)_p(\delta,\delta,\delta)=-6Q^2D(B).
\tag{1}
\]
This independent calculation checked (1) for the general binary cubic and all phases. Thus every cubic component with any argument in \(E_0\oplus E_2\) vanishes. In particular all four channels \(0+0\to0\), \(0+1\to1\), \(0+2\to2\), and \(1+1\to2\) vanish exactly.

**Theorem (quartic lifting).** Eliminate the massive variables \((h,t,b)\) by their stationary equations at fixed null amplitude \(a\). The implicit-function theorem applies because their Hessian is positive definite for \(Q^2>0\). The resulting Lyapunov--Schmidt reduced potential is
\[
\boxed{
V_{\rm red}(a)=Q^2+\kappa(a)+O(|a|^5),\qquad
\kappa(a)=Q^2c_\phi^3
\left[\frac{|a|^4}{12}-\frac{|\nabla\mathcal C(a)|^2}{16}\right].}
\tag{2}
\]
At the D0--D4 reflection phase \(c_\phi=1,s_\phi=0\), the remainder can be written \(O(|a|^6)\). This is a statement about the potential after massive relaxation, not its restriction to a straight coordinate line. It is also the leading potential on the dynamical center manifold: the center velocity starts at cubic order, so its quadratic massive displacement agrees with the stationary reduction.

The same formula can be written without the normalized shape basis. Let \(f^a\) be real in the cubic special-coordinate frame, primitive in the sense \(D_a f^a=0\), and let the corresponding zero vector be \((c_\phi f,-s_\phi f)\). Then
\[
\kappa(f)=\frac{Q^2c_\phi^3}{2}
\left[(g_{a\bar b}f^af^b)^2-
g^{i\bar j}C_{iab}\bar C_{\bar j\bar c\bar d}
f^af^bf^cf^d\right].
\tag{3}
\]
Formula (3) is invariant under real changes of the cubic frame; the real structure and phase specifying the aligned branch are part of its definition.

**Theorem (requested mixed fourth channel).** Let
\(\mathcal T_4=\nabla_{(i}\nabla_j\nabla_k\nabla_{l)}V\).
On \(E_2\oplus E_0\),
\[
\boxed{\mathcal T_4[(h,a)^4]=81Q^2h^4+24\kappa(a).}
\tag{4}
\]
Consequently \(\mathcal T_4(E_2,E_0,E_0,E_2)=0\). The same ordered fourth derivative is zero: commutator differences involve a radial--shape curvature component which also vanishes. The curvature term from the inverse target metric therefore does not restore the requested \(0+0+2\to2\) scalar-force channel for constant weight-zero amplitudes. This statement does not set every other fourth-order channel to zero.

## 2. Dimension-independent proof of (2)

Use \(A_{ij}=D_{ij}(y)\) only within this section. It is invertible near the regular point. Euler homogeneity and the Sherman--Morrison identity give
\[
g^{-1}=-4D A^{-1}+2yy^T.
\tag{5}
\]
For real charges define the axion-shifted polynomials
\[
e_0=q_0+q\cdot x+p\cdot D'(x)-p^0D(x),\quad
e=q+D''(x)p-p^0D'(x),\quad m=p-p^0x.
\]
Substitution in the defining special-geometry potential, without using an attractor equation, yields
\[
V=\frac{2e_0^2+2(m\cdot D')^2-2D\,m^TD''m
 +(e\cdot y)^2+2D^2(p^0)^2}{4D}
 -\frac12e^T(D'')^{-1}e.
\tag{6}
\]
The official Wolfram check independently constructs \(V\) from \(W,D_aW,g^{-1}\), so (6) is not the only implementation used.

A polynomial charge chart convenient for exact algebra is
\[
(p^0,p^r;q_0,q_r)
=(v(v^2+3),1-v^2;1+3v^2,3v(1-v^2)),
\quad p^A=q_A=0,
\]
\[
Q^2=2(1+v^2)^3,\quad c_\phi=\frac{1-v^2}{1+v^2},\quad
s_\phi=\frac{2v}{1+v^2}.
\tag{7}
\]
An overall charge scale supplies arbitrary \(Q^2>0\); continuity on the phase circle includes the omitted \(v=\infty\) endpoint. This chart includes \(v=\pm1\), unlike the chart obtained by dividing every charge by \(1-v^2\).

Put \(x=(0,c_\phi\tau a)\), \(y=(1,-s_\phi\tau a)\), and abbreviate
\(A_2=|a|^2\), \(C_3=\mathcal C(a)\), \(B_4=|\nabla\mathcal C(a)|^2\).
Then
\[
D=1-s_\phi^2A_2\tau^2-s_\phi^3C_3\tau^3,\qquad
D''=\begin{pmatrix}6&2s_\phi\tau a^T\\
2s_\phi\tau a&-2I-s_\phi\tau\mathcal C''(a)\end{pmatrix}.
\tag{8}
\]
The identities \(\mathcal C''(a)a=2\nabla\mathcal C(a)\) and
\(a\cdot\nabla\mathcal C(a)=3\mathcal C(a)\) show that a fourth-order contraction of the inverse in (8) depends only on \(A_2^2,B_4\). For an explicit check, set
\[
\alpha=p^rc_\phi+q_rs_\phi/6,
\qquad \gamma=p^0c_\phi^2-2p^rc_\phi s_\phi-q_rs_\phi^2/3.
\]
Solving \(D''w=e\) recursively gives
\[
\begin{aligned}
e^T(D'')^{-1}e={}&q_r^2/6
+\bigl(q_rp^0c_\phi^2/3-2\alpha^2\bigr)A_2\tau^2\\
&-6\alpha(p^0c_\phi^2-s_\phi\alpha)C_3\tau^3
+\gamma^2(A_2^2/6-B_4/2)\tau^4+O(\tau^5).
\end{aligned}
\tag{9}
\]
This recursion involves only vectors \(a,\nabla\mathcal C(a),\mathcal C''(a)\nabla\mathcal C(a)\); no dimensional assumption occurs. Inserting (9) in (6) gives the straight-line coefficient
\[
V_{4,\rm line}=Q^2\left[
\left(\frac{s_\phi^2}{2}+\frac{c_\phi^2}{6}+\frac{c_\phi^3}{12}\right)|a|^4
+\frac{c_\phi^2(1-c_\phi)}{16}|\nabla\mathcal C(a)|^2\right].
\tag{10}
\]

Because (1) vanishes with two null arguments, the ordinary cubic term linear in a massive variable is determined entirely by the connection and Hessian. Directly, it is
\[
V_3\big|_{a^2\times\mathrm{massive}}
=Q^2\left[3s_\phi h|a|^2+c_\phi t|a|^2
+\frac{c_\phi}{2}b\cdot\nabla\mathcal C(a)\right].
\tag{11}
\]
Solving the massive equations to quadratic order therefore gives
\[
h=-s_\phi|a|^2/3+O(a^3),\quad
t=-c_\phi|a|^2/3+O(a^3),\quad
b=-c_\phi\nabla\mathcal C(a)/4+O(a^3).
\tag{12}
\]
Their exchange subtraction is
\[
\Delta V_4=Q^2\left[
\left(\frac{s_\phi^2}{2}+\frac{c_\phi^2}{6}\right)|a|^4
+\frac{c_\phi^2}{16}|\nabla\mathcal C(a)|^2\right].
\tag{13}
\]
Subtracting (13) from (10) proves (2). In normal coordinates the same result is simply the pure-null fourth Taylor coefficient, since (1) kills the cubic massive-exchange vertex there. This explains why coordinate exchange cannot be omitted, even though the covariant cubic tensor is zero.

## 3. Proof of the mixed fourth and curvature statements

For the unrotated real vector \(A=(h,a)\), define
\[
S=g^{-1}(\partial_Ag)A
=\left(-2h^2-\frac43|a|^2,\;-4ha-\nabla\mathcal C(a)\right).
\]
The connection on the phase-rotated vector \(U=(c_\phi A,-s_\phi A)\) is
\[
\Gamma(U,U)=\left(-c_\phi s_\phi S,
 (s_\phi^2-1/2)S\right).
\tag{14}
\]
Writing \(K(A,S)=g^{-1}(\partial_Ag)S\), its radial component is
\[
K(A,S)_r=4h^3+8h|a|^2+4\mathcal C(a).
\tag{15}
\]
The radial component of \(g^{-1}(\partial_A^2g)A\) is \(3K(A,S)_r/2\); this follows from degree-three homogeneity of \(D\). The geodesic expansion
\[
\phi(\tau)=p+\tau U-\tfrac12\tau^2\Gamma(U,U)
+\tfrac16\tau^3\{-\partial_U\Gamma(U,U)+2\Gamma(U,\Gamma(U,U))\}+O(\tau^4)
\]
then gives
\[
\mathcal T_4(U^4)=24V_{4,\rm line}(U)
-3H_{\rm cov}(\Gamma(U,U),\Gamma(U,U))
+9Q^2h(1-3s_\phi^2)K(A,S)_r.
\tag{16}
\]
Here \(H_{\rm cov}=\nabla^2V\), not the dimensionless mass operator. Expanding (6) as above, now retaining the radial amplitude \(h\), yields
\[
\begin{aligned}
\frac{V_{4,\rm line}(U)}{Q^2}={}&
\frac{9+21s_\phi^2}{4}h^4
+\left(-\frac32+9s_\phi^2\right)h^2|a|^2
+3s_\phi^2h\mathcal C(a)\\
&+\left(\frac16+\frac{s_\phi^2}{3}+\frac{c_\phi^3}{12}\right)|a|^4
+\frac{c_\phi^2(1-c_\phi)}{16}|\nabla\mathcal C(a)|^2.
\end{aligned}
\tag{17}
\]
Only the identities used in (9) are required for this block-inverse expansion. The Hessian term in (16) is
\[
\frac{Q^2}{4}\left[(9s_\phi^2+3c_\phi^2)S_r^2
+2c_\phi^2|S_{\rm shape}|^2\right].
\]
Substitution cancels both \(h^2|a|^2\) and \(h\mathcal C(a)\), proving (4). The arbitrary binary and ternary cases were also checked by direct exact expansion, rather than only substituting into (17).

For curvature, at the canonical point
\[
\Gamma(\partial_{x^r},\partial_{x^r})=\partial_{y^r},\quad
\Gamma(\partial_{x^r},\partial_{x^A})=\partial_{y^A},\quad
\Gamma(\partial_{x^A},\partial_{x^B})=
\tfrac23\delta_{AB}\partial_{y^r}
+\tfrac14\mathcal C_{ABC}\partial_{y^C}.
\]
The two connection pairings entering \(R_{x^rx^Ax^rx^B}\) both equal \(\delta_{AB}/2\), so this curvature component is zero. Kähler curvature is invariant under applying the same phase rotation \(e^{\theta J}\) to all four arguments. Thus
\[
R(E_2,E_0,E_2,E_0)=0
\tag{18}
\]
at every aligned phase. The commutator identities for fourth derivatives, together with the diagonal Hessian, make the ordered mixed derivative agree with its vanishing symmetrization in this channel.

Other fourth-order potential projections need not vanish. For example, at \(n=2,\mathcal C=0,c_\phi=1,Q^2=2\), in the coordinate eigenbasis \(z=\partial_{x^2},f=\partial_{x^1},b_r=\partial_{y^1},b_s=\partial_{y^2}\),
\[
\mathcal T_4(z,z,b_r,b_r)=\frac83,
\qquad \mathcal T_4(f,z,b_r,b_s)=-\frac{16}{3}.
\tag{19}
\]
These are symmetrized potential-tensor components, not complete coefficients of a chosen coupled scalar--gravity normal form. Curvature and nonlinear coordinate changes must be retained before drawing a horizon-log conclusion from them.

## 4. Stability, true moduli, and scope

For \(n=2,\mathcal C(a)=ka^3\),
\[
\kappa(a)=\frac{Q^2c_\phi^3}{48}(4-27k^2)a^4.
\tag{20}
\]
With \(Q^2=2,c_\phi=1\), \(k=0\) gives \(a^4/6\) (lifted stable center direction), whereas \(k=1\) gives \(-23a^4/24\) (nonlinear instability). Both have positive metric at the point. Thus a regular positive-metric critical point is not automatically a stable attractor. For a unit-\(G\) null vector the coefficient is multiplied by four relative to the displayed coordinate direction \(a=1\).

The sign of \(c_\phi^3\) matters: the entire phase circle is protected against the \(1+1\to2\) resonance, but not against quartic instability. If \(\kappa\) is positive definite, it establishes a local minimum in the center directions. If it is negative in any direction, the point is not a local minimum. If it has nontrivial zeros, higher orders are needed in those directions.

At \(c_\phi=0\), the charges are pure D0--D6 in the canonical frame. On \(x=0\),
\[
V=\frac{q_0^2}{2D(y)}+\frac{(p^0)^2D(y)}2.
\]
Every point with \(D(y)=|q_0/p^0|\) is a critical point, including in the axion directions; therefore the \(n-1\) constant-volume directions are true moduli to all orders for **every** real cubic on the positive-metric patch. Symmetric cubic models also have exact moduli on their standard non-BPS charge orbits. Outside these proven cases, quartic vanishing alone does not establish all-order flatness. The condition for identically vanishing (2) at \(c_\phi\ne0\) is
\(|\nabla\mathcal C(a)|^2=\tfrac43|a|^4\) for all shape vectors; a classification or all-order implication was not assumed here.

A nonzero positive quartic can produce the known slow center approach proportional to an inverse square root of the logarithmic horizon coordinate. Hence protection of the isolated \(1+1\to2\) channel is not a statement that arbitrary zero-mode excitations have a smooth horizon.

## 5. Primary-reference comparison and visual reading record

[Tripathy--Trivedi, hep-th/0511117](https://arxiv.org/abs/hep-th/0511117), Appendix B.2, p.28, Eq.(128), computes the quartic on the straight massless coordinate subspace. At the canonical D0--D4 seed this is \(V_4=|a|^4/2\), the \(c_\phi=1,Q^2=2\) specialization of (10). Its conclusion about generic positivity omits massive-field relaxation. Its p.29 claim of nonzero massless cubic for D6 charge is also not valid for the aligned family.

[Nampuri--Tripathy--Trivedi, arXiv:0705.4554](https://arxiv.org/abs/0705.4554), pp.8--10, Eqs.(30)--(40), explicitly supplies the missing exchange term. Their Eq.(37) agrees with (2) at \(c_\phi=1\), under their convention \(D_{abc}^{\rm paper}=-d_{abc}/6\). Their p.3 explicitly corrects the earlier D6 cubic claim. Our arbitrary-phase coefficient extends the explicit D0--D4 comparison; no priority claim is made for that extension.

Both PDFs contain embedded text. OCR was not needed. The following pages were rendered at 300 dpi and visually inspected: `zero_sources/TT0511117_p28.png`, `zero_sources/TT0511117_p29.png`, and `zero_sources/NTT07054554_p08.png`, `zero_sources/NTT07054554_p09.png`, `zero_sources/NTT07054554_p10.png`. The displayed equations and prose agreed with the embedded-text extraction. No uncertain symbol remains in the formulas used above. Metadata, character counts and render paths are in `zero_sources/inspection_manifest.json`.

For an explicit sign and factor conversion of the 2007 Eq.(37), take the normalized seed \(q_0=p^r=1\), so \(Q^2=2\). Their quantities are
\[
D^{\rm paper}=-1,\quad
D_{ab}^{\rm paper}=\operatorname{diag}(-1,1/3,\ldots,1/3),\quad
D_{iab}^{\rm paper}a^aa^b=(|a|^2/3,-\nabla\mathcal C(a)/3).
\]
Thus their first inverse-matrix contraction is
\(-|a|^4/9+|\nabla\mathcal C(a)|^2/3\), and their second quadratic contraction is \(|a|^2/3\). Their Eq.(37) is exactly
\[
-\frac38\left[-\frac{|a|^4}{9}
+\frac{|\nabla\mathcal C(a)|^2}{3}\right]
+\frac98\frac{|a|^4}{9}
=\frac{|a|^4}{6}-\frac{|\nabla\mathcal C(a)|^2}{8},
\]
which equals (2) with \(Q^2=2,c_\phi=1\).

## 6. Exact verification record and reruns

All zeros reported here are exact symbolic zeros; no floating-point tolerance is used.

| Check | Method | Result |
|---|---|---|
| General binary cubic, arbitrary phase, all covariant cubic components | SymPy full cubic polynomial | Exactly \(-6Q^2D(B)\) |
| Binary reduced quartic | SymPy full fourth jet and Schur complement | Eq.(20), exact |
| Binary reduced quartic, independent implementation | Wolfram Language, original \(W,DW,g^{-1}\) along quadratic massive solution | Residual `0` |
| Dimension-independent raw and reduced quartic | Wolfram Language, invariant Neumann-series algebra | Both residuals `0` |
| General ternary cubic, arbitrary phase and both null amplitudes, all massive couplings | SymPy exact rational expansion | Residual `0` |
| Binary symmetrized and ordered \(E_2^2E_0^2\) fourth derivative | Direct metric derivatives and geodesic expansion | Exact `0` |
| Ternary full fourth tensor on \(E_2\oplus E_0\) | Direct exact potential and connection expansion | Eq.(4), residual `0` |
| All-dimensional radial--shape curvature | Displayed geometric identity | Exact `0` |

Rerun Python checks from this directory with the specified interpreter:

```powershell
python zero_exact.py
python zero_analyze.py
python zero_fourth.py
python zero_n3_reduced.py
python zero_n3_fourth.py
```

In Wolfram Language, evaluate `Get[".../zero_verify.wl"]` and `Get[".../zero_invariant_verify.wl"]`. Both scripts export JSON beside themselves. The first constructs the potential from the original definitions; the second checks the dimension-independent invariant algebra. Relevant outputs are `zero_n2_results.json`, `zero_fourth_results.json`, `zero_n3_results.json`, `zero_n3_fourth_results.json`, `zero_wolfram_results.json`, and `zero_invariant_results.json`.
