**Result — 2026-11-03.** The nonlinear \((1,2)\) selection rule is an exact theorem on the aligned branch of every real cubic prepotential, in every dimension and at every charge phase. A stronger statement holds: the entire covariant cubic tensor vanishes whenever any argument lies in \(E_0\oplus E_2\). However, **the rule is false on general non-BPS cubic branches**: an explicit three-modulus, positive-metric, strictly stable counterexample below has \(\Gamma=(9-\sqrt{33})/15\neq0\) in a normalized channel. The aligned zero modes are generally lifted at quartic order, with either sign; they are not automatically moduli. These conclusions follow from analytic proofs, official Wolfram calculations, and independent exact Python algebra.

**Alignment and the theorem.** Put \(D=d_{abc}y^ay^by^c/6\), \(L_a=D_a/(2D)\), and \(f_a=D_aZ\). Alignment means
\[
f_a=\zeta L_a,\qquad \zeta\neq0.
\]
Equivalently, the matter-charge vector has no component tangent to constant volume. This definition is covariant relative to the specified cubic structure; it does not identify an arbitrary-gauge \(K_a\) with an invariant covector. Criticality gives
\[
Z=-i\frac{\zeta^2}{\bar\zeta},\qquad Q^2=4|\zeta|^2.
\]
With the fixed \(F=-D\) convention and \(C=e^Kd\), the attractor equation contains **\(-iC\)**; the plus-\(i\) example in the problem specification uses the opposite Yukawa sign.

Write \(\zeta=i\rho e^{-i\phi}\), \(s=\sin2\phi\), \(c=\cos2\phi\). For \(\Delta=(\delta x,\delta y)\), define \(A=c\delta x-s\delta y\), \(B=s\delta x+c\delta y\). Then
\[
\boxed{\begin{aligned}
\nabla^2V(\Delta,\Delta)&=4Q^2[(L\cdot A)^2+g(B,B)],\\
\nabla^3V(\Delta,\Delta,\Delta)&=-\frac{Q^2}{D}d_{abc}B^aB^bB^c.
\end{aligned}}
\]
Thus \(E_1=\{A=0\}\), \(E_2=\{B=0,A\parallel y\}\), and \(E_0=\{B=0,L\cdot A=0\}\), with dimensions \(n,1,n-1\). Polarization proves the selection rule.

The proof uses cubic homogeneity:
\[
y^a\mathcal D_aC_{bcd}=0,\qquad
(\mathcal D_a\mathcal D_bC_{cde})y^dy^e=0.
\]
It does **not** assume \(\mathcal DC=0\), a hidden global reflection, or analytic first-order flows. The assumptions are an interior patch with \(D>0\), finite positive-definite \(g\), and finite \(Q^2>0\). Nonlinear stability is separate. Exact checks cover all **20 and 56 independent cubic components** for \(n=2,3\), arbitrary cubic coefficients in the local normal form, and a phase-complete charge parametrization including D0–D6.

There is no universal count of stable branches for unspecified cubics and charges. At a fixed point the remaining charge directions solve \(C_{abc}z^bz^c=\lambda g_{a\bar b}\bar z^b\), \(\lambda\neq0\). For \(D=r^3-rz^2+kz^3\), \(27k^2\neq4\), there are precisely one aligned and two unaligned projective charge directions; the latter satisfy \(8r_f^2-9kr_f-3=0\), where \(r_f=f_1/f_2\). This is not a count of attractors for the same charges. Degenerate cubics can have continuous families; the general \(n\ge3\) enumeration remains open.

**Zero modes and stability.** Normalize locally to \(D=r^3-r|z|^2+\mathscr C(z)\). For the zero vector \((c(0,a),-s(0,a))\), whose squared \(G\)-norm is \(|a|^2/2\), elimination of the massive variables gives
\[
\boxed{V_{\rm red}(a)=Q^2+\kappa(a)+O(|a|^5),\qquad
\kappa(a)=Q^2c^3\left[\frac{|a|^4}{12}
-\frac{|\nabla\mathscr C(a)|^2}{16}\right].}
\]
This includes massive-field relaxation. For \(Q^2=2,c=1,n=2\), \(\mathscr C=0\) gives \(+a^4/6\), while \(\mathscr C=a^3\) gives \(-23a^4/24\): positive metric alone does not ensure an attractor. At \(c=0\), every cubic has exact D0–D6 moduli \(x=0,\ D(y)=|q_0/p^0|\). Symmetric models also have true non-BPS moduli. Other vanishing quartics require higher-order analysis.

The appropriate literature comparison is the corrected massive-exchange calculation in [Nampuri–Tripathy–Trivedi, arXiv:0705.4554, Eq. (37)](https://arxiv.org/abs/0705.4554). It corrects the omitted relaxation and D6 cubic-instability claim in [Tripathy–Trivedi, hep-th/0511117, Appendix B](https://arxiv.org/abs/hep-th/0511117). The convention conversion agrees exactly with the formula above at the D0–D4 phase.

| Channel or test | Result | Evidence |
|---|---|---|
| Aligned \((E_2;E_1,E_1)\) | Identically zero | All-\(n\) proof; exact Wolfram \(n=2,3\) |
| Aligned \((E_1;E_0,E_1)\) | Identically zero | Same full cubic identity |
| Aligned \((E_2;E_0,E_2)\) | Identically zero | Same identity |
| Aligned \((E_0;E_0,E_0)\) | Identically zero | Same identity |
| Aligned \((E_2;E_0,E_0,E_2)\) | Zero; relevant curvature also zero | All-\(n\) proof; exact \(n=2,3\) |
| Aligned pure-null quartic | Generally nonzero: \(\kappa\) above | All-\(n\) derivation; independent exact checks |
| Other quartics, including \(E_1^2E_0^2\) | Some potential-tensor components nonzero | Exact examples in PROOF.md; full normal form not inferred |
| Tuned unaligned binary \((1,2)\) point | Zero | Exact reconstruction |
| Tuned unaligned ternary \((1,2)\) point | Nonzero | Independent exact Wolfram and SymPy |

All reported zeros are symbolic identities, not tolerance-based numerical zeros.

**A strict cubic counterexample.** Take
\[
\begin{aligned}
D={}&y_1^3-y_1(y_2^2+y_3^2)-\frac{\sqrt{66}}9y_2^3
+\frac{\sqrt{66}-9\sqrt2}{12}y_2y_3^2,\\
t_*={}&(i,0,0),\\
(q_0,q_1,q_2,q_3;p^0,p^1,p^2,p^3)
={}&(0,\sqrt{66}/8,1,0;\,3\sqrt2/8,0,0,0).
\end{aligned}
\]
Here \(D_*=1\), \(G_*=\operatorname{diag}(3/4,1/2,1/2)\oplus\operatorname{diag}(3/4,1/2,1/2)\), \(Q^2=9/16\), and \(|Z|^2=3(7+\sqrt{33})/128>0\). The Hessian eigenvalues are
\[
\{2,2,6,(7-\sqrt{33})/3,h_-,h_+\},\qquad
h_\pm=\frac{15+\sqrt{33}\pm\sqrt{282+22\sqrt{33}}}{6},
\]
all strictly positive. Alignment fails because \(f_2\neq0=L_2\). With unit vectors
\[
u_1=\frac2{\sqrt3}\partial_{y_1},\quad
u_2=\sqrt2\,\partial_{x_3},\quad w=\sqrt2\,\partial_{y_2},
\qquad
\boxed{\langle w,\Gamma(u_i,u_j)\rangle_G
=\begin{pmatrix}0&0\\0&(9-\sqrt{33})/15\end{pmatrix},}
\]
the nonzero entry is approximately \(0.2170291568974647560\); JSON files retain 80-digit displays of exact algebraic values. Deleting the third modulus removes this slow axion and gives the protected binary comparison.

For \(A=a_1u_1+a_2u_2\), the stipulated horizon correspondence gives a forced logarithm when \(a_2\neq0\), and the specified free-energy contribution
\[
-\frac{(9-\sqrt{33})^2}{675}\,a_2^4\vartheta^5\log\vartheta.
\]
Other exponents below one are present. No complete asymptotically flat exterior or total low-temperature expansion is claimed.

**Beyond cubic.** For a general prepotential, \(\nabla^3V\) cannot be expressed using only \(C,\mathcal DC,Z,DZ\): its holomorphic component contains
\[
-i(\mathcal D_a\mathcal D_bC_{cde})\bar f^d\bar f^e.
\]
The full holomorphic and mixed formulae are in PROOF.md. A decisive local example is
\[
F=(X^0)^2\left[-t^3+\frac{i\beta}{120}(t-i)^5\right],
\quad q_0=p^1=1.
\]
At \(t=i\), the point remains exactly critical with \(Q^2=2\), \(g=3/4\), and \(H=\operatorname{diag}(6,2)\), but \(\Gamma=-\beta/(30\sqrt3)\). The lower tensors \(C=3/4,\mathcal DC=0\) remain unchanged. Both algebra systems verify this exactly.

For \(F=-D+i\epsilon(X^0)^2\), keep charges fixed and include the attractor displacement. At \(D_*=1\), write \(\sqrt8\,\zeta=u+iv\), with real \(u,v\) and \(u^2+v^2>0\). The aligned radial continuation obeys
\[
h_s'=\frac{15(u^2-v^2)}{2(u^2+v^2)},\qquad
h_f'=-\frac{15(3u^2+v^2)}{2(u^2+v^2)}<0.
\]
Thus no aligned phase retains \(c=2\) to first order. One explicitly specified fixed-cubic continuation of the ternary example also fails an exact rank-consistency test. These results do not exclude other corrected unaligned resonances.

**Scope and delivery.** The proved protection concerns aligned cubic critical points and their images under actual dualities; it is not universal \(N=2\) protection. Unresolved questions include a general branch classification, higher-order flatness when \(\kappa\) degenerates, all zero-mode insertions in the coupled normal form, and an exhaustive corrected-model search. Earlier EMCS and STU+\(\alpha u^3\), \(Z=0\) surveys were not re-audited. Neither a compactification realization nor novelty priority is asserted for the counterexamples.

Full statements, proofs and conventions are in [PROOF.md](PROOF.md). [ARTIFACTS.md](ARTIFACTS.md) lists scripts, exact logs/JSON, SHA-256 hashes and rerun commands. All outputs are inside the working directory; prior evidence was not modified. Source PDFs had embedded text; no OCR was needed. The 300-dpi renders TT0511117 pages 28–29 and NTT07054554 pages 8–10 were inspected and agreed with extraction; filenames and reading limits are recorded in zero_sources/inspection_manifest.json.
