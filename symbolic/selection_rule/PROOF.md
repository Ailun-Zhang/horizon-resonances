**Selection rules and their limits in cubic special geometry.**

Date: 2026-11-03. This appendix uses the following normalization. Write \(D(y)=d_{abc}y^ay^by^c/6\), \(f_a=D_aZ\), \(\bar f^{a}=g^{a\bar b}\overline{f_b}\), and \(\mathcal T=\nabla^3V\). The letter \(D\) without an index denotes the cubic volume; \(\mathcal D_a\) below denotes the Kähler and Levi-Civita covariant derivative. A bar on an index is retained in tensor formulae even though \(g\) and the cubic coefficients are real in the specified special frame.

**Conventions and regularity.** For \(F=-D(X)/X^0\), \(t=x+iy\), and the positive cubic tensor \(C_{abc}=e^Kd_{abc}\), the special-geometry identity has the sign

\[
\mathcal D_af_b=-iC_{abc}\bar f^c,\qquad
\partial_aV=2\bar Zf_a-iC_{abc}\bar f^b\bar f^c. \tag{1}
\]

Thus the plus-\(i\) example in the question must either replace \(C\) by \(-C\) or change the prepotential convention. No definition of \(V,G,H\), or \(\Gamma\) is changed here. Direct differentiation of \(F=-t^3\), \(q_0=p^1=1\), \(t=i\), gives \(\mathcal D_tD_tZ=-3/\sqrt8\), fixing this sign. A regular point in this appendix means an interior point of a local patch with \(0<D<\infty\), finite positive-definite \(g\), and \(0<Q^2=V<\infty\). Positive metric does not imply nonlinear stability. We state a theorem for critical points and call them attractors only when stability has also been established. No integral charge lattice, global Kähler cone, or Calabi–Yau realization is assumed.

**Definition 1 (alignment).** In the real cubic structure define the real covector

\[
L_a=\frac{D_a(y)}{2D(y)},\qquad
g^{a\bar b}L_b=2y^a,\qquad L_ag^{a\bar b}L_b=3.
\]

A non-BPS, nonzero-central-charge point is aligned when

\[
f_a=\zeta L_a,\quad \zeta\ne0;
\qquad\text{equivalently}\quad
\left(\delta^a{}_b-\frac{2}{3}y^aL_b\right)\bar f^b=0. \tag{2}
\]

This says that the matter charge has no component tangent to \(D=\mathrm{constant}\). It is a tensorial condition once the cubic structure and its Euler/no-scale direction are specified, and is invariant under coordinate changes carrying that structure. It is Kähler-phase independent. It is not a claim that \(K_a\) in an arbitrary Kähler gauge is an invariant covector, nor that arbitrary symplectic dualities preserve the particular fixed cubic frame. Images under actual dualities can satisfy the transported theorem without satisfying (2) in a preselected frame.

Using \(C_{abc}y^by^c=L_a/2\), (1) reduces exactly to

\[
\bar Z\zeta=i\bar\zeta^2,
\quad Z=-i\frac{\zeta^2}{\bar\zeta},
\quad |f|^2=3|Z|^2=3|\zeta|^2,
\quad Q^2=4|\zeta|^2. \tag{3}
\]

Equations (2)–(3) are necessary and sufficient for an aligned critical point.

**Proposition 2 (all charges on the aligned branch).** At any prescribed physical point, remove its axion by the exact charge dressing

\[
\begin{aligned}
\widetilde p^a&=p^a-p^0x^a,\\
\widetilde q_a&=q_a+d_{abc}p^bx^c-\tfrac12p^0d_{abc}x^bx^c,\\
\widetilde q_0&=q_0+q_ax^a+\tfrac12d_{abc}p^ax^bx^c
-\tfrac16p^0d_{abc}x^ax^bx^c.
\end{aligned} \tag{4}
\]

For real \(u,v\), \(R=u^2+v^2>0\), every aligned solution and only such solutions has

\[
\begin{aligned}
\widetilde q_0&=D\frac{v(3u^2+v^2)}{2R},&
\widetilde q_a&=D_a\frac{u(v^2-u^2)}{2R},\\
p^0&=\frac{u(u^2+3v^2)}{2R},&
\widetilde p^a&=y^a\frac{v(v^2-u^2)}{2R},\\
\zeta&=\sqrt{D/8}(u+iv),& Q^2&=DR/2.
\end{aligned} \tag{5}
\]

Proof. In the splitting into \(y\) and \(D_av^a=0\), the transverse components of \(D_aW\) first force \(\widetilde q_a\propto D_a\), then \(D_{ab}\widetilde p^b\propto D_a\). The matrix \(D_{ab}\) is nonsingular: \(D_{ab}=4D(L_aL_b-g_{ab})\), whose radial eigenvalue has the opposite sign to its nonzero shape eigenvalues. Hence \(\widetilde p^a\propto y^a\). Write these coefficients as \(\widetilde q_0=DA\), \(\widetilde q_a=D_aB\), \(p^0=P\), \(\widetilde p^a=My^a\). Then
\[
W=D[A-3M+i(3B+P)],\qquad
D_aW=\tfrac12D_a[(P-B)+i(A+M)].
\]
Set \(u=P-B,v=A+M\), impose (3), and solve the four real linear equations for \(A,B,P,M\). They give (5). The map between real charges and \((Z,f_a)\) is nonsingular in a regular special-Kähler patch. Formula (4) is invertible. This proves completeness at the specified point. In particular, (5) includes \(u^2=v^2\), the D0–D6 endpoints omitted by the old \(p^1=1\) rational chart. \(\square\)

**Theorem 3 (full cubic tensor on the aligned branch).** Let \(d_{abc}\) be any real symmetric cubic tensor and \(n\ge1\). At a regular aligned non-BPS critical point, write

\[
\zeta=i\rho e^{-i\phi},\quad Z=-\rho e^{-3i\phi},\quad \rho>0,
\qquad s=\sin(2\phi),\quad c=\cos(2\phi).
\]

For a real tangent vector \(\Delta=(a,b)=(\delta x,\delta y)\), put
\[
A=ca-sb,\qquad B=sa+cb.
\]
Then
\[
\boxed{\quad
(\nabla^2V)(\Delta,\Delta)=4Q^2[(L\cdot A)^2+g(B,B)],\qquad
\mathcal T(\Delta,\Delta,\Delta)
=-8Q^2C_{abc}B^aB^bB^c
=-\frac{Q^2}{D}d_{abc}B^aB^bB^c.\quad} \tag{6}
\]

Consequently
\[
\begin{aligned}
E_1&=\{A=0\},&\dim E_1&=n,\\
E_2&=\{B=0,\ A\parallel y\},&\dim E_2&=1,\\
E_0&=\{B=0,\ L\cdot A=0\},&\dim E_0&=n-1.
\end{aligned} \tag{7}
\]
The eigenvalues of \(H\) are respectively \(2,6,0\). More strongly than the requested selection rule,
\[
\boxed{\mathcal T(E_0\oplus E_2,T_p\mathcal M,T_p\mathcal M)=0.} \tag{8}
\]
In particular \(\Gamma\equiv0\) on \(E_1\times E_1\to E_2\), including every mixed slow polarization.

Proof. The elementary identities following from cubic homogeneity are
\[
\Gamma^a{}_{ib}y^b=i\delta_i^a,\qquad
\mathcal D_i y^a=\tfrac i2\delta_i^a,\qquad
R_{ij}:=L_iL_j-g_{ij}=2C_{ijk}y^k. \tag{9}
\]
Here \(\Gamma^a{}_{ib}\) is the holomorphic Kähler connection, not the horizon tensor. Indeed \(g\) is homogeneous of degree \(-2\), and its derivatives in the imaginary coordinates are fully symmetric. Thus \(y^b\partial_b g_{i\bar j}=ig_{i\bar j}\), giving the first identity. The second also uses \(\partial_i y^a=-i\delta_i^a/2\).

For the Kähler-weight-two cubic tensor,
\[
\mathcal D_i C_{jkl}=2K_iC_{jkl}
-\Gamma^m{}_{ij}C_{mkl}-\Gamma^m{}_{ik}C_{jml}
-\Gamma^m{}_{il}C_{jkm}.
\]
Here \(\partial_b\) in the preceding identity is the holomorphic derivative; explicitly \(y^b\partial_{y^b}g=-2g\) and \(y^b\partial_b g=ig\). Since \(K_i=iL_i\) and \(y^iL_i=3/2\), (9) implies
\[
y^i\mathcal D_i C_{jkl}=0. \tag{10}
\]
Special geometry makes \(\mathcal D_iC_{jkl}\) symmetric in all four indices. Hence contracting any of its indices with \(y\) gives zero. Differentiating its double radial contraction, using \(\mathcal D_i y^a=i\delta_i^a/2\), also gives
\[
(\mathcal D_i\mathcal D_jC_{klm})y^ly^m=0. \tag{11}
\]
Neither (10) nor (11) asserts \(\mathcal DC=0\).

The general Hessian formulae in convention (1) are
\[
\begin{aligned}
M_{ij}:=\nabla_i\partial_jV
&=-4i\bar Z C_{ijk}\bar f^k
-i(\mathcal D_iC_{jkl})\bar f^k\bar f^l,\\
N_{i\bar j}:=\nabla_i\partial_{\bar j}V
&=2g_{i\bar j}|Z|^2+2f_i\bar f_{\bar j}
+2C_{ikl}\bar C_{\bar j}{}^{km}\bar f^lf_m.
\end{aligned} \tag{12}
\]
Insert \(f=\zeta L\), \(\bar f^a=2\bar\zeta y^a\), (9)–(10), and \(R g^{-1}R=g+LL\). One obtains
\[
M=Q^2e^{4i\phi}R,\qquad N=Q^2(g+LL).
\]
Since \(e^{2i\phi}(a+ib)=A+iB\), the real Hessian is the first identity (6). The radial projector is \(P_yv=(2/3)y(L\cdot v)\); diagonalizing gives (7).

Differentiate (12) covariantly, keeping the charges fixed. Equations (10)–(11) remove all derivative-of-\(C\) terms after alignment. The remaining complex components are
\[
\mathcal T_{ijk}=-4i\bar Z^2C_{ijk},\qquad
\mathcal T_{ij\bar k}=-4i\bar\zeta^2C_{ijk}, \tag{13}
\]
and their conjugates. The real-frame notation on the right of the mixed identity is legitimate because \(C=e^Kd\) is real at this point.

For clarity, the algebra behind the second identity uses
\[
R_i{}^aR_j{}^bC_{kab}=C_{ijk}+L_ig_{jk}+L_jg_{ik},
\quad C_{ija}R_k{}^a=L_kR_{ij}-C_{ijk},
\quad \bar Z\zeta=i\bar\zeta^2.
\]
The terms with \(L_kg_{ij}\) and \(L_kR_{ij}\) cancel pairwise; the two surviving cubic terms sum to \(-4i\bar\zeta^2C\).

Let \(\xi=A+iB=e^{2i\phi}\Delta t\). Adding the holomorphic and mixed components gives
\[
\begin{aligned}
\mathcal T(\Delta^3)
&=2Q^2\operatorname{Re}\{C[-i\xi^3+3i\xi^2\bar\xi]\}\\
&=-8Q^2C(B,B,B),
\end{aligned}
\]
because the \(A^2B\) terms cancel. This proves the second identity (6). Polarization yields the full trilinear statement (8). \(\square\)

**Exact verification and the local normal form.** At any positive-metric point, choose a real linear basis with radial vector \(y\) and \(g\)-orthogonal shape vectors of squared norm \(1/2\). After factoring out the positive constant \(D(p)\), the volume is exactly
\[
\widehat D(r,z)=r^3-r|z|^2+\mathscr C(z),\qquad
g_p=\operatorname{diag}(3/4,1/2,\ldots,1/2). \tag{14}
\]
The arbitrary homogeneous shape cubic \(\mathscr C\) is not discarded. `aligned_exact.wl` reconstructs \(W,D_aW,g^{-1}\) directly, computes all third Taylor coefficients, and subtracts all three real Levi-Civita terms. For \(n=2\), \(\mathscr C=k_{30}z^3\); for \(n=3\), \(\mathscr C=k_{30}z_1^3+k_{21}z_1^2z_2+k_{12}z_1z_2^2+k_{03}z_2^3\). In both cases every coefficient in (6) vanishes exactly after subtraction. All 20 and 56 independent symmetric cubic components are checked, respectively. The arbitrary real phase uses \(s=2uv/R,c=(v^2-u^2)/R\); no division by \(u\), \(v\), or \(u^2-v^2\) occurs. The tensor files contain every ordered component, not a sample of polarizations. This is an algebraic verification of a proof valid for all \(n\), not an extrapolation from small \(n\).

**Proposition 4 (what a branch classification does and does not mean).** At a fixed regular point, every non-BPS \(Z\ne0\) charge direction corresponds to a nonzero solution of the antiholomorphic tensor-eigenvector equation
\[
C_{abc}z^bz^c=\lambda g_{a\bar b}\bar z^b,
\qquad\lambda\ne0,\qquad
\bar Z=\frac i2\lambda,\quad z^a=\bar f^a. \tag{15}
\]
Projectivize \(z\); its complex scale restores the two real charge parameters. The aligned solution is \([z]=[y]\). Unaligned solutions are the other real-algebraic components of (15). For fixed charges, this equation must also be solved as the point varies, with positivity and stability imposed. Thus BPS/non-BPS-\(Z=0\)/non-BPS-\(Z\ne0\) are classes of solutions, not a universal count of attractors or charge branches. Continuous moduli and bifurcations preclude a universal finite branch count without specifying the cubic, charges, and physical component. See also the explicitly constructed extra cubic branches in [Tripathy, arXiv:1701.00368](https://arxiv.org/abs/1701.00368).

There is an explicit local count for a generic binary cubic in (14). Let \(\mathscr C=\kappa z^3\) and write \(w=z^1/z^2=a+ib\) when \(z^2\ne0\). Equation (15) becomes
\[
12a^2-9\kappa a-2=0,\qquad b(12a+9\kappa)=0.
\]
If \(27\kappa^2\ne4\), necessarily \(b=0\). There are exactly two real unaligned projective directions, in addition to the aligned direction \(z^2=0\). In terms of the ratio \(r=f_1/f_2\), they obey
\[
8r^2-9\kappa r-3=0.
\]
All three have nonzero central charge. This counts charge cones at the fixed point, not three stable attractors for the same charge vector. At \(27\kappa^2=4\), one direction has \(Z=0\), and a continuous family of complex relative phases appears; the generic count no longer applies. For \(n\ge3\), (15) is the algebraic characterization, not an asserted solved enumeration.

Finally, \(Z=0\) criticality requires \(d_{abc}z^bz^c=0\) for a nonzero complex \(z\). Euler's identity then gives \(D(z)=0\), so the complex projective cubic is singular. This necessary condition neither constructs nor proves stability of a \(Z=0\) branch.

**Theorem 5 (zero modes and their leading lift).** Use the normalized local cubic (14), and let \(a\in\mathbb R^{n-1}\) label the zero vector \(N(a)=(c(0,a),-s(0,a))\). Thus \(\|N(a)\|_G^2=|a|^2/2\); \(a\) is a coordinate amplitude, not automatically a unit amplitude. Eliminate the \(n+1\) massive coordinates by the analytic implicit-function equation \(\partial_{\rm massive}V=0\). The resulting Lyapunov–Schmidt reduced potential is

\[
V_{\rm red}(a)=Q^2+\kappa(a)+O(|a|^5),\qquad
\boxed{\kappa(a)=Q^2c^3\left(\frac{|a|^4}{12}
-\frac{|\nabla\mathscr C(a)|^2}{16}\right).} \tag{16}
\]

There is no cubic term. This is the leading potential on the center directions. It does not identify the full invariant center manifold of the coupled gravitational radial equations with a static minimization graph. Equivalently, for a real primitive vector \(f\) with \(D_af^a=0\), the zero vector is \((cf,-sf)\) and
\[
\kappa(f)=\frac{Q^2c^3}{2}\left[
(g_{a\bar b}f^af^b)^2-
g^{i\bar j}C_{iab}\bar C_{\bar j\bar c\bar d}f^af^bf^cf^d\right].
\]

Proof. The massive Hessian is positive and invertible by (7), so the reduction exists locally and analytically. If \(M_{IJ}\) is the massive Hessian in any fixed local coordinates, the standard coefficient is
\[
\kappa(a)=\frac{V_{NNNN}}{24}
-\frac18 V_{INN}(M^{-1})^{IJ}V_{JNN}. \tag{17}
\]
All derivatives in (17) are ordinary coordinate derivatives. Their combination is independent of the choice of the quadratic graph.

Here is a dimension-independent calculation of both terms. Put \(A_2=|a|^2\), \(B_4=|\nabla\mathscr C(a)|^2\). Direct expansion on the straight null line gives
\[
\frac{V_{NNNN}}{24}
=Q^2\left[\left(\frac{s^2}{2}+\frac{c^2}{6}
+\frac{c^3}{12}\right)A_2^2
+\frac{c^2(1-c)}{16}B_4\right]. \tag{18}
\]
One may obtain (18) without differentiating an inverse metric four times. With \(D_{ab}\) denoted by \(\mathsf A\), use the exact dressed-charge formula
\[
V=\frac{\widetilde q_0^2}{2D}
-\frac12\widetilde q^{\,T}\mathsf A^{-1}\widetilde q
+\frac{(\widetilde q\cdot y)^2}{4D}
+\frac{D(p^0)^2}{2}
+\frac{(D_a\widetilde p^a)^2}{2D}
-\frac12\widetilde p^{\,T}\mathsf A\widetilde p. \tag{19}
\]
On the null line, \(D=1-s^2A_2\tau^2-s^3\mathscr C(a)\tau^3\). The shape block of \(\mathsf A\) is \(-2I-s\tau\,\mathscr C''(a)\), with off-diagonal radial block \(2s\tau a\). A Neumann expansion through order four, using
\(\mathscr C''(a)a=2\nabla\mathscr C(a)\) and \(a\cdot\nabla\mathscr C(a)=3\mathscr C(a)\), reduces all terms to \(A_2^2\) and \(B_4\) and yields (18). The explicit invariant coefficient calculation is in zero_invariant_verify.wl, with exact zero residuals.

For completeness the exchange term follows directly from geometry. Let \(M_{ijk}=\partial_{y^i}g_{jk}\). At (14),
\[
M_{111}=-\tfrac32,\qquad M_{1AB}=-\delta_{AB},\qquad
M_{ABC}=-\tfrac14\mathscr C_{ABC}.
\]
For any \(\Delta=(a,b)\), the real connection satisfies
\[
\mathsf C^x(\Delta,\Delta)=g^{-1}M(a,b),\qquad
\mathsf C^y(\Delta,\Delta)=\tfrac12g^{-1}[M(b,b)-M(a,a)].
\]
On \(N(a)\), its massive components in the rotated \((A,B)\) frame are
\[
(\mathsf C_{NN})_{A_1}=\tfrac{2s}{3}A_2,\qquad
(\mathsf C_{NN})_{B_1}=\tfrac{2c}{3}A_2,\qquad
(\mathsf C_{NN})_{B_{\rm shape}}=\tfrac c2\nabla\mathscr C(a).
\]
Theorem 3 gives \(V_{INN}=M_{IJ}(\mathsf C_{NN})^J\). Hence the exchange in (17) is
\[
Q^2\left[\left(\frac{s^2}{2}+\frac{c^2}{6}\right)A_2^2
+\frac{c^2}{16}B_4\right].
\]
Subtracting it from (18) proves (16). This derivation works in every dimension, including phase endpoints; the rational phase chart used in some verification scripts extends there by continuity and a common charge rescaling. \(\square\)

Consequences. A positive-definite \(\kappa\) proves a strict local minimum; a negative value in any direction proves nonlinear instability. For \(n=2\), \(Q^2=2,c=1\), \(\mathscr C=0\) gives \(\kappa=a^4/6>0\), whereas \(\mathscr C(a)=a^3\) gives \(\kappa=-23a^4/24\). Both points have the same positive metric and semidefinite quadratic spectrum. A zero quartic does not by itself prove an all-order modulus. At \(c=0\), however, (5) has only D0–D6 charges, and
\[
V(x=0,y)=\frac{q_0^2}{2D(y)}+\frac{(p^0)^2D(y)}2.
\]
The locus \(D(y)=|q_0/p^0|\) consists of exact critical points; the axionic gradients vanish there and the normal Hessian is positive. Thus there are genuine \(n-1\) local moduli for any cubic at this phase. Symmetric cubic models likewise have true moduli on their non-BPS orbit; general non-symmetric cubics at other phases need (16) and, when it degenerates, higher orders.

**Proposition 6 (the requested four-point channel).** In the same coordinate amplitudes, the fully symmetrized fourth covariant derivative restricted to \(E_2\oplus E_0\) is
\[
\nabla^4_{\rm sym}V[(c(h,a),-s(h,a))^4]
=81Q^2h^4+24\kappa(a). \tag{20}
\]
In particular, \(\nabla^4_{\rm sym}V(E_2,E_2,E_0,E_0)=0\). The corresponding ordered derivative has the same zero.

The calculation is a geodesic Taylor expansion of (19). If \(\Delta\) is the initial velocity, \(\mathsf c=\mathsf C(\Delta,\Delta)\), and
\(j=2\mathsf C(\Delta,\mathsf c)-(\partial_\Delta\mathsf C)(\Delta,\Delta)\), its fourth coefficient is
\[
\nabla^4_{\rm sym}V(\Delta^4)
=V^{(4)}(\Delta^4)-6V^{(3)}(\Delta,\Delta,\mathsf c)
+3V^{(2)}(\mathsf c,\mathsf c)+4V^{(2)}(\Delta,j). \tag{21}
\]
Substitution of the connection just displayed gives (20); arbitrary shape coefficients and phases were checked independently for \(n=2,3\). Ordered-minus-symmetric terms are curvature–Hessian commutators. The relevant curvature is zero:
\[
\mathcal R(E_2,E_0,E_2,E_0)=0. \tag{22}
\]
At \(s=0,c=1\), the two connection pairings for the radial and shape axionic plane are both \(\delta_{AB}/2\): \(\mathsf C(x_1,x_1)=y_1\), \(\mathsf C(x_1,x_A)=y_A\), and \(\mathsf C(x_A,x_B)=2\delta_{AB}y_1/3+\mathscr C_{ABC}y_C/4\). Their difference vanishes. A common phase rotation preserves a Kähler curvature tensor, proving (22) at every phase. Thus the inverse-metric curvature contribution cannot restore the \(0+0+2\to2\) scalar channel; velocity terms at this weight contain a derivative of a weight-zero mode and also vanish for constant leading zero modes. This statement is local and at the stated order.

Other fourth-order channels are not all protected. Already for \(n=2,\mathscr C=0,Q^2=2,c=1\), with coordinate vectors \(e_0=\partial_{x^2}\), \(e_1=\partial_{y^1}\),
\[
\nabla^4_{\rm sym}V(e_0,e_0,e_1,e_1)=\frac83\ne0.
\]
There are also nonzero \(\nabla^4_{\rm sym}V(E_2,E_0,E_1,E_1)\) components (zero_fourth_results.json). These are potential-tensor results; a complete gravitational normal-form coefficient requires the remaining metric and constraint contributions. Neither Theorem 3 nor (20) excludes every resonance with arbitrarily many zero-mode insertions.

**Literature correction for the zero modes.** The raw null-direction quartic in [Tripathy–Trivedi, hep-th/0511117, Appendix B](https://arxiv.org/abs/hep-th/0511117) is not the reduced coefficient (17). Massive exchange must be included. [Nampuri–Tripathy–Trivedi, arXiv:0705.4554](https://arxiv.org/abs/0705.4554) explicitly correct the earlier cubic-instability claim for D0–D4–D6 and obtain the two competing quartic terms for D0–D4. Equation (16) includes the exchange and agrees with that corrected structure at \(c=1\); no earlier claim of a necessarily positive raw quartic is used as a stability proof. The exact conversion and rendered-page evidence are in ZERO_MODES.md.

**Proposition 7 (an exact unaligned cubic counterexample).**

There is a regular, strictly stable, nonaligned non-BPS critical point of a real cubic with a genuine nonlinear \((1,2)\) resonance. Set
\[
D(y)=y_1^3-y_1(y_2^2+y_3^2)-\frac{\sqrt{66}}9y_2^3
+\frac{\sqrt{66}-9\sqrt2}{12}y_2y_3^2,
\]
and choose
\[
t_*=(i,0,0),\qquad
(q_0,q_1,q_2,q_3;p^0,p^1,p^2,p^3)
=\left(0,\frac{\sqrt{66}}8,1,0;\frac{3\sqrt2}8,0,0,0\right).
\]
In the real coordinate order \((x_1,x_2,x_3,y_1,y_2,y_3)\), direct differentiation gives
\[
D_*=1,\quad G_*=\operatorname{diag}(3/4,1/2,1/2,3/4,1/2,1/2),\quad
\partial V=0,\quad Q^2=\frac9{16},\quad
|Z|^2=\frac{3(7+\sqrt{33})}{128}>0.
\]
The exact Hessian eigenvalues are
\[
\left\{2,2,6,\frac{7-\sqrt{33}}3,h_-,h_+\right\},\qquad
h_\pm=\frac{15+\sqrt{33}\pm\sqrt{282+22\sqrt{33}}}{6}.
\]
All are strictly positive. For \(h_-\), positivity follows from
\((15+\sqrt{33})^2-(282+22\sqrt{33})=8(\sqrt{33}-3)>0\).
The other exponents are approximately \(0.0825431599570,0.317605722718,2.15998076728\); the \((1,2)\) resonance coexists with these modes.

Orthonormal bases for the exact resonance spaces are
\[
E_1=\operatorname{span}\left\{u_1=\frac2{\sqrt3}\partial_{y_1},\ u_2=\sqrt2\partial_{x_3}\right\},
\qquad E_2=\operatorname{span}\{w=\sqrt2\partial_{y_2}\}.
\]
The complete resonance matrix is
\[
\boxed{\quad
\langle w,\Gamma(u_i,u_j)\rangle_G=
\begin{pmatrix}0&0\\0&(9-\sqrt{33})/15\end{pmatrix}_{ij}.\quad}
\]
In particular its nonzero entry is approximately
\(0.2170291568974647560099592354520713787853\).
This is an exact algebraic value; the decimal is only a display.

The tensor and connection subtraction are individually nontrivial:
\[
V_{y_2x_3x_3}=\frac{9\sqrt2(9-\sqrt{33})}{64},\qquad
\sum\Gamma^l{}_{jk}V_{il}+\text{two permutations}
=-\frac{3\sqrt2(9-\sqrt{33})}{64},
\]
so
\[
(\nabla^3V)_{y_2x_3x_3}=\frac{3\sqrt2(9-\sqrt{33})}{16}.
\]
The mixed matrix entry vanishes by axion parity, and the radial slow square vanishes by exact differentiation. With \(C=e^Kd\), a nonsymmetry certificate is
\[
(\mathcal D_2C)_{222}=-\frac{9i}{4}\ne0.
\]
The metric is positive in an open neighborhood by continuity; \(y_2=y_3=0\) is not a volume or metric boundary in these coordinates. The positive-definite Hessian proves a strict local minimum. Alignment fails because \(D_2Z=e^{K/2}\ne0\), whereas \(L_2=0\).

**Construction.** Consider the more general canonical cubic
\[
D=y_1^3-y_1(y_2^2+y_3^2)+a y_2^3+c y_2y_3^2+\delta y_3^3
\]
at the same point, and impose
\[
D_aW=(r,1,0),\qquad
W=i\frac{3-4r^2}{6r},\qquad r\ne0.
\]
The dressed-charge critical equations reduce to
\[
a=\frac{8r^2-3}{9r},\quad
p^0=\frac{3+8r^2}{24r},\quad
q_1=\frac{3-8r^2}{8r},\quad q_2=1,
\]
with all remaining charges zero. Direct differentiation independently verifies criticality for every real \(c,\delta\). The two spectator eigenvalues and the relevant active dilaton eigenvalue are
\[
h_{x_3}=\frac{6-12cr}{3+8r^2},\qquad
h_{y_2}=\frac{2(63-312r^2+448r^4)}{(3+8r^2)^2},
\]
\[
h_{y_3}=\frac{2\{9-72r^2+72c^2r^2+64r^4-6cr(-3+8r^2)\}}{(3+8r^2)^2}.
\]
Imposing \(h_{x_3}=2\) gives \(c=-4r/3\); imposing \(h_{y_2}=6\) then gives
\[
64r^4-114r^2+9=0.
\]
The regular minimum uses
\[
r=\frac{\sqrt{57-9\sqrt{33}}}{8}
=\frac{9\sqrt2-\sqrt{66}}{16}.
\]
The larger positive root gives a negative Hessian eigenvalue and was rejected. The free \(\delta\) does not affect the Hessian or the reported resonance contraction; \(\delta=0\) was selected for the delivered example.

**Binary comparison.** Deleting the third modulus yields
\(D=y_1^3-y_1y_2^2-\sqrt{66}\,y_2^3/9\), the same nonzero charges, and spectrum \(\{2,6,h_-,h_+\}\). Here \(E_1\) is only the radial dilaton, and \((\nabla^3V)_{y_2y_1y_1}=0\) exactly. Thus the binary tuned example is protected, whereas the added exact slow axion in the ternary theory opens a nonzero channel. The fixed-charge reflection \(x\mapsto-x\) persists in both examples, but it does not prohibit two odd slow inputs and an even fast output.

**Verification.** `beyond_exact.wl` reconstructs the potential and covariant tensor by full symbolic differentiation using Wolfram Language. All five counterexample checks returned `True`. `beyond_counterexample.py` reconstructs the potential independently using exact third-order Taylor arithmetic over \(\mathbb Q(\sqrt2,\sqrt{33})\). It checks the full six-dimensional Hessian, gradient, characteristic polynomial, normalized eigenspaces, and all three independent resonance matrix entries. Its JSON contains 80-digit decimal displays, but all assertions are exact.

**Proposition 8 (general special geometry and its fifth jet).**

Define \(f_a=D_aZ\), \(\bar f^a=g^{a\bar b}\bar f_{\bar b}\), and use
\(\eta=-i\) and \(C_{abc}=-e^K\partial_a\partial_b\partial_c f(t)\), so that a real cubic \(f(t)=-D(t)\) has the required \(C=e^Kd\). Then
\[
\mathcal D_af_b=\eta C_{abc}\bar f^c,\qquad
\mathcal D_a\bar f^b=\delta_a^b\bar Z.
\]
At a critical point the independent complex components of the real symmetric third derivative are
\[
\boxed{
\mathcal T_{abc}=4\eta\bar Z^2C_{abc}
+6\eta\bar Z(\mathcal D_aC_{bcd})\bar f^d
+\eta(\mathcal D_a\mathcal D_bC_{cde})\bar f^d\bar f^e.
}
\]
The holomorphic indices are symmetric; equivalently one may symmetrize \(a,b,c\) explicitly. Write
\(\bar C_{\bar c}{}^{mr}=g^{m\bar p}g^{r\bar q}\bar C_{\bar c\bar p\bar q}\). The mixed component is
\[
\begin{aligned}
\mathcal T_{ab\bar c}={}&2\bar Z(g_{a\bar c}f_b+g_{b\bar c}f_a)
+2\eta C_{abd}\bar f^d\bar f_{\bar c}\\
&+2(\mathcal D_bC_{amn})\bar C_{\bar c}{}^{mr}\bar f^nf_r
+2\bar Z C_{abm}\bar C_{\bar c}{}^{mr}f_r\\
&+2\eta C_{amn}\bar C_{\bar c}{}^{mr}C_{brs}\bar f^n\bar f^s.
\end{aligned}
\]
The remaining components are conjugates. These follow by differentiating
\[
M_{ab}=4\eta\bar ZC_{abc}\bar f^c+\eta(\mathcal D_aC_{bcd})\bar f^c\bar f^d,
\]
\[
N_{a\bar b}=2g_{a\bar b}|Z|^2+2f_a\bar f_{\bar b}
+2C_{amn}\bar C_{\bar b}{}^{mr}\bar f^nf_r.
\]
Every term can contribute to a real eigenspace projection in a general model; only additional identities or symmetries remove them. In particular, the proposed dependence on only \(C,\mathcal DC,Z,DZ\) is insufficient. The holomorphic \(\mathcal D^2C\) term contains an independently adjustable fifth holomorphic derivative of the prepotential.

**Exact local demonstration.** Take
\[
F(X)=(X^0)^2 f(X^1/X^0),\qquad
f(t)=-t^3+\frac{i\beta}{120}(t-i)^5,\qquad \beta\in\mathbb R,
\]
with \(q_0=p^1=1\) and other charges zero. For every finite \(\beta\), \(t=i\) is exactly critical, with
\[
Q^2=2,\quad g=3/4,\quad \partial^2V=\operatorname{diag}(18,6),\quad H=\operatorname{diag}(6,2).
\]
Both the metric and its first derivatives at the point are unchanged. Moreover
\[
C=3/4,\quad \mathcal DC=0,\quad \mathcal D^2C=-i\beta/8,
\quad \mathcal T_{ttt}=\beta/4-3i/2,\quad \mathcal T_{tt\bar t}=3i/2.
\]
For \(w=(2/\sqrt3)\partial_x\) and \(u=(2/\sqrt3)\partial_y\),
\[
\boxed{\quad
\mathcal T_{xyy}=-\beta/2,\qquad
\langle w,\Gamma(u,u)\rangle_G=-\frac{\beta}{30\sqrt3}.
\quad}
\]
Hence the lower jets, criticality, and exact integer spectrum can all be kept fixed while the resonance tensor changes. This is a local analytic special-Kähler example, not an asserted compactification. Positive metric and a strict minimum hold locally. It also checks the normalization and sign of the general third-derivative formula.

**Proposition 9 (the imaginary-constant correction and its limits).**

For \(F=-D+i\epsilon(X^0)^2\), direct symplectic evaluation gives
\[
e^{-K}=8D-4\epsilon,\qquad W=q_0+q_at^a+p^aD_a(t)-p^0D(t)-2i\epsilon p^0.
\]
At the normalized radial point \(D=1,t=i\), use the phase-complete aligned charge parametrization with \(R=u^2+v^2>0\):
\[
(q_0,q_1;p^0,p^1)=\frac1{2R}
\left(v(3u^2+v^2),3u(v^2-u^2);u(u^2+3v^2),v(v^2-u^2)\right).
\]
Keep these charges fixed and include the first-order attractor displacement. Exact differentiation gives
\[
\boxed{
\frac{dh_s}{d\epsilon}=\frac{15(u^2-v^2)}{2R},\qquad
\frac{dh_f}{d\epsilon}=-\frac{15(3u^2+v^2)}{2R}<0.
}
\]
Thus \(dc_s/d\epsilon=5(u^2-v^2)/(2R)\), whereas
\(dc_f/d\epsilon=-3(3u^2+v^2)/(2R)\) never vanishes. The slow mode stays integer at first order when \(u^2=v^2\), but the fast mode does not. There is no first-order surviving \((1,2)\) channel on this continuation. For an arbitrary canonical aligned cubic, the radial submanifold is stationary in all shape directions and has this same one-modulus potential. Therefore the result applies to the radial continuation in every \(n\). If the original normalized volume is \(D_*\ne1\), replace the expansion variable by \(\epsilon/D_*\).

This is an aligned-continuation theorem, not a theorem excluding all corrected unaligned resonances.

**Bounded test at the nonaligned counterexample.** Hold the cubic of section 1 fixed, maintain \(q_2=1\), \(x=0,y_3=0\), and allow \(y_1,y_2,q_1,p^0\) to vary linearly in \(\epsilon\). Require the two nontrivial critical equations and the continued \(h_{x_3}=2,h_{y_2}=6\). The resulting exact first-order system is
\(A\delta+b=0\), with \(\operatorname{rank}A=3\) and augmented rank four. A left-null vector is
\[
\ell=\left(\frac{832}{27}+\frac{64\sqrt{33}}9,
\frac{56\sqrt{66}}{27},-11-3\sqrt{33},1\right),
\quad \ell A=0,\quad
\ell b=\frac{32+10\sqrt{33}}3\ne0.
\]
Consequently this specified parity-preserving continuation cannot retain that exact resonance to first order. `beyond_alpha_tuned.json` contains the complete matrix, forcing, elimination, and obstruction. This does not exclude other slow eigenbranches, charge patterns, nonzero axions, or corrected models.



**Mechanism, symmetry, and physical interpretation.** Theorem 3 is a special-geometry homogeneity identity. It uses the radial annihilation of \(\mathcal DC\), not covariant constancy of the entire cubic tensor, not an assumed hidden isometry, and not an assumed analytic fake-superpotential flow. In the D0–D4 phase, the simpler reflection proof is also available: \(x\mapsto-x\) preserves the metric and fixed-charge potential, \(E_1\) is dilatonic, and \(E_2\) is axionic.

More generally, if a target isometry fixes the critical point and preserves the fixed-charge potential, and acts as \(+1\) on \(E_1\) and \(-1\) on \(E_2\), tensor covariance gives \(\mathcal T(w,u,v)=-\mathcal T(w,u,v)=0\). A duality mapping both the charges and the point transports this result. The standard symmetric-space charge-orbit classification supplies such D0–D4 representatives for the regular non-BPS \(Z\ne0\) orbits of \(t^3,st^2,\mathrm{STU}\); see [Bellucci–Ferrara–Günaydin–Marrani, hep-th/0606209](https://arxiv.org/abs/hep-th/0606209). This explains their orbit-wide protection. The same parity does not forbid the ternary counterexample: its fast vector is even and the relevant two slow axions are both odd.

A separate, conditional analytic-flow criterion is valid. If analytic extremal solutions exist for an open set of independent \(E_1\) amplitudes \(A\), the resonant recursion requires \(\Gamma(A,A)=0\) on that open set. A quadratic polynomial vanishing on an open set vanishes identically; polarization gives \(\Gamma(u,v)=0\) for all slow vectors. Existence of a first-order rewriting alone does not establish this openness or analytic horizon behavior. No such flow-existence claim is needed for Theorem 3.

Applying the stipulated horizon/free-energy correspondence to the exact ternary example, let \(\gamma=(9-\sqrt{33})/15\) and take slow amplitude \(A=a_1u_1+a_2u_2\). Then
\[
\Gamma(A,A)=\gamma a_2^2w,\qquad
-\frac{4Q}{9}\|\Gamma(A,A)\|^2\vartheta^5\log\vartheta
=-\frac{(9-\sqrt{33})^2}{675}a_2^4\vartheta^5\log\vartheta,
\quad Q=\frac34.
\]
This is the specified channel contribution; the example also has two exponents below one. No complete asymptotically flat exterior, independently varied set of global sources, or total low-temperature expansion has been constructed here. Conversely, \(\Gamma=0\) on the aligned branch removes this channel, not all possible logarithms from marginal modes or higher resonances.

For a general prepotential in more than one modulus, the real target metric must be the realification of the Hermitian \(g_{a\bar b}\); it need not have the block-diagonal cubic form. The general complex tensor formula above uses that natural realification. The explicit fifth-jet example has one modulus, so \(G=g\oplus g\) holds exactly.

**Verification boundary and remaining questions.** The all-dimensional proofs, exact low-dimensional algebra, and source reading are separate evidence. The official Wolfram calculations and the independent Python calculations agree on every delivered zero/nonzero test. The ternary counterexample proves existence, not classification or a novelty priority claim. No universal enumeration of \(n\ge3\) branches, all-order classification of degenerate quartic zeros, full normal form with arbitrary zero-mode insertions, or exhaustive corrected-prepotential search is supplied. The earlier EMCS and STU+\(\alpha u^3\), \(Z=0\) classifications were not used or re-audited in this proof.

Source PDFs have embedded text; OCR was unnecessary. The 300-dpi renders of TT0511117 pages 28–29 and NTT07054554 pages 8–10 were visually inspected, with agreement between formula images and extraction. Exact paths and character counts are in zero_sources/inspection_manifest.json, and the convention conversion is in ZERO_MODES.md. These are source-evidence checks, not a claim that the entire papers were read.
