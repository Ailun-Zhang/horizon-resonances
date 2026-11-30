# T4: quartically lifted marginal direction

The leading classical coefficient is
\[
\boxed{\phi_h\sim[4\kappa\mathcal L]^{-1/2},\qquad
S(T)-\pi Q^2\sim\frac{\pi Q^2}{16\kappa\mathcal L^2},\qquad
C_Q(T)\sim\frac{\pi Q^2}{8\kappa\mathcal L^3},\quad
\mathcal L=\log(T_*/T).}
\]
Here \(G_4=1\), the marginal coordinate is orthonormal at the attractor, \(V/Q^2=1+\kappa\phi^4+o(\phi^4)\) along the reduced center direction, \(\kappa>0\), and the marginal source is held fixed and nonzero as \(T\to0\). The matching scale \(T_*\) depends on the exterior/source. At leading order any fixed positive reference scale gives the same coefficient. The statement is a classical matched asymptotic result, not a quantum low-temperature prediction or a global existence theorem for every quartic potential.

## Full second-order derivation and constraint

At extremality, write \(\ell=\log(Q/r)\), \(a=\log(R/Q)\), and \(v=V/Q^2\). The manuscript's full equations, for a canonical center coordinate, become
\[
\phi_{\ell\ell}-\phi_\ell=\frac12e^{-2a}v_\phi,
\qquad a_{\ell\ell}+a_\ell+a_\ell^2=-\phi_\ell^2,
\qquad v=e^{2a}\big[(1+a_\ell)^2+\phi_\ell^2\big].
\]
Massive fields are to be eliminated on the actual center branch; \(\kappa\) is the coefficient after that elimination. The controlled branch excludes the scalar homogeneous solution growing as \(e^\ell\). Balancing its remaining scalar equation gives
\[
\phi_\ell=-2\kappa\phi^3+o(\phi^3),\qquad
\phi=\frac{\operatorname{sgn}\phi_\infty}{\sqrt{4\kappa\ell}}[1+o(1)].
\]
The constraint then gives \(a+a_\ell=(\kappa/2)\phi^4+o(\phi^4)\). Its slow particular solution and the focusing equation agree:
\[
a=\frac\kappa2\phi^4+o(\phi^4),\quad
a_\ell=-4\kappa^2\phi^6+o(\phi^6),\quad
R-Q\sim\frac{Q}{32\kappa\ell^2}.
\]
An ordinary radius-slope contribution proportional to \(e^{-\ell}\) is subleading. Since \(s=-\log z=\ell+a\), the scalar law is unchanged when written in the manuscript's \(z=r/R\). The leading focusing check is \(a_\ell=-\phi_\ell^2\), with both sides equal to \(-4\kappa^2\phi^6\). Thus the area coefficient was obtained from the metric constraint, not by inserting a scalar running coupling into an unbackreacted throat.

For an even reduced potential \(v=1+\kappa\phi^4+v_6\phi^6+\cdots\), a further exact balance yields
\[
\phi_\ell=-2\kappa\phi^3+(12\kappa^2-3v_6)\phi^5+O(\phi^7),
\qquad
a=\frac\kappa2\phi^4+\frac{v_6+4\kappa^2}{2}\phi^6+O(\phi^8).
\]
Generically this produces \(O(\log\mathcal L/\mathcal L^3)\) corrections to the entropy. If a fifth-order potential term is allowed, the correction can instead start at \(O(\mathcal L^{-5/2})\). Neither changes the leading coefficient.

The extremal fields are continuous but not differentiable in the affine horizon coordinate:
\[
\phi_r\sim\frac{1}{4\sqrt\kappa\,r\ell^{3/2}},\qquad
R''/R\sim-\frac{1}{16\kappa r^2\ell^3}.
\]
This is a controlled finite-area endpoint with divergent transverse derivatives. The positive-Hessian stable-manifold theorem in the manuscript does not cover its zero mode.

## Thermal matching includes the metric slope

Use exactly the manuscript's compact variables \(D=u^2-k^2\), \(g=R/(\rho+M_0)\), and set \(t=u/k\). On the regular inner solution, let \(h=\phi_h\). At its leading nontrivial order,
\[
\partial_t[(t^2-1)\partial_t\phi]=2\kappa h^3,
\qquad
\phi(t)=h+2\kappa h^3\log\frac{t+1}{2}+O(h^5).
\]
Matching to the extremal running solution gives \(h^{-2}=4\kappa\log(1/k)+o(\log(1/k))\). Focusing yields
\[
g_{tt}=-\frac{4\kappa^2h^6}{(t+1)^2}+o(h^6),\quad
g_t(1)=2\kappa^2h^6+o(h^6)+O(k).
\]
The integration constant is fixed by matching to the exterior; the homogeneous radius slope contributes \(O(k)\). The exact horizon constraint therefore reads
\[
g_h^2=v(h)+2g_hg_t(1)
=1+\kappa h^4+O(h^5)+O(k).
\]
The metric slope affects the next order, not the \(h^4\) coefficient. Finally,
\[
\frac{R_h^2}{Q^2}=\frac{1+k}{1-k}g_h^2,\qquad
\vartheta=2\pi QT=\frac{k\sqrt{1-k^2}}{(1+k)^2g_h^2}.
\]
Consequently physical-temperature conversion changes \(\log(1/k)\) by only \(O(1/\log^2 k)\) at leading marginal order, and the boxed coefficient follows at fixed charges and fixed scalar sources.

The \(c\to0\) limit of a quadratic susceptibility is nonuniform: the quartic running resums powers of \(\kappa\phi_\infty^2\log(1/T)\). A precisely zero marginal source stays on the zero-field trajectory and has no inverse-log term.

## Exact full two-field exterior

Take a flat target metric and
\[
\frac WQ=w=1+\frac\kappa2\phi^4+\frac12\chi^2,
\qquad V=W^2+|\nabla W|^2.
\]
Then
\[
v=1+\kappa\phi^4+4\kappa^2\phi^6+\frac{\kappa^2}{4}\phi^8
+2\chi^2+\frac\kappa2\phi^4\chi^2+\frac14\chi^4.
\]
It is globally positive for \(\kappa>0\), with Hessian eigenvalues \(\{0,2\}\) in the convention \(\nabla^2V/(2Q^2)\), hence exponents \(\{0,1\}\). One Maxwell field with charge \(Q\) and kinetic coupling \(f=1/v>0\) realizes this potential. No four-dimensional scalar potential is introduced.

For nonzero boundary values \((p_0,c_0)=(\phi_\infty,\chi_\infty)\) with \(p_0>0\), the complete extremal scalar trajectory is explicitly given by
\[
\chi(\phi)=c_0\exp\!\left[\frac{p_0^{-2}-\phi^{-2}}{4\kappa}\right],
\qquad
s=\frac{\phi^{-2}-p_0^{-2}}{4\kappa}
+\frac{p_0^2-\phi^2}{8}+\frac{c_0^2-\chi^2}{4}.
\]
Its radius and affine coordinate are the exact quadrature
\[
\tau(s)=\frac1Q\int_0^s\frac{e^t}{w(\phi(t),\chi(t))}\,dt,
\qquad r=\tau^{-1},\qquad R=e^s/\tau.
\]
This covers the full exterior \(0<s<\infty\), has \(R/r\to1\) at infinity and \(R\to Q\) at the horizon, and satisfies all second-order equations and the constraint exactly. Its mass and scalar charges are \(M=Qw(p_0,c_0)\), \(\Sigma_\phi=-2Q\kappa p_0^3\), \(\Sigma_\chi=-Qc_0\). The massive field is nonzero throughout the exterior. Here \(v_6=4\kappa^2\), so the \(\phi^5\) center-flow term vanishes. Matching also predicts
\[
\frac1{4\kappa\phi_h^2}-\log(1/k)\longrightarrow
\frac{p_0^{-2}}{4\kappa}-\frac{p_0^2}{8}-\frac{c_0^2}{4}-\log2.
\]

## Numerical and exact verification

`marginal_numerics.py` uses the complete two-scalar equations and complete \(V\), not a truncated throat. In \(x=\log(u/k)\), it solves
\[
(1-e^{-2x})\phi_{xx}+(1+e^{-2x})\phi_x=\frac{\nabla v}{2g^2},
\quad g_{xx}-g_x=-g|\phi_x|^2.
\]
Horizon regularity and the metric constraint are imposed using a second-order endpoint extrapolation; \(g=1\), \(\phi=p_0\), \(\chi=c_0\) are fixed at \(u=1\). The constraint is checked over 10,001 points independently of the BVP collocation mesh.

For \(Q=\kappa=1\), \((p_0,c_0)=(0.5,0.15)\), \(M_{\rm ext}=1.0425\):

| \(L=-\log k\) | \(S/\pi-1\) | \(16(S/\pi-1)\log^2(1/\vartheta)\) | \(\sqrt{4\log(1/\vartheta)}\,\phi_h\) |
|---:|---:|---:|---:|
| 40 | \(4.04610810\times10^{-5}\) | 1.03580577 | 0.99590354 |
| 80 | \(9.94187819\times10^{-6}\) | 1.01804858 | 0.99812693 |
| 160 | \(2.46355372\times10^{-6}\) | 1.00907164 | 0.99910924 |
| 320 | \(6.13127962\times10^{-7}\) | 1.00454886 | 0.99956631 |

Both normalized ratios tend to one. The refined solves use tolerance \(2\times10^{-10}\) and horizon cutoff \(x_\epsilon=2\times10^{-5}\), versus baseline \(2\times10^{-9}\) and \(10^{-6}\). At \(L=40,160,320\), relative entropy shifts are at most \(7.3\times10^{-10}\); maximum absolute metric-constraint residual is \(3.1\times10^{-13}\); boundary residuals are below \(8.4\times10^{-17}\). The formal temperatures down to \(\vartheta\sim10^{-139}\) are a classical numerical asymptotic device and do not establish a quantum-valid regime. Tiny massive-field horizon values were not certified to a high relative precision; their contribution to the area is negligible, while the nonzero outer source and full exterior profile are imposed explicitly.

The additional matching constant tends numerically to \(0.2699778194\): values at \(L=80,160,320\) are \(0.300546,0.285428,0.277745\), with the expected vanishing corrections.

Wolfram Language ran `TestReport["marginal_checks.wlt"]`: **12 tests succeeded, 0 failed**, including mass normalization, full scalar/metric equations and energy constraint, center balances, exact implicit trajectory, thermal inner solution, metric-slope integral, and entropy coefficient. A dedicated `TestReport` wrapper returned `WriteString::strml`; the same suite passed in a direct evaluation. Initial exploratory index-evaluation mistakes were corrected before the suite was assembled; the passing suite is the reproducible evidence. No independent global existence or uniqueness theorem for arbitrary center manifolds is claimed.

Artifacts: `marginal_checks.wlt`, `marginal_wolfram_results.json`, `marginal_numerics.py`, `marginal_numerics.json`. Rebuild numerics with `python marginal_numerics.py`. All files are confined to this folder.
