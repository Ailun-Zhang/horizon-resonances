# Horizon-resonance thermodynamics: normalized infrared interpretation

3 November 2026. Conventions: \(G_4=1\), \(Q>0\), \(\vartheta=2\pi QT\), fixed Gauss charges and asymptotic time normalization. **The manuscript's \(4/9\) and integer \((m,2m)\) fast-channel coefficients are verified exactly.** The linear formula needs a half-integer exception. A canonically normalized quartic-lifted marginal direction gives \(S-S_0\sim\pi Q^2/[16\kappa\log^2(T_*/T)]\), supported by a complete two-field exterior and thermal numerical solutions.

## Infrared interpretation: dictionary and OPE

The RN static operator is exactly \(L_c=\partial_u[(u^2-k^2)\partial_u]-c(c+1)\), hence \(\Delta=c+1\). This equality throughout the compact exterior concerns the static equation; the full exterior dynamics is not \(\mathrm{AdS}_2\). The following is its classical throat generating functional, without assuming a microscopic CFT construction. Put \(N=Q^2\), use an orthonormal target normal frame, and take the Euclidean unit-radius throat metric \(\hat g\). The fixed-charge spherical reduction gives

\[
I_E=\frac N2\int\!\sqrt{\hat g}\,
\big[(\partial x)^2+(\partial y)^2+2x^2+6y^2
+10\Gamma_{iab}y^ix^ax^b\big]+\cdots,
\qquad \Gamma_{iab}=\frac{V_{;iab}}{20Q^2}.
\]

Fix \(Z[\alpha]=\langle\exp(+\int d\tau\,\alpha O)\rangle=e^{-I_{\rm ren}}\) and standard quantization; correlator times below are dimensionless throat times:

\[
\phi_\Delta=\alpha_\Delta u^{\Delta-1}+\beta_\Delta u^{-\Delta}+\cdots,
\quad K_\Delta=b_\Delta\left[\frac{\eta}{\eta^2+(\tau-t)^2}\right]^\Delta,
\quad b_\Delta=\frac{\Gamma_E(\Delta)}{\sqrt\pi\Gamma_E(\Delta-\tfrac12)},\quad \eta=u^{-1}.
\]

The throat source is \(g_\Delta=\alpha_\Delta\), and \(\langle O_\Delta\rangle=N(2\Delta-1)\beta_\Delta+\text{local terms}\). With \(\langle O_\Delta(t)O_\Delta(0)\rangle=\mathcal K_\Delta/|t|^{2\Delta}\), the corrected normalization is \(\mathcal K_\Delta=N(2\Delta-1)b_\Delta\). The normalized cubic contact integral gives \(\mathcal D_{223}=4/(3\pi)\); independently, its unnormalized integral at \(0,1,\infty\) is \(\pi^2/8\). The differentiated vertex is \(10N\Gamma_{iab}\), so \(C^{(3)}_{abi}=-10N\Gamma_{iab}\mathcal D_{223}\). These are the standard conventions of [Freedman et al., Sec. 2 and Appendix](https://arxiv.org/html/hep-th/9804058).

\[
\mathcal K_2=\frac{6N}{\pi},\qquad \mathcal K_3=\frac{40N}{3\pi},\qquad
\langle O_{2a}(t_1)O_{2b}(t_2)O_{3i}(t_3)\rangle
=\frac{C^{(3)}_{abi}}{|t_{12}|\,|t_{13}|^3|t_{23}|^3},
\]
\[
\boxed{C^{(3)}_{abi}=-\frac{40N}{3\pi}\Gamma_{iab},\qquad
\mathcal C_{ab}{}^i=\frac{C^{(3)}_{abi}}{\mathcal K_3}=-\Gamma^i{}_{ab},\qquad
\widehat C_{abi}=-\frac{\sqrt{10\pi/3}}{3\sqrt N}\Gamma_{iab}.}
\]

Here \(O_{2a}(t)O_{2b}(0)\supset\mathcal C_{ab}{}^i|t|^{-1}O_{3i}(0)\), and hats denote unit two-point normalization. Thus a symbol \(C_{223}\) must specify which of these three coefficients it means. The sign follows from the explicitly chosen plus-source convention.

At \(\Delta_3=2\Delta_2-1\), the \(1/2!\) in conformal perturbation theory cancels the two sides of \(\int_{a<|t|<\ell}dt/|t|=2\log(\ell/a)\). With energy scale \(\mu=\ell^{-1}\), sources with canonical scaling factored out obey

\[
\boxed{\mu\partial_\mu g_3^i=-\mathcal C_{ab}{}^i g_2^ag_2^b
=\Gamma^i{}_{ab}g_2^ag_2^b,\qquad
g_2=A,\quad g_3(z)=B+\Gamma(A,A)\log z.}
\]

Here \(\mu/\mu_0=z\); at extremality \(L_2|_{k=0}[z^2\log z]=5z^2\). Dimensionless couplings \(\lambda_\Delta=\mu^{\Delta-1}g_\Delta\) instead satisfy \(\beta_{\lambda_2}=\lambda_2\), \(\beta_{\lambda_3}=2\lambda_3+\Gamma(\lambda_2,\lambda_2)\). Physical time \(t=Q\tau\) gives \(g_\Delta^{(t)}=Q^{\Delta-1}\alpha_\Delta\). Exterior matching determines \(A(\xi),B(\xi)\); a local quadratic change of \(Y\) shifts \(B\), preserving the resonant coefficient.

<!-- PAGEBREAK -->

## Infrared interpretation: response and resonant exchange

The horizon-regular homogeneous solution is \(P_c(u/k)\). Its large-\(u/k\) source/response ratio is

\[
\frac\beta\alpha=\mathcal R(c)k^{2c+1},\qquad
\mathcal R(c)=\frac{\Gamma_E(-c-\tfrac12)\Gamma_E(c+1)}
{2^{2c+1}\Gamma_E(-c)\Gamma_E(c+\tfrac12)}
=\tan(\pi c)\frac{\Gamma_E(c+1)^2}
{2^{2c+1}\Gamma_E(c+\tfrac12)\Gamma_E(c+\tfrac32)}.
\]

This agrees, including normalization and the radial-coordinate conversion, with [Berenstein–Mancilla, Eq. (26)](https://arxiv.org/html/2211.05144). The integrated thermal CFT two-point function gives the same factor; compare [Maldacena–Stanford–Yang, Appendix D](https://arxiv.org/html/1606.01857). In our normalization the identity is

\[
b_{c+1}\,2^{-2c-1}\sqrt\pi\,
\frac{\Gamma_E(-c-\tfrac12)}{\Gamma_E(-c)}=\mathcal R(c).
\]

Since \(\tau=t/Q\), \(F=F_\tau/Q\): the action prefactor \(N=Q^2\) becomes \(Q\). For integer \(n\ge0\), reflection and duplication imply

\[
\mathcal R(n)=0,\qquad
\mathcal R'(n)=\frac{4^n}{(2n+1)\binom{2n}{n}^{\!2}}.
\]

To derive the quartic coefficient from IR data, set \(n=2m\), \(m\in\mathbb Z_{>0}\), \(\nu=n+\delta\), \(P=\Gamma_m(a,a)\), and \(d_\nu=n(n+1)-\nu(\nu+1)\). The resonant forcing is \((2n+1)P\) times the square of the normalized slow profile. Its highest monic Legendre component has unit coefficient at leading small \(k\). Consequently the induced homogeneous amplitude has magnitude \((2n+1)P/d_\nu\), and its noninteger response contributes

\[
C_\nu k^{2\nu+1},\quad
C_\nu=-\frac Q2(2\nu+1)\mathcal R(\nu)
\frac{(2n+1)^2\|P\|^2}{d_\nu^2},\qquad
r\equiv\mathop{\rm Res}_{\delta=0}C_\nu
=-\frac Q2(2n+1)\mathcal R'(n)\|P\|^2.
\]

At fixed \(k>0\), the regular Dirichlet inverse is nonsingular for positive mass. Therefore the complete forced solution supplies the opposite pole in its analytic \(k^{2n+1}\) term. This analytic contribution cannot be discarded before taking the limit:

\[
\frac r\delta k^{2n+1}(k^{2\delta}-1)\longrightarrow
2r k^{2n+1}\log k,
\qquad
\boxed{F_{4,\mathrm{fast}}\supset
-Q\left[\frac{4^m}{\binom{4m}{2m}}\right]^2
\|\Gamma_m(a,a)\|^2\vartheta^{4m+1}\log\vartheta.}
\]

For \(m=1\), \(\mathcal R'(2)=4/45\), and manuscript Appendix G.1 gives the exact residues \(r=-2Q\gamma^2/9\), \(r_{\rm analytic}=+2Q\gamma^2/9\). Their doubled residue is \(-4Q\gamma^2/9\). The general prefactor is \(\kappa_m=[4^m/\binom{4m}{2m}]^2\), with \(\kappa_2=64/1225\). This is a **positive-integer, fast-channel, source-quartic identity**; other channels can contribute for \(m\ge2\). The complete \((1,2)\) theorem replacing \(a\) by \(A(\xi)\) still requires the manuscript's nonlinear matching argument.

For a fixed generic noninteger \(c>0\), excluding half-integers, the quadratic-source terms are

\[
\boxed{F_{\rm IR}=-\frac Q2(2c+1)\mathcal R(c)|A_c|^2\vartheta^{2c+1},\qquad
S_{\rm IR}=\pi Q^2(2c+1)^2\mathcal R(c)|A_c|^2\vartheta^{2c}.}
\]

These terms supplement analytic thermal contributions. At this source order \(A_c=\xi_c\). The square in the entropy prefactor is essential. The fixed-temperature and half-integer details follow below.

<!-- PAGEBREAK -->

## Appendix: ensemble conversion, exceptional dimensions, and marginal flow

Write \(\phi=\epsilon h_c+O(\epsilon^2)\), \(h_c=P_c(u/k)/P_c(1/k)\), \(g=1+\epsilon^2g_2+\cdots\). Fixed-charge scalar work gives the exact quadratic coefficient

\[
F_2(T_0(k))=\frac{B_0}{2}h_c'(1),\quad B_0=Q\sqrt{1-k^2},\qquad
h_c'(1)=c+\text{analytic in }k^2-(2c+1)\mathcal R(c)k^{2c+1}+\cdots.
\]

Backreaction is included by stationarity at fixed \(T\): its order-\(\epsilon^2\) fields do not add an independent term to this scalar-work result. A direct area check retains both focusing and the constraint:

\[
g_2''=-h_c'^2,\quad g_2(1)=0,\quad
g_2'(1)=\tfrac12[(1-k^2)h_c'(1)^2-c(c+1)],
\]
\[
\vartheta=\vartheta_0(k)/g_h^2,\quad
\vartheta_0=\frac{k\sqrt{1-k^2}}{(1+k)^2},\quad
\delta k\big|_T=2\frac{\vartheta_0}{\vartheta_0'}g_2(k)\epsilon^2,
\quad S_2\big|_T=\frac{2S_{\rm RN}g_2(k)}{1-2k},\quad
S_{\rm RN}=\pi Q^2\frac{1+k}{1-k}.
\]

Thus \(k=\vartheta+O(\vartheta^2)\) at zero source preserves the leading nonanalytic coefficient. Substituting a fixed-\(k\) area variation directly into a fixed-\(T\) result would be incorrect. For the quartic integer exchange, the lower metric/contact terms and the quadratic temperature shift are analytic and do not change its leading logarithm.

| \(c\) interval | \((0,\tfrac12)\) | \((\tfrac12,1)\) | \((1,\tfrac32)\) | \((\tfrac32,2)\) | \((2,\tfrac52)\) | \((\tfrac52,3)\) |
|---|---|---|---|---|---|---|
| \(\operatorname{sgn}\mathcal R(c)\) | \(+\) | \(-\) | \(+\) | \(-\) | \(+\) | \(-\) |

There are simple zeros at \(c=1,2\) and simple poles at the three half-integers. Pole cancellation with the analytic branch yields

\[
F_{\log}=Q|A_c|^2a_c\vartheta^{2c+1}\log\vartheta,\qquad
(a_{1/2},a_{3/2},a_{5/2})=\left(\tfrac18,\tfrac9{128},\tfrac{225}{8192}\right).
\]

Only the accompanying analytic power depends on the log scale. The sign table describes an isolated correction, not total entropy or stability. As \(c\to0^+\), \(\mathcal R(c)=c+(\log4-2)c^2+O(c^3)\), so \(S_{\rm IR}=\pi Q^2|A_c|^2[c+O(c^2)]\vartheta^{2c}\). Keep the exponential unexpanded if \(c|\log\vartheta|\) is appreciable. Simply setting \(c=0\) does not recover a nonlinear marginal flow.

For that flow, let \(\phi\) be the canonical marginal coordinate, \(v=V/Q^2=1+\kappa\phi^4+\cdots\), \(\kappa>0\), on the center branch. At extremality use \(\sigma=\log(Q/r)\), \(a=\log(R/Q)\); the full second-order equations and constraint reduce, to the displayed marginal orders, to

\[
\phi_{\sigma\sigma}-\phi_\sigma=\tfrac12 e^{-2a}v_\phi,\qquad
a_{\sigma\sigma}+a_\sigma+a_\sigma^2=-\phi_\sigma^2,\qquad
v=e^{2a}[(1+a_\sigma)^2+\phi_\sigma^2].
\]

The controlled branch, excluding the growing homogeneous solution, has \(\phi_\sigma=-2\kappa\phi^3+\cdots\) and \(a=\kappa\phi^4/2+\cdots\). The latter coefficient comes from the metric constraint, not a frozen-radius assumption. Since \(\log(1/z)=\sigma+a\),

\[
\phi\sim\pm[4\kappa\log(z_*/z)]^{-1/2},\qquad
R^2/Q^2-1\sim\kappa\phi^4.
\]

The exactly zero marginal source is a separate branch. Nonzero sources reach this asymptotic only after a source-dependent crossover.

<!-- PAGEBREAK -->

## Appendix: finite temperature, full exterior, and verification

With \(t_r=\rho/b_{\rm ne}\), regular inner matching gives

\[
\phi(t_r)=\phi_h+2\kappa\phi_h^3\log\frac{t_r+1}{2}+\cdots,\qquad
\frac{b_{\rm ne}R'_h}{R_h}=2\kappa^2\phi_h^6+o(\phi_h^6)+O(b_{\rm ne}/Q).
\]

The slope follows by integrating the focusing equation: \(\int_1^\infty4\kappa^2\phi_h^6/(t_r+1)^2\,dt_r=2\kappa^2\phi_h^6\). Hence the horizon constraint \(V_h=R_h^2-2b_{\rm ne}R_hR'_h\) gives \(R_h^2/Q^2=1+\kappa\phi_h^4+o(\phi_h^4)\), while matching fixes \(\phi_h^2\sim[4\kappa L]^{-1}\), \(L=\log(T_*/T)\). Therefore

\[
\boxed{S_0=\pi Q^2,\qquad S-S_0\sim\frac{\pi Q^2}{16\kappa L^2},\qquad
C_Q=T\partial_T S\sim\frac{\pi Q^2}{8\kappa L^3}.}
\]

\(T_*\) is an exterior matching scale; the leading coefficient is universal under the stated canonical normalization. Generic odd fifth-order terms can give \(L^{-5/2}\) corrections; for an even potential the first logarithmically enhanced correction can be \(O(\log L/L^3)\). An analytic \(O(T)\) entropy term is subleading. These are classical asymptotics; a quantum crossover scale is not fixed by the radial equations.

An explicit complete toy has flat target metric and

\[
w=W/Q=1+\frac\kappa2\phi^4+\frac12\chi^2,\qquad
V=Q^2\big[w^2+4\kappa^2\phi^6+\chi^2\big],\qquad
\frac{\nabla^2V(0)}{2Q^2}=\operatorname{diag}(0,2).
\]

It is realized by one electric charge \(q=Q\) and positive gauge coupling \(f=1/v\). Both fields can be nonzero. For boundary values \((\phi_\infty,\chi_\infty)=(p_0,c_0)\), the exact extremal exterior is specified by

\[
\chi(\phi)=c_0\exp\!\left[\frac{p_0^{-2}-\phi^{-2}}{4\kappa}\right],\qquad
s\equiv-\log z=\frac{\phi^{-2}-p_0^{-2}}{4\kappa}
+\frac{p_0^2-\phi^2}{8}+\frac{c_0^2-\chi^2}{4},
\]
\[
H(s)=\frac1Q\int_0^s\frac{e^t}{w(\phi(t),\chi(t))}\,dt,\qquad
r=H^{-1},\quad R=e^s/H.
\]

At \(s=0\) this is asymptotically flat with normalized time; as \(s\to\infty\), \(R\to Q\). The full scalar equations, metric equation and energy constraint hold exactly. For the thermal check, \(Q=\kappa=1\) and both sources were held fixed at \((0.5,0.15)\). The full compact equations were solved to \(u=1\), including the horizon constraint and \(g(1)=1\), with no potential truncation.

| \(-\log k\) | 40 | 80 | 160 | 320 |
|---|---|---|---|---|
| \(16(S/\pi-1)\log^2(1/\vartheta)\) | 1.03580577 | 1.01804858 | 1.00907164 | 1.00454886 |

The ratio tends to the predicted value \(1\) without fitting a scale. Tightening BVP tolerance from \(2\times10^{-9}\) to \(2\times10^{-10}\) and changing the horizon cutoff from \(10^{-6}\) to \(2\times10^{-5}\) changed the scalar entropy excess by at most \(7.3\times10^{-10}\) relatively; the refined maximum constraint residual was \(3.1\times10^{-13}\). This validates this exterior family, not a general global existence theorem.

**Verification and reproducibility.** Wolfram Language: 21/21 exact kernel, residue, normalization and ensemble tests in [verification.wlt](verification.wlt); 12/12 marginal tests in [marginal_checks.wlt](marginal_checks.wlt); independent Witten integral in [dictionary_checks.wl](dictionary_checks.wl). Essential commands are FullSimplify, Series, Residue, and TestReport; compact outputs are in [wolfram_verification.md](wolfram_verification.md), [dictionary_checks.json](dictionary_checks.json), and [marginal_wolfram_results.json](marginal_wolfram_results.json). At 60-digit precision, [linear_check.py](linear_check.py) compares the full metric/area entropy with the derivative of scalar-work free energy for \(c=0.2,0.7,1.2,1.8,2.7\), \(k=0.03\): maximum relative discrepancy \(<2\times10^{-59}\). [marginal_numerics.py](marginal_numerics.py) reproduces the exterior and thermal data in [marginal_numerics.json](marginal_numerics.json). Source inputs were the earlier infrared working note and manuscript Sections II–III, Appendices C/F. Original files were unchanged. All equations above are LaTeX-ready.
