# T1: exact throat dictionary and resonant beta function

Read directly: the earlier infrared working note and the manuscript source, equations `eq:action`, `eq:Gammaintro`, `eq:normal`, `eq:amplitudes`, `eq:compactfull`. This note concerns classical tree-level throat data, in target normal coordinates and an orthonormal eigenframe. No microscopic CFT construction is assumed.

## Normalizations and Witten integral

Write the Euclidean unit-radius AdS2 metric as \(d\hat s^2=(d\eta^2+d\tau^2)/\eta^2\), with \(\eta=1/u\), \(t=Q\tau\), and \(N=Q^2/G_4\) (the manuscript sets \(G_4=1\)). Spherical reduction of its kinetic term gives \(N/2\int\sqrt{\hat g}\,(\partial\phi)^2\). Fixed-charge reduction and the covariant definition of \(\Gamma\) give, in the \(223\) channel,

\[
I_E=\frac N2\int\sqrt{\hat g}\left[(\partial x^a)^2+(\partial y^i)^2+2x^ax^a+6y^iy^i+10\Gamma_{iab}y^ix^ax^b\right]+\cdots.
\]

Thus \(L_2y^i=5\Gamma^i{}_{ab}x^ax^b\), and differentiating the cubic action twice in \(x\) and once in \(y\) gives the vertex \(10N\Gamma_{iab}\). Target-metric first derivatives vanish in normal coordinates; metric perturbations begin quadratically, so they do not add a scalar cubic vertex at this fixed point.

Fix the source convention
\[
Z[\alpha]=\left\langle\exp\int d\tau\,\alpha_\Delta\mathcal O_\Delta\right\rangle=e^{-I_{E,\mathrm{ren}}[\alpha]},\qquad
\phi=\alpha_\Delta u^{\Delta-1}+\beta_\Delta u^{-\Delta}+\cdots.
\]

For standard quantization use
\[
K_\Delta(\eta,\tau;t)=b_\Delta\left[\frac{\eta}{\eta^2+(\tau-t)^2}\right]^\Delta,
\quad b_\Delta=\frac{\Gamma_{\!E}(\Delta)}{\sqrt\pi\,\Gamma_{\!E}(\Delta-\tfrac12)},
\quad\langle\mathcal O_\Delta(t)\mathcal O_\Delta(0)\rangle=\frac{\mathcal K_\Delta}{|t|^{2\Delta}},\quad
\mathcal K_\Delta=N(2\Delta-1)b_\Delta.
\]

The correctly renormalized two-point normalization is essential: use \(2\Delta-1\), not \(\Delta\). The standard three-point integral is
\[
\int\sqrt{\hat g}\,K_{d_1}K_{d_2}K_{d_3}
=\frac{\mathcal D_{123}}
{|t_{12}|^{d_1+d_2-d_3}|t_{13}|^{d_1+d_3-d_2}|t_{23}|^{d_2+d_3-d_1}},
\]
\[
\mathcal D_{123}=\frac{\sqrt\pi\,b_{d_1}b_{d_2}b_{d_3}}2
\frac{\Gamma_{\!E}((d_1+d_2+d_3-1)/2)
\prod_{i=1}^3\Gamma_{\!E}((d_1+d_2+d_3-2d_i)/2)}
{\Gamma_{\!E}(d_1)\Gamma_{\!E}(d_2)\Gamma_{\!E}(d_3)}.
\]

The propagator, cubic integral and corrected two-point normalization can be checked in [Freedman--Mathur--Matusis--Rastelli, hep-th/9804058, Sec. 2 and Appendix, especially (10), (23), (87)](https://arxiv.org/html/hep-th/9804058). The particular \(223\) integral is also independently evaluated here: place points at \(0,1,\infty\). After stripping \(b_2^2b_3\), it is
\[
\int_0^\infty d\eta\int_{-\infty}^{\infty}d\tau\,
\frac{\eta^5}{(\eta^2+\tau^2)^2[\eta^2+(\tau-1)^2]^2}=\frac{\pi^2}{8}.
\]
Feynman parametrization gives \(6\int_0^1dq\,q(1-q)\); the \(\tau\) integral is \(5\pi/[16(\eta^2+q(1-q))^{7/2}]\), and the \(\eta\) integral is \(8/[15\sqrt{q(1-q)}]\). Their product gives \(\pi\int_0^1\sqrt{q(1-q)}dq=\pi^2/8\). All these integrals converge for separated external points.

Exact evaluation yields
\[
\mathcal K_2=\frac{6N}{\pi},\qquad\mathcal K_3=\frac{40N}{3\pi},\qquad\mathcal D_{223}=\frac4{3\pi}.
\]
Consequently, distinguishing the three meanings often denoted \(C_{223}\),
\[
\boxed{C^{\mathrm{three\ point}}_{abi}=-\frac{40N}{3\pi}\Gamma_{iab},\qquad
\mathcal C_{ab}{}^i\equiv\frac{C^{\mathrm{three\ point}}_{abi}}{\mathcal K_3}=-\Gamma^i{}_{ab},\qquad
\widehat C_{abi}=-\frac1{3\sqrt N}\sqrt{\frac{10\pi}{3}}\,\Gamma_{iab}.}
\]
Here \(\mathcal O_{2a}(t)\mathcal O_{2b}(0)\supset\mathcal C_{ab}{}^i|t|^{-1}\mathcal O_{3i}(0)\), and \(\widehat{\mathcal O}_\Delta=\mathcal O_\Delta/\sqrt{\mathcal K_\Delta}\) has unit two-point function. The minus sign comes from \(\log Z=-I_E\); reversing the operator/source convention reverses the corresponding odd-point coefficient.

## RG matching, including signs and factors of two

The resonant condition is \(\Delta_3=2\Delta_2-1\). The second-order source expansion contains
\[
\frac12g_2^ag_2^b\int dt\,\mathcal O_{3i}(t)\mathcal C_{ab}{}^i
\int_{a<|r|<\ell}\frac{dr}{|r|}
=\mathcal C_{ab}{}^i g_2^ag_2^b\log(\ell/a)\int dt\,\mathcal O_{3i}(t).
\]
The \(1/2!\) cancels the two sides of the coincident-point integral. With energy scale \(\mu=1/\ell\), and the plus-source convention above,
\[
\boxed{\mu\frac{d g_3^i}{d\mu}=-\mathcal C_{ab}{}^i g_2^ag_2^b
=\Gamma^i{}_{ab}g_2^ag_2^b.}
\]
The \(g_\Delta\) here are dimensionful sources with canonical scaling factored out. In dimensionless throat units, \(g_2=A\) and
\[
g_3(z)=B+\Gamma(A,A)\log z,\qquad \mu/\mu_0=z,
\]
exactly matches \(Y=z^2g_3(z)\), since \(L_2(z^2\log z)=5z^2\). If instead \(\lambda_2=\mu g_2\) and \(\lambda_3=\mu^2g_3\) are dimensionless running couplings, their beta functions include canonical terms: \(\beta_{\lambda_2}=\lambda_2\), \(\beta_{\lambda_3}=2\lambda_3+\Gamma(\lambda_2,\lambda_2)\).

In physical time, \(\mathcal O^{(t)}_\Delta=Q^{-\Delta}\mathcal O^{(\tau)}_\Delta\), so
\[
g^{(t)}_\Delta=Q^{\Delta-1}\alpha_\Delta,\qquad
g_2^{(t)}=QA,\quad g_3^{(t)}=Q^2[B+\Gamma(A,A)\log(Q\mu)]
\]
up to the matching-scale constant absorbed into \(B\). For unit-normalized operators use \(\widehat g_\Delta=\sqrt{\mathcal K_\Delta}g_\Delta\), giving \(\beta_{\widehat g_3}=-\widehat C_{223}\widehat g_2^2\).

Local counterterms or the coordinate change \(Y\mapsto Y+aX^2\) shift \(B\) and contact/semilocal terms, but do not change the separated-point three-point coefficient or this leading resonant beta coefficient. Explicitly, \(\lambda_3\mapsto\lambda_3+a\lambda_2^2\) leaves the quadratic coefficient unchanged because \(2(\Delta_2-1)=\Delta_3-1\). No extra contact-term factor is required. This is a tree-level, leading resonant CFT statement; it is not a claim to derive a complete microscopic CFT or all its beta functions.

Finally, the compact-coordinate RN **static** operator equals the AdS2 black-hole operator exactly throughout \(k\le u\le1\); the full time-dependent four-dimensional exterior is not AdS2. The Witten coefficients above belong to the strict throat fixed point. Exterior matching selects \(A(\xi),B(\xi)\) and finite local terms.

## Verification

Wolfram Language verified all gamma products, the independent integral reductions, the unit-normalized factor, and \(L_2(z^2\log z)=5z^2\) exactly. Input is in `dictionary_checks.wl`; compact outputs are in `dictionary_checks.json`. Domains: real positive \(N,Q,a,\eta,z\), \(q\in(0,1)\), standard quantization \(\Delta>1/2\), distinct real boundary times. No PDF was needed: local manuscript TeX and primary-source arXiv HTML were read.
