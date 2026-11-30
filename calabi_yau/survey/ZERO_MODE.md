# Aligned zero modes, phase dependence, full exterior, and quantum displacement

**Status, 2026-11-03:** T3 completed analytically and numerically; a generic four-scalar bicubic extremal exterior and a local family of such exteriors have been constructed. T5's leading zero-mode correction is exact, and displaced corrected degree-18 minima have been found. The finite-radius numerical domain and failed attempts are identified below. This file supplements `REPORT.md`; it is not a novelty or publication claim.

## 1. Massive relaxation is essential

Use the specified conventions, \(D=\frac16 d_{abc}y^ay^by^c>0\), \(g_{ab}=\frac14(D_aD_b/D^2-D_{ab}/D)\), \(G=g\oplus g\). At the D0–D4 point \(x=0,y=p\) with charges \(q_0=D(p)>0,p^0=q_a=0\), \(V_*=2D(p)\), and the null direction is axionic: \(D_a u^a=0\), \(u^Tgu=1\). Define

\[
A_{ab}=D_{ab}(p),\quad B=u^TAu=-4D,\quad C_a=d_{abc}u^bu^c,
\quad T_a=C_a-\frac{B}{D}D_a.
\]

The imaginary Hessian is \(V_{yy}=8Dg\). Its relaxation begins at

\[
 y=p+v_2 f^2+\cdots,\qquad v_2=-\frac12(8Dg)^{-1}T.
\]

The potential on the resulting valley, equivalently the leading potential on the radial center manifold, is

\[
 V_{\rm eff}=V_*+\kappa f^4+\cdots,\qquad
 \kappa=\frac{B^2}{8D}-\frac18T^T(8Dg)^{-1}T
       =D-\frac{C^Tg^{-1}C}{64D}.
\]

The first term alone is the bare restriction to the Hessian kernel and always equals \(V_*\); it cannot establish nonlinear stability. All equations here are in a \(G\)-unit null coordinate \(f\).

For the two CY cubics the exact, massive-relaxed answer is

| Cubic | \(k_0=\kappa/V_*\), D0–D4 phase |
|---|---|
| Bicubic | \(\displaystyle \frac{9p_1^2p_2^2(p_1+p_2)^2}{4(p_1^2+p_1p_2+p_2^2)^3}>0\) |
| Degree 18 | \(\displaystyle -\frac{27p_1^2(3p_1^2+3p_1p_2+p_2^2)^2}{4p_2^3(3p_1+p_2)^3}<0\) |
| Symmetric \(st^2\) control | \(0\) |

Thus the degree-18 **D0–D4** aligned points are quartic saddles despite the Hessian spectrum \(\{0,2,2,6\}\). This statement does not extend to every aligned electric/magnetic phase.

At \(p=(1,1)\), the bicubic has \(V_*=6\), \(u=(\sqrt2,-\sqrt2)\), \(v_2=(-2/3,-2/3)\), and \(\kappa=2\). Degree 18 has \(V_*=7\), \(u=(5/\sqrt6,-8\sqrt{2/3})\), \(v_2=(-389/96,61/6)\), and \(\kappa=-9261/256\). SymPy derived the general charge-ratio expressions; official Wolfram independently expanded the full potential after massive relaxation, obtaining respectively \(6+2f^4+O(f^5)\), \(7-9261f^4/256+O(f^5)\), and a zero quartic for the control. The massive gradients vanish through order \(f^2\).

For other D0–D4 \(q_0\) at the same magnetic ratio, \(k_0\) is unchanged and \(V_*=2\sqrt{q_0D(p)}\); common charge multiplication rescales \(V_*\) and \(\kappa\) together.

## 2. Exact phase dependence and an open charge family

Let \(x,y\) be the desired critical point, \(a\ne0\), \(v\in\mathbb R\setminus\{-1,1\}\), and

\[
b=av,\quad e=a\frac{1+3v^2}{1-v^2},\quad c=a\frac{v(3+v^2)}{1-v^2}.
\]

Writing \(D(x)\) for the same homogeneous cubic evaluated on the axions, the exact aligned charges are

\[
p^0=c,\quad p=ay+cx,\quad
q=bD_a(y)-aD_{ab}(y)x^b-cD_a(x),
\]
\[
q_0=eD(y)-bD_a(y)x^a+\frac a2 x^aD_{ab}(y)x^b+cD(x).
\]

They give

\[
 V_*=2a^2D(y)\frac{(1+v^2)^3}{(1-v^2)^2},\qquad
 \boxed{\frac\kappa{V_*}=k_0(y)
 \left(\frac{1-v^2}{1+v^2}\right)^3}.
\]

The cubic along the null direction vanishes exactly. Hence bicubic aligned points are quartic minima for \(|v|<1\) and quartic saddles for \(|v|>1\); degree 18 has the opposite signs. In both cases there are open charge regions with quartic-stable aligned points.

**Exact proof:** At any physical point of a real binary cubic, a real linear coordinate choice and an overall positive normalization put the point at \(y=(1,0)\) and the polynomial at

\[
D=y_1^3-2y_1y_2^2+\beta y_2^3,
\quad g_*={\rm diag}(3/4,1).
\]

The \(G\)-unit null vector is

\[
u=(0,\cos\theta,0,-\sin\theta),\quad
\cos\theta=\frac{1-v^2}{1+v^2},\quad
\sin\theta=\frac{2v}{1+v^2}.
\]

Exact Wolfram differentiation of the full potential gives \(H u=0\), \(V_{uuu}=0\), and

\[
\frac\kappa{V_*}=\frac{32-27\beta^2}{96}\cos^3\theta.
\]

The independent exact characteristic-polynomial check in zero_mode/aligned_characteristic.wl gives \(\det(\ell I-H)=\ell(\ell-2)^2(\ell-6)\) for arbitrary real \(\beta,v\) in this physical normal form. Therefore the entire aligned exponent spectrum \((0,1,1,2)\), not only the zero eigenvalue, is exact.

The factor \(32-27\beta^2\) is the discriminant of the normalized binary cubic. The Schur-complement computation uses the invertible rank-one augmentation \(V_{ij}+(Gu)_i(Gu)_j\), not an arbitrary cutoff on a small numerical eigenvalue.

There is no charge-codimension obstruction caused by the Hessian zero. For this normalized form at \(a=1\), the exact charge-map determinant is

\[
 \det\frac{\partial(q_0,q_1,q_2,p^0,p^1,p^2)}
 {\partial(x_1,x_2,y_1,y_2,a,v)}
 =144\frac{(1+v^2)^7}{(1-v^2)^5}\ne0.
\]

The mixed criticality matrix \(\partial_Q\partial_\phi V\) instead has rank three at the checked points and is annihilated by the zero vector. Exact rational phase samples agree with the universal formula; independent 80-digit checks at \(v=\pm2\), \(y=(1,2)\) differ from it by at most \(6.1\times10^{-80}\). The previously discovered negative bicubic random-charge quartic at charge index 16 was independently reproduced: \(v=-6.1679833700582\), \(\kappa/V_*=-0.23055722656115\), with a zero cubic to the precision of its stored root.

A useful degree-18 stable aligned point is \(t=i(1,2)\), with integer charges

\[
(q_0,q_1,q_2,p^0,p^1,p^2)=(-169,150,42,-28,6,12).
\]

It has \(V_*=6500\), \(D=13/2\), exponents \((0,1,1,2)\), and \(\kappa/V_*=0.246402\). This is the \(v=2\) phase; the fractional-charge representative before multiplication by six has \(V_*=1625/9\).

## 3. D0–D6 is an exact-flat exception

For \(p^a=q_a=0\), \(x=0\), the full classical potential obeys

\[
V=\frac{q_0^2}{2D(y)}+\frac{(p^0)^2D(y)}2,
\qquad \partial_xV=0.
\]

Consequently every physical point on \(D(y)=|q_0/p^0|\) is an exact critical point with the same \(V_*=|q_0p^0|\). The shape modulus is exactly flat, even for a non-symmetric cubic. Official Wolfram verified this identity and the spectrum \((0,2,2,6)\) for arbitrary normalized-cubic parameter \(\beta\). This is an exception to the quartic-lifting mechanism, not a proof that every possible D0–D6 exterior is smooth.

The finite-charge D0–D6 limit of the aligned parametrization is \(v\to\pm1\) with \(a\propto1-v^2\), so that \(a,b\to0\) while \(e,c\) remain finite. Taking \(v\to\infty\) at fixed \(a\) is a different limit.

## 4. Full radial derivation and generic exterior

Set \(a(r)^2b(r)^2=r^2\), \(s=-\log(r/Q)\), \(Q^2=V_*\), and dots for \(d/ds\). The **full second-order** equations and radial constraint are

\[
D_s\dot\phi-\dot\phi=\frac{G^{-1}\nabla V}{2b^2},\qquad
\ddot b+\dot b=-b\,G(\dot\phi,\dot\phi),
\]
\[
\left(1+\frac{\dot b}{b}\right)^2+
G(\dot\phi,\dot\phi)=\frac{V}{b^2}.
\]

Massive relaxation begins at \(O(f^2)\), its velocities at \(O(f^4)\), and \(b/Q-1=O(f^4)\). Therefore for \(\kappa>0\), without assuming a first-order fake-superpotential flow,

\[
\ddot f-\dot f=\frac{2\kappa}{Q^2}f^3+\cdots,
\quad \dot f=-2k f^3+\cdots,
\quad f\sim(4ks)^{-1/2},\quad k=\kappa/Q^2.
\]

The omitted homogeneous solution \(e^s\) is excluded by horizon convergence. In the bicubic parity-symmetric sector the next drift is \(O(f^5)\). Direct differentiation gives

\[
\boxed{\frac{b''}{b}\sim-\frac{1}{16k\,r^2s^3}},\qquad
\frac bQ-1\sim\frac{1}{32k s^2}.
\]

For \(k=1/3\), these are \(-3/(16r^2s^3)\) and \(3/(32s^2)\). The factor 16 in the tidal denominator is required by the given \(G\)-unit convention.

The full four-scalar bicubic BVP used charges \((3,0,0,0,1,1)\) and asymptotic moduli

\[
(x_1,x_2,y_1,y_2)_\infty=(0.30,-0.24,1.10,1.08).
\]

The asymptotic axions and imaginary moduli are both asymmetric. At the outer endpoint the boundary conditions impose the leading \(1/r\) expansion, \(\phi-\dot\phi=\phi_\infty\), and \(b'\to1\). At the horizon endpoint the stable massive modes are matched to the quadratic center manifold, with \(\dot f=-2f^3/3\), plus the radial constraint. This is a collocation solution of all four scalar equations and the Einstein equation, not an integration of only the reduced drift.

| Check | Result |
|---|---|
| Finest domain / BVP tolerance | \(s\in[-16,1000]\), \(10^{-11}\) |
| Maximum absolute radial-constraint residual | \(2.2871\times10^{-14}\) |
| Maximum collocation RMS residual | \(9.9850\times10^{-12}\) |
| Maximum boundary residual | \(5.56\times10^{-16}\) |
| Smallest \(y_a\) along profile | \(0.98396662\) |
| \(M/Q\) from the outer asymptotic expansion | \(1.00498961285\) |
| Difference from \(s\in[-14,500]\), tolerance \(10^{-9}\) | \(<2.93\times10^{-12}\) at seven sample radii through \(s=400\) |
| Local moduli-family Jacobian, singular values | \(0.91019,0.49979,0.48304,0.23665\) |

Four independent \(10^{-4}\) changes in asymptotic moduli each gave a converged exterior. Their map to the four scalar values at \(r/Q=1\) has determinant \(0.0520010\). This is numerical evidence for a local open family with nonzero zero-mode amplitude; it is not a global charge/moduli completeness theorem.

For a manifestly large-volume **integer-charge** example, dilate this entire solution by \(L=4\): \(t\mapsto4t\), \((q_0,p^1,p^2)\mapsto(192,4,4)\). The horizon is \(y=(4,4)\), \(D=192\), \(Q^2=384\), and the asymptotic moduli are \((1.20,-0.96,4.40,4.32)\). All \(y_a\ge3.93586\). The dimensionless profile and exponents are unchanged; physical tidal amplitudes acquire the factor \(1/64\).

Fits of \(f=A(s+s_0)^{-p}\) yield

| Fit window | \(p\) | Regression standard error |
|---|---:|---:|
| \(100\le s\le400\) | 0.50378652 | \(1.13\times10^{-5}\) |
| \(200\le s\le600\) | 0.50233470 | \(5.06\times10^{-6}\) |
| \(400\le s\le900\) | 0.50139826 | \(2.06\times10^{-6}\) |

The window drift is the finite-\(s\) asymptotic correction and exceeds the regression error. These errors are descriptive fit errors, not confidence intervals for stochastic data. At \(s=900\), \(r^2s^3(-b''/b)=0.175376\), approaching the predicted \(3/16=0.1875\). The plotted \(\log(-b''/b)\) grows approximately as \(2s\). `zero_mode/aligned_full4.png` was visually inspected.

## 5. Perturbative correction and displaced minima

For \(F\supset i\epsilon(X^0)^2\), \(K=-\log(8D-4\epsilon)\), the exact first-order lift of the aligned zero eigenvalue is

\[
 \boxed{h_0=c_0(c_0+1)=-\frac{3\epsilon}{2D}
 \frac{1-v^2}{1+v^2}+O((\epsilon/D)^2)}.
\]

The proof differentiates the corrected potential, first solves the two radial critical-point shifts, and includes those shifts in the Hessian derivative before projection onto the classical \(G\)-unit zero vector. Wolfram returned zero for the difference from this formula for arbitrary \(\beta,v\). It is not a Hessian evaluation at an unshifted classical point.

For the prescribed \(\epsilon<0\), the cubic-stable bicubic phase \(|v|<1\) acquires a positive quadratic lift, while the cubic-stable degree-18 phase \(|v|>1\) acquires a negative one. This destabilizes the continued aligned critical point; it does not eliminate all nearby attractors. The positive classical quartic suggests shifted minima at \(f^2\simeq-h_0/(2k)\).

For the degree-18 \(v=2\), \(y\propto(1,2)\) family and the physical \(\epsilon=-1.30842606159844\), targeted Newton/continuation searches indeed found a distinct displaced strict minimum at each requested charge scaling:

| Classical volume | Corrected point \((x_1,x_2,y_1,y_2)\) | Corrected volume | Full exponents |
|---:|---|---:|---|
| 30 | \((0.43070935,-0.99919170,1.92481705,2.02138667)\) | 25.86296295 | \((0.173654975,0.903294791,1.171676349,2.209559465)\) |
| 100 | \((0.34516215,-0.98571800,2.80730128,3.69546825)\) | 96.04084386 | \((0.040598236,0.978107358,1.047994395,2.054021632)\) |

Both have positive metric, positive Hessian, and \(y_1,y_2>0\). The 70-digit normalized gradient residuals are below \(3.5\times10^{-70}\). Their potentials are respectively \(785.62788758\) and \(2731.92770132\). The opposite signed offshoot also exists at small correction: it remains a verified minimum through correction fraction 0.1 for classical volume 30 and 0.2 for volume 100, but the attempted continuations failed by fractions 0.2 and 0.4. This is not a nonexistence result; no fold location was certified for that offshoot. All 19 final attempts, including returned saddles and invalid starts, are retained.

## 6. Relation to the literature and verification boundary

[Tripathy–Trivedi, hep-th/0511117](https://arxiv.org/abs/hep-th/0511117), Appendix B.2, Eqs. (128)–(130), evaluates the bare zero-mode restriction and reports a positive D0–D4 quartic and a D6-induced cubic. [Nampuri–Tripathy–Trivedi, 0705.4554](https://arxiv.org/abs/0705.4554), Section 3.2, Eq. (37), adds the massive-field contribution, and its introduction corrects the earlier cubic claim. Our Schur complement agrees with that corrected result. With the latter paper's \(D^{\rm NTT}_{abc}=-d_{abc}/6\), its Eq. (37) is equivalent here to

\[
 \kappa=\frac1{16}\left[C^TA^{-1}C+\frac{B^2}{2D}\right]
\]

at \(q_0=D(p)\), with \(D_a u^a=0\). The phase proof confirms a vanishing cubic. The D0–D6 exact moduli space agrees with that paper as well.

Both source PDFs have embedded text. No OCR was needed for this comparison. Relevant rendered pages independently inspected here: `literature/renders/tripathy_trivedi_p28.png`, `tripathy_trivedi_p29.png`, and `nampuri_tripathy_trivedi_p10.png`; their formulas agree with the extracted text. The disagreement is between the earlier paper and its published correction, not an OCR ambiguity.

**Exact:** D0–D4 quartics and massive displacements, universal phase factor, vanishing null cubic, charge-map determinant, D0–D6 flat identity, and first-order quantum \(h_0\), all checked with Wolfram Language. **High precision numerical:** phase spot checks at 80 digits and corrected displaced roots/spectra at 70 digits. **Double precision ODE evidence:** complete finite-cutoff exterior BVP, residual/tolerance/cutoff comparisons, four-parameter local family, and logarithmic/tidal fits. The asymptotic horizon and infinity beyond the finite numerical cutoffs use the derived expansions.

Failed artifacts are deliberately retained: `log_flow*` is the rejected initial near-horizon BVP with an inappropriate right-end condition for the radial homogeneous mode; `full4_validation_failed.json` and `aligned_full4_profile_failed.csv` are rejected spline extrapolation trials beyond the first BVP domain. `alpha_displaced_results_trial2.json` had eigenvector sign ambiguity and duplicate discovery of the same branch; use `alpha_displaced_results.json` for final signed-branch claims. A serialization error before the final displaced-root rerun is recorded in `alpha_displaced.log`. None of these failures enters the accepted results.

## Rerun pointers

Use `python` with the scripts under `zero_mode/`: `derive_quartic.py`, `phase_check.py` (slow exact rational samples), `phase_numeric.py`, `full_log_flow.py`, `aligned_exterior.py`, `aligned_full4.py`, `full4_validation.py`, `make_plots.py`, and `alpha_displaced.py`. The latter consumes the survey's `cy_core.py` and `data/degree18_alpha.json`; all outputs stay in this folder.

In Wolfram Language, evaluate `Get[absolutePath]` for `quartic_check.wl`, then `phase_universal.wl`; in that same Wolfram session evaluate `charge_map_universal.wl`, `d0d6_flat.wl`, and `alpha_zero_universal.wl`. The returned outputs are preserved beside each script as `*_wolfram.json`. `ARTIFACTS.md` inventories SHA-256 values.
