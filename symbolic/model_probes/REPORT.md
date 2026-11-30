2026-11-03 — Independent horizon-resonance survey

**No natural example with an exact complete or partial \(\{1,2\}\) spectrum and \(\Gamma\ne0\) was found.** There is an exact negative result for the entire circle-reduced Einstein–Maxwell–Chern–Simons (EM–CS) family: every regular two-scalar attractor with spectrum \(\{1,2\}\), at any real CS coupling and real charges, has \(\Gamma=0\). Symmetric \(N=2\) models, the aligned branch of arbitrary cubic models, and the explicitly tested partial resonances in genuinely non-symmetric models are also protected. **Integer exponents nevertheless fail on other stable non-symmetric branches, under the perturbative prepotential correction, and generically when the CS coupling changes.** These give linear non-smoothness rather than the requested quadratic logarithmic resonance. This is a bounded survey and several protection results, not a no-go theorem for all four-dimensional theories.

All calculations use the stated \(-2G\) kinetic normalization. Independent Wolfram, SymPy and derivative-jet/mpmath implementations agree; every tested BPS point gives \(H=2I\), hence \(c=1\). Norms include all ordered slow-index pairs. Ordinary projections use special coordinates \((x,y)\), except the explicitly identified CV frame, and are coordinate dependent. “—” below means the exact resonance channel is absent, not an uncomputed small coupling.

For compact charge notation, define D0–D4 seeds
\[
B=(-D(\mathbf1),\mathbf0;0,\mathbf1),\quad
N=(D(\mathbf1),\mathbf0;0,\mathbf1),\quad
Z=(D(\mathbf1),\mathbf0;0,(-1,1,\ldots)),
\]
ordered \((q_0,q_a;p^0,p^a)\), with attractor \(t^a=i\). \(gB,gN,gZ\) are full-charge examples obtained from
\[
W_g(t)=\prod_a(c_at^a+1+b_ac_a)^{w_a}
W\!\left({t^a+b_a\over c_at^a+1+b_ac_a}\right),\quad
b_a=a/3,\ c_a=a/4,
\]
with weights \((3),(1,2),(1,1,1)\) respectively. Their common attractors are \((-29/51+16i/17,-16/15+4i/5,-37/25+16i/25)\), truncated to the model. Every charge component is nonzero; these are deliberately chosen duality images. The eight explicit vectors are in [the baseline evidence](base_results.md).

| Model | Charges | Branch | Spectrum \(c\), multiplicities superscripted | \(\|\Gamma\|_{\rm cov}\) | \(\|\Gamma\|_{\rm ord}\) | Min? | Notes / attractor |
|---|---|---|---|---:|---:|---|---|
| \(t^3\) | \(B,gB\) | BPS | \(1^2\) | — | — | Yes | Locations above |
| \(t^3\) | \(N,gN\) | non-BPS \(Z\ne0\) | \(1,2\) | 0 exact | 0 / 0.108678 | Yes | Seed / generic |
| \(t^3\) | \((\pm1,0;1,0)\) | non-BPS \(Z\ne0\) | \(1,2\) | 0 exact | \(2/(5\sqrt3)\) | Yes | \(t=i\) |
| \(t^3\) | \((1,.7;.3,1)\) | non-BPS \(Z\ne0\) | \(1,2\) | 0 exact; numerical \(<6\times10^{-72}\) | 0.0423831 | Yes | \(t=-.0707389+.9560084i\) |
| \(st^2\) | \(B,Z,gB,gZ\) | BPS / non-BPS \(Z=0\) | \(1^4\) | — | — | Yes | \(d_{122}=1\) |
| \(st^2\) | \(N,gN\) | non-BPS \(Z\ne0\) | \(0,1^2,2\) | 0 exact | 0 / 0.214346 | Yes, modulo flat modulus | |
| STU | \(B,Z,gB,gZ\) | BPS / non-BPS \(Z=0\) | \(1^6\) | — | — | Yes | |
| STU | \(N,gN\) | non-BPS \(Z\ne0\) | \(0^2,1^3,2\) | 0 exact | 0 / 0.308377 | Yes, modulo two flat moduli | |
| STU, supplied CV frame | Supplied charges | non-BPS \(Z\ne0\) | \(0^2,1^3,2\) | 0 exact | \(2/5\) exact | Yes, modulo flats | Origin |
| \(d=(8,4,0,0)\) | D0–D4 / full charges | non-BPS \(Z\ne0\) | \(0,1^2,2\) | 0 exact | 0 / 0.153693 | Yes, modulo flat modulus | Reparametrized \(st^2\) |
| Four smooth cubics \(B_1,B_2,C_1,C_2\) | \(A_n\), defined below | non-BPS \(Z\ne0\) | \(0^{n-1},1^n,2\) | 0 exact | 0.153693 / 0.188235 for \(n=2/3\) | Yes† | Full charges; quartic lifting |
| Same smooth cubics | Generic BPS records | BPS | \(1^{2n}\) | — | — | Yes | Locations in numerical records |
| \(B_{2h}\) | \(gZ\) of \(st^2\) | non-BPS \(Z\ne0\) | .00117083, .994111, 1, 1.94518 | — | — | Yes | Distinct, unaligned branch |
| \(C_1\) | \(gZ\) of STU | non-BPS \(Z\ne0\) | .00716114, .0572861, .964320, 1, 1.08936, 1.86659 | — | — | Yes | Distinct, unaligned branch |
| \(D=stu+\alpha u^3\) | \(U(\rho)\) below | non-BPS \(Z=0\) | \(1^4,c_A,c_B\) | — generically | — | Yes in stated interval | Charge-dependent spectrum |
| Same model | \(U(1/11),U(1/5)\) | non-BPS \(Z=0\) | \(1^4,1.302776,2\) / \(1^4,2,5\) | 0 exact | 0 exact | Yes | Genuine partial resonances |
| Binary \(D=y_1^3-y_1y_2^2-\sqrt{66}\,y_2^3/9\) | \((0,\sqrt{66}/8,1;3\sqrt2/8,0,0)\) | non-BPS \(Z\ne0\) | .0825432, 1, 2, 2.15998 | 0 exact | 0 exact | Yes | \(t=(i,0),V=9/16\) |
| Corrected \(t^3,st^2\) | BPS seeds | BPS | \(1^2\) / \(1^4\), exact | — | — | Yes | Locations below |
| Corrected \(t^3\) | \((1,0;0,1)\) | non-BPS \(Z\ne0\) | \(1-5\epsilon/2,2-3\epsilon/2+O(\epsilon^2)\) | — | — | Yes, small \(\epsilon\) | Continued cubic zero |
| Corrected \(st^2\) | \((1,0,0;0,2,1)\) | non-BPS \(Z\ne0\) | See correction formula below | — | — | \(\epsilon<0\): yes; \(\epsilon>0\): saddle | Flat mode lifts |
| Corrected \(st^2\) | \((1,0,0;0,-2,1)\) | non-BPS \(Z=0\) | \(1^2,1-\epsilon,1-3\epsilon+O(\epsilon^2)\) | — | — | Yes, small \(\epsilon\) | |
| EM–CS | Generic \((1,.7;.3,1)\) | Continuation of non-BPS seed | \(c_\pm(\lambda)\) below | — off resonance; 0 at 1 | 0.0423831 at 1 | Yes, sampled range | No supersymmetry label away from 1 |
| EM–CS | D0–D6 / D0–D4 | Regular branches | Exact formulas below | 0 whenever \(\{1,2\}\) occurs | \(2/(5\sqrt3)\) / 0 | Yes on stable branches | All-real-\(\lambda\) classification |
| Two-vector EMDA | \(Q=(3,1),P=(1,2)\) | Regular dyonic | \(1^2\) | — | — | Yes | \((\phi,a)=(0,1),V=10\) |

†Numerical quartic stability checks, beyond the positive transverse Hessian; these zeros are not all true flat moduli. The symmetric branch classification and genuine flat moduli agree with [Bellucci et al.](https://arxiv.org/abs/0707.2730) and [the STU flow analysis](https://arxiv.org/abs/0807.3503). There is no regular \(t^3\) non-BPS \(Z=0\) branch.

Two quick-probe corrections matter. First, \(D=(8y_1^3+12y_1^2y_2)/6=2y_1^2(y_2+2y_1/3)\) is symmetric geometry in different coordinates. Second, the ordinary **resonant** D0–D4 projection is zero in special coordinates; the probe also printed the reversed mode ordering. The CV-frame ordinary tensor is exactly \((8/\sqrt3)\operatorname{diag}(1,-1,-1)\), but connection terms cancel its entire resonant projection.

The genuinely non-symmetric tests use
\[
\begin{aligned}
B_1 &: (y_1^3+6y_1^2y_2+9y_1y_2^2+y_2^3)/6,\\
B_2 &: y_1y_2^2-y_1^3/20,\qquad B_{2h}:y_1y_2^2/2-y_1^3/20,\\
C_1 &: y_1y_2y_3-y_1^3/20-y_2^3/50-3y_3^3/100,\\
C_2 &: y_1y_2y_3-y_1^3/10-y_2^3/20-y_3^3/50+y_1^2y_2/50.
\end{aligned}
\]
All accepted points have \(D>0,G>0\); a Calabi–Yau realization of each tensor is not established. For \(A_n\), choose \(x=(1/5,-1/7,1/11),y=(1,6/5,4/5)\), truncated to \(n\), and dressed charges \(\widetilde p=y,\widetilde q_a=D_a/4,\widetilde q_0=19D/15,p^0=49/60\). Exact undressed charges, all attractor locations, search failures and quartic checks are in [SURVEY_DETAILS.md](SURVEY_DETAILS.md) and its linked data filenames. Smooth projective cubics cannot support regular \(Z=0\) attractors: criticality requires a nonzero complex vector satisfying \(d_{abc}v^bv^c=0\), a projective singular point. This exclusion was checked exactly for the four smooth examples.

The noninteger spectra are substantial, not numerical splittings. The \(B_{2h}\) attractor is \((x;y)=(-.00484493,-1.20773760;.39159903,.16632466)\); Wolfram independently confirms its spectrum at 60-digit working precision. At fixed \(C_1\), changing only \(q_0\) by \(-1\%\) or \(+1\%\) changes the largest exponent from 1.86659447 to 1.85302603 or 1.87828022. For the \(Z=0\) family, put \(\rho=\alpha y_3^2/(y_1y_2)\). Exactly,
\[
c_B={1+5\rho\over1-3\rho},\qquad c_A(c_A+1)=1+c_B,
\quad -1/5<\rho<1/3.
\]
At \(t=(i,i,i)\), an explicit full-charge \(U(\alpha)\) is, with \(k=[8(1+\alpha)^2]^{-1}\),
\[
(q_0,q_a;p^0,p^a)
=k\left(-\tfrac25(1+\alpha),1,-1-2\alpha,\alpha-1;
1,\tfrac25(1+2\alpha),-\tfrac25,-\tfrac25\right).
\]
Its metric is positive for \(-1<\rho<1/3\); the narrower interval above gives strict minima. Both tuned partial resonances have exactly zero projections for arbitrary electric/magnetic phase, independently verified symbolically. [Exact family and proof](base_u3_results.md).

For \(F=-D+i\epsilon(X^0)^2\), \(e^{-K}=8D-4\epsilon\). With classical \(D_*=1\), the D0–D4 BPS locations are \(y_*=p(1+\epsilon)\), and non-BPS locations \(y_*=p(1-2\epsilon)\), through first order; \(p=1\) for \(t^3\), \(p=(2,1)\) for \(st^2\). The latter non-BPS Hessian spectrum is
\[
h=(-3\epsilon/2,\ 2-3\epsilon,\ 2-15\epsilon/2,\ 6-15\epsilon/2)+O(\epsilon^2).
\]
For \(\epsilon<0\), this gives \(c=(-3\epsilon/2,1-\epsilon,1-5\epsilon/2,2-3\epsilon/2)+O(\epsilon^2)\); for \(\epsilon>0\), the first mode is unstable, not an admissible \(c\ge0\). The corrected \(Z=0\) point has \(y=(2,1-\epsilon)+O(\epsilon^2)\). D0–D4 continued fast–slow–slow cubics remain zero by parity. For generic \(t^3\) charges \((1,.7;.3,1)\), however,
\[
c=(1,2)+(-2.812646264,-1.745905081)\epsilon+O(\epsilon^2),\qquad
|\gamma_{fss}|=0.357626314|\epsilon|+O(\epsilon^2).
\]
Here \(\gamma_{fss}\) follows the eigenmodes continuously; it is **not** \(\Gamma\) after detuning. These statements assume \(|\epsilon|\ll D_*\). [Correction evidence](corr_results.md).

For the high-priority EM–CS family, use
\[
I_5\supset-\tfrac12\widehat F\wedge*\widehat F
-{\lambda\over3\sqrt3}\widehat A\wedge\widehat F\wedge\widehat F,
\]
which is the requested component coefficient \(-\lambda/(12\sqrt3)\). The reduction
\[
\eta=dz-\sqrt2A^0,\quad d\widehat s^2=y^{-1}ds_4^2+y^2\eta^2,
\quad\widehat A=\sqrt6A^1+\sqrt3x\eta
\]
gives \(G=3(dx^2+dy^2)/(4y^2)\), with conserved electric/Page charges including CS shifts. The charge ordering is KK electric, five-dimensional electric, KK magnetic, five-dimensional magnetic, with the displayed vector rescalings. This agrees with the reduction conventions in [Cremonini et al., Eqs. 11–12](https://arxiv.org/html/2011.06083v2). Eliminating the electric fields gives
\[
\boxed{2V_\lambda=y^3(p^0)^2+3y(p^1-xp^0)^2
+{[q_0+xq_1+\lambda(3x^2p^1-x^3p^0)]^2\over y^3}
+{[q_1+\lambda(6xp^1-3x^2p^0)]^2\over3y}.}
\]
Wolfram and SymPy independently give \(V_1-V_{t^3}=0\) exactly. D0–D6 has \(x_*=0,y_*^3=|q_0/p^0|\), spectrum \((1,2)\), and \(\Gamma=0\) for **every** \(\lambda\). D0–D4 has \(x_*=0,y_*^2=|q_0/p^1|\),
\[
h_y=2,\qquad h_x=4\lambda^2+2s\lambda,\qquad s=\operatorname{sgn}(q_0p^1).
\]
Thus for \(\lambda\ge0\), \(s=+1\) gives \((1,2\lambda)\); the stable \(s=-1\) branch gives \((1,2\lambda-1)\) for \(\lambda\ge1/2\). Its additional \((1,2)\) point at \(\lambda=3/2\) is parity protected.

For fixed generic charges \((1,.7;.3,1)\), the stable scan gives \(c=(.869984,1.994487)\) at \(\lambda=0\), \((.734833,1.263848)\) at .5, \((.983977,1.817353)\) at .9, \((1,2)\) at 1, \((1.010789,2.187438)\) at 1.1, and \((1.041169,3.931010)\) at 2. Near 1,
\[
c=(1,2)+(.129450011,1.854856101)(\lambda-1)+O((\lambda-1)^2),\quad
|\gamma_{fss}|=.0342397453|\lambda-1|+O((\lambda-1)^2).
\]
The latter is again a detuned coupling, not a resonance. [Plot](emcs_lambda_scan.png). This supplies a static four-dimensional analogue of coupling-sensitive noninteger falloffs, while the [Horowitz–Santos result](https://arxiv.org/html/2411.07295v2) concerns rotating five-dimensional horizons.

The EM–CS exclusion is exact: shift/scale covariance puts any interior attractor at \((x,y)=(0,1)\). Applying Wolfram `Eliminate` to criticality plus \(\operatorname{tr}H=8,\det H=12\), for \(p^1\ne0\), gives \((\lambda^2-1)(4\lambda^2-9)=0\). The \(\pm3/2\) representatives are parity protected; `PolynomialReduce` gives zero for the \(\lambda=1\) projected squared norm modulo the critical/spectral ideal, and electric-charge reversal covers \(-1\). The \(p^1=0\) cases are D0–D6 or supergravity D2–D6, also protected. [Full potential derivation, eigenvalue formulas and elimination proof](emcs_results.md).

The protection mechanism is stronger than the finite checks. An isometry fixing the attractor and preserving \(V\), acting as \(+1\) on \(E_1\) and \(-1\) on \(E_2\), forces \(\Gamma=0\). At an aligned D0–D4 point of **any real cubic with positive metric**, \(E_1\) is dilatonic and \(E_2\) axionic, so axion reversal applies. Duality propagates this to the regular symmetric-model non-BPS orbits. For general aligned phases, put locally \(D=y_1^3-y_1\sum_{a>1}y_a^2+C(y_{a>1})\): the fast vector is radial, and the arbitrary pure-shape cubic cannot enter this radial–slow–slow contraction. The remaining universal terms cancel, verified symbolically for arbitrary phase. This proves protection of that branch, not all non-symmetric critical points. The \(stu+\alpha u^3\) family has a separate exact identity \(\nabla^3V(E_1^{\perp_G},E_1,E_1)=0\). In the verified unaligned binary family, the unique unit slow mode obeys \(G^{-1}\nabla^3V(\cdot,u,u)/(20Q^2)=-4u/(5\sqrt3)\), excluding excitation of any other eigenmode; this is a family identity, not a complete binary classification.

A fake superpotential alone does not imply analytic horizons; [Ceresole–Dall’Agata](https://arxiv.org/abs/hep-th/0702088) establish first-order flows, while [Gimon–Larsen–Simón](https://arxiv.org/html/0710.4967) distinguish general non-BPS flows from simple BPS sign flips. Conditionally, analytic exteriors for an open set of slow amplitudes imply \(\Gamma(A,A)=0\), hence \(\Gamma=0\) by polarization. That global hypothesis was not proved here. Nor were higher resonances, the exterior amplitude map, or thermal coefficients computed. The optional EMDA example was checked; the separate mixed string/KK two-dilaton family was not pursued.

Reproducibility: [ARTIFACTS.md](ARTIFACTS.md) is the exact filename and SHA-256 inventory of scripts, logs and results. The main Python entry points are `base_pipeline.py`, `base_numerics.py`, `base_u3_exact.py`, `base_u3_phase.py`, `survey_run.py`, `survey_construct.py`, `survey_other.py`, `survey_precision.py`, `survey_refine.py`, `corr_alpha.py`, `corr_generic.py`, and `emcs_scan.py`; `rerun_all.py` runs them with local logs. From this folder run `python rerun_all.py`, then `validate_results.py`. Rerun the inventoried `.wl` files with `Get[absolutePath]` in Wolfram Language. Exact zeros are identified above; generic root calculations use 70–80 decimal digits, with independent Wolfram confirmation and retained convergence failures. The preliminary search uses doubles; refined nonsymmetric examples have relative gradient residuals below \(7\times10^{-69}\), and other residuals are recorded individually. All 96 delivery/consistency checks passed in `QA.json`. This is AI-assisted computational research evidence, not external peer review.
