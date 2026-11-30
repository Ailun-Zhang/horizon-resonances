# Independent numerical and formula check

2026-11-03. This independent check read the main scripts and data but did not edit them. The independent backend was Wolfram Language, in a separate kernel session, constructing the potential directly from the prepotential, Kähler potential and covariant derivatives. It did not import the Python potential or its derivatives. Input snapshots and SHA-256 values were recorded in `verification/review_snapshot.json` (not redistributed).

**Verdict:** the corrected special-geometry formulas, the selected classical and corrected stationary points, their reported spectra, and the Christoffel index arrangement pass the independent checks. The exterior evidence supports excitation of the slow noninteger mode and the associated parallelly propagated tidal divergence. Faster linear projections require nonlinear subtractions before they can be interpreted as independent mode amplitudes. The original failed correction step at volume 10 is not a nonexistence proof; the subsequent augmented calculation is independently verified to locate a simple local fold.

## Independent construction and assumptions

The computation used real coordinates \((x_1,x_2,y_1,y_2)\), real charges in the order \((q_0,q_1,q_2,p^0,p^1,p^2)\), and
\[
K=-\log(8D-4\epsilon),\quad
W=q_0+q_at^a-p^0D(t)+p^a\partial_aD(t)-2i\epsilon p^0,
\quad t^a=x^a+iy^a.
\]
It independently differentiated \(K\) to form \(g_{ab}=K_{y_ay_b}/4\), computed `Inverse[g]`, and used \(D_aW=\partial_{x_a}W-iK_{y_a}W/2\). The potential was then formed as \(e^K(|W|^2+g^{ab}D_aW\overline{D_bW})\), differentiated symbolically, and evaluated at 80 digits. Generalized eigenvalues of the pair \((\partial^2V/(2V),G)\), \(G=g\oplus g\), were computed directly. No finite differences were used for these root/spectrum checks.

Assumptions are \(y_1,y_2>0\), \(8D-4\epsilon>0\), a positive-definite target metric, and nonzero denominators in the rational formulas. Symbolic identities involving \(B^{-1}\), \(B_{ab}=D_{y_ay_b}\), are understood where \(\det B\ne0\) and \(D+\epsilon\ne0\). These conditions hold at the selected accepted points. Worldsheet instantons and spacetime higher-derivative terms are excluded by construction.

`verification/independent_formula_identities.json` records exact zeros for every component of the differences between the independently constructed and implemented real/imaginary parts of \(W,D_aW\), and for the inverse metric:
\[
g^{-1}=-2(2D-\epsilon)B^{-1}
+\frac{2D-\epsilon}{D+\epsilon}\,yy^T.
\]
The corresponding essential Wolfram commands were `ComplexExpand[Re[W]]`, `ComplexExpand[Im[DW]]`, `Inverse[g]`, and componentwise `Together[direct-implemented]`; all residuals are exactly zero for both cubics. The sign and normalization of \(\epsilon\) were already independently source checked in `GEOMETRY_SOURCES.md`.

## Selected roots and spectra

The table reports the independently reconstructed exponents, rounded to 12 decimal places. “Phase” labels identify continuations of the classical aligned family; they do not assert that the corrected point remains a minimum.

| Case | Independent exponents \(c\) | Residual at submitted point | Largest difference in submitted \(h=c(c+1)\) |
|---|---|---:|---:|
| Bicubic, classical charge index 0 | 0.236765214295, 0.532567719152, 1, 1.761248061965 | \(2.49\times10^{-65}\) | \(1.79\times10^{-65}\) |
| Degree 18, classical charge index 20 | 0.187046454819, 1, 1.370175592003, 3.076195687953 | \(6.84\times10^{-65}\) | \(6.04\times10^{-64}\) |
| Bicubic, corrected D0–D4, classical \(D=30\) | 0.018260536938, 1.012121686021, 1.031006939607, 2.018189520563 | \(1.11\times10^{-61}\) | \(1.04\times10^{-69}\) |
| Bicubic, corrected unaligned, classical \(D=30\) | 0.255314043023, 0.529207390055, 1.019268199035, 1.759449167377 | \(8.01\times10^{-69}\) | \(5.83\times10^{-70}\) |
| Bicubic, corrected phase 0.25, classical \(D=30\) | 0.016306920742, 1.013060551306, 1.027532582485, 2.020849531926 | \(2.89\times10^{-65}\) | \(3.68\times10^{-70}\) |
| Degree 18, corrected D0–D4, classical \(D=30\) | 0.052494286433, 1.034527569669, 1.092103425260, 2.051842678831 | \(2.42\times10^{-70}\) | \(2.51\times10^{-69}\) |
| Degree 18, corrected unaligned, classical \(D=30\) | 0.081203378947, 1.049729645381, 1.309330175080, 3.030075430528 | \(1.41\times10^{-57}\) | \(6.87\times10^{-69}\) |
| Degree 18, corrected phase 2, classical \(D=30\) | −0.048298836523, 0.903992666519, 1.089496834724, 2.206442725784 | \(7.92\times10^{-66}\) | \(1.13\times10^{-69}\) |

The residual is \(\sqrt{\partial V\,G^{-1}\partial V}/V\). Comparing independently reconstructed and submitted eigenvalues **at the same approximate point** checks the implementation but does not alone measure the error from imperfect stationarity. Consequently every selected point was independently polished by two Newton steps. Re-evaluating the actual rounded points and parameters at 100 digits, with extra guard digits to avoid misreading arithmetic cancellation as an exact zero, gave residuals between \(7.9\times10^{-80}\) and \(1.85\times10^{-75}\). The largest exponent movement was \(3.83\times10^{-57}\), for the degree-18 unaligned corrected example. Thus the original selected data support at least 50 accurate digits; the polished receipts provide points with residuals beyond 60 digits. Working precision should not be described as the number of proven accurate digits of every stored root.

The positive smallest corrected eigenvalues in the D0–D4 examples and the negative one in the degree-18 phase-2 example are independently confirmed. The latter is a saddle, with \(h_{\min}=-0.0459660589135583\), and should not be counted as a stable attractor. A positive Hessian in the corrected examples establishes a strict local minimum of the truncated two-derivative potential. Classical aligned zero eigenvalues still require the separate higher-order reduction.

## Radial implementation and exterior interpretation

In `ode_geometry`, `DG[a,b,k]` means \(\partial_kG_{ab}\). The implemented permutations form
\[
\Gamma^l{}_{ik}=\tfrac12G^{la}
(DG[a,k,i]+DG[a,i,k]-DG[i,k,a]),
\]
which is the correct Levi-Civita connection. Independently differentiating the direct Wolfram metric at three physical points for each cubic agrees with the Python arrays to at most \(1.87\times10^{-14}\) in ordinary double precision; the lower-index symmetry residual is zero. See `independent_christoffel_results.json`.

For \(a^2b^2=r^2\), \(s=-\log(r/Q)\), and \(w=\log(b/Q)\), the scalar equation and radial constraint imply
\[
\phi_{ss}-\phi_s+\Gamma(\phi_s,\phi_s)
=\frac{e^{-2w}}{2Q^2}G^{-1}\partial V,
\quad
(1+w_s)^2+|\phi_s|_G^2=\frac{e^{-2w}V}{Q^2},
\quad
w_{ss}=1+w_s-\frac{e^{-2w}V}{Q^2}.
\]
These match `full_exteriors.py`, including the factor of two in the scalar force. The infinity conditions impose \(b'\to1\) and cancel the leading \(1/r\) scalar tail in \(\phi-\phi_s\). The near-horizon Robin condition is linearized and is imposed at a finite endpoint; it is therefore appropriate to retain endpoint and mesh comparisons. The code's reported dense defect is an ordinary coordinate sup-norm, not an orthonormal residual. The stored constraint residual is separately normalized.

The final available runs cover \(s\in[-18,65]\), with solver residuals below \(3.0\times10^{-10}\), dense coordinate defects below \(4.4\times10^{-10}\), and normalized constraint maxima below \(6.0\times10^{-13}\). They are numerical boundary-value solutions with asymptotic truncation, not interval-certified existence proofs on an exact infinite domain. Both scalar profiles remain in the physical cone with positive target metric.

The corrected diagnostics in `flow_diagnostics.py` and `flows/fit_diagnostics.json` address the initially identified fit issues. On the \([40,55]\) window the fitted slow exponents are 0.236765481719 for the bicubic and 0.187044528096 for degree 18. Changing to \([35,48]\) moves them by \(7.64\times10^{-7}\) and \(3.73\times10^{-6}\), respectively, much larger than their OLS standard errors. Reporting approximately \(8\times10^{-7}\) and \(4\times10^{-6}\) window-systematic uncertainties is supported by these data. The tidal-power fits, −1.52646866693 and −1.62591338544, converge toward the independent predictions \(2c_{\min}-2\), −1.52646957141 and −1.62590709036. The nonzero slow projection and this growth support the claimed pp tidal divergence for these exteriors.

If the slow amplitude is \(A e^{-cs}\), nonlinear forcing produces terms such as \(A^2e^{-2cs}\) in faster eigendirections. Multiplying a raw fast projection by \(e^{c_i s}\) then grows whenever \(c_i>2c\). Accordingly, the large stored fast-projection numbers are not independent homogeneous amplitudes. Their fields have now been renamed and warned in the JSON; that correction was reviewed. The rank-four linear map about the double-extremal solution supports a local open-family argument, but a single nonlinear trajectory does not numerically measure the global map across the entire asymptotic-moduli cone.

The endpoint mass formula is cancellation sensitive at \(s=-18\). The replacement fit \(U=-M e^s+C_2e^{2s}+C_3e^{3s}\) over \([-8,-5]\) gives \(M/Q\simeq1.0003331557\) and \(1.0005084904\), with sub-\(10^{-9}\) changes between the two best meshes. Those fitted values should be used instead of the raw endpoint mass.

The PNGs `flows/bicubic_exterior.png` and `flows/degree18_exterior.png` were inspected: the scalar curves approach their respective fixed points, the slow projections decay, faster projections display the expected mixing/sign-crossing behavior, and the plotted pp tidal magnitude grows toward the horizon. The figures are qualitative support; their axes do not replace the CSV fits and residual checks.

The raw exterior profiles have small internal volumes. A valid classical large-volume representative is obtained with
\[
t\mapsto Lt,\quad(q_0,q_a,p^0,p^a)\mapsto(L^3q_0,L^2q_a,p^0,Lp^a),
\quad Q\mapsto L^{3/2}Q,
\]
leaving \(s,w,c\) unchanged. Integer \(L=10\) and \(6\) preserve the integral charge lattice and lift the respective minimum volumes to approximately 210.35 and 162.49. This is a weighted charge transformation, not common multiplication of all charges. The T5 exact-volume samples use generally nonintegral continuous charges and should be identified as estimates in that continuous charge family.

## Correction at classical volume 10

The first degree-18 failure in `degree18_alpha.json` is a failed continuation step; its Cholesky error alone cannot prove absence of a physical stationary point. The subsequent adaptive run in `alpha_fold.py` retained accepted and failed steps and solved the augmented stationary-plus-zero-determinant system. Independent direct-K,W evaluation verifies its candidate:
\[
f_*\equiv\epsilon_*/\epsilon_{\rm CY}=0.4096041886825312207170086982034061,
\quad \epsilon_*=-0.53593679541210944,
\quad D_*=5.3576965875315883.
\]
The gradient residual is \(5.32\times10^{-61}\). The Hessian spectrum is approximately \((0,2.286379420176,2.833649378745,11.813711678825)\), with one eigenvalue of magnitude \(6.2\times10^{-61}\); target-metric eigenvalues are 0.0186169187208 and 0.310636760867, both positive.

For the \(G\)-unit null vector with positive first component, independent differentiation gives
\[
A=n\cdot\partial_\epsilon\nabla V=159.5903624094641,
\qquad B=D^3V[n,n,n]=-2024.142705999174.
\]
Both are nonzero. The local stationary normal form is
\[
A\,\delta\epsilon+\tfrac12B u^2+\cdots=0,
\qquad u^2=-0.206321608390163\,(f-f_*)+\cdots.
\]
This establishes a numerically verified simple local minimum/saddle fold with regular metric; the nearby pair does not continue to \(f>f_*\). It does **not** exclude disconnected corrected stationary points at the full CY correction \(f=1\). The fold is therefore a substantially stronger diagnosis than a failed Newton step, while remaining local and within the truncated prepotential.

## Reproducibility and scope

Late main-run QA found that aligned-family inversion could move the symmetric controls to a different representative on their flat orbit outside the physical cone. The main calculation replaced that path with symmetry-aware refinement around the physical seeds and retained the old files explicitly as superseded. This issue did not affect the two genuine-CY datasets checked above. After the repair, the final coordinate strings were checked independently: all 185 bicubic, 309 degree-18, 208 degree-8 and 208 degree-12 accepted records lie in their source-verified positive-quadrant cones. It also checked all 910 rescaled CSV representatives: six integral charges, minimum \(y_a\ge3\), and volume \(D\ge30\) in every row. The checks and hashes are in `verification/final_cone_inventory.json`. This is an independent final-domain/integer-charge check, not an independent repetition of all 910 root solves.

The main independent scripts are `verification/independent_reconstruction.wl`, `independent_polish.wl`, `independent_formula_identities.wl`, `independent_christoffel.wl`, and `independent_fold.wl`. Run the reconstruction first in a Wolfram Language session, then the others in the same session. Their corresponding JSON files contain actual results; `wolfram_receipts.json` retains the raw Wolfram responses, including an intermediate finite-precision zero that prompted the guarded re-evaluation rather than an exact-stationarity claim.

This review independently checks eight selected stationary points, six connection fixtures, the formulas, the radial-equation implementation, the available unaligned exterior diagnostics, and the correction fold. It does not independently rerun the entire random-charge survey, the aligned zero-mode exterior, the full quartic inventory, or the literature search for omitted branches. No global theorem of genericity over all CYs or all charges follows from this sample review.
