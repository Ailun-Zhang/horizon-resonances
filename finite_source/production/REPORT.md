# Fixed-finite-source thermal logarithm — production report
*2026-11-03 · Q=1 · 22 sources · 48 temperatures each · 1,056 accepted thermal points*

**Result.** The thermal data support the conjectured resummed coefficient at every tested nonzero source. Primary free-energy ratios differ from one by at most 1.26e-08; all lie inside the deliberately broader systematic envelopes below (largest relative envelope 4.11%). Independently fitted entropy agrees: the largest relative F/S coefficient difference is 6.05e-09. The protected model is consistent with zero, with worst-case bound |C| ≤ 2.84e-09. These are numerical tests over a finite temperature interval, not a uniform asymptotic theorem.

**Method and independent amplitude.** Production uses Chebyshev collocation in s=log[(u+k)/(2k)]/L, L=log[(1+k)/(2k)]. The scalar differential operator becomes a∂²_s+L∂_s with a=(u−k)/(u+k). Regularity is imposed at the exact horizon, avoiding an offset; k is an additional Newton unknown enforcing each physical-temperature target. The production arithmetic is 80 decimal digits, with 80–208 intervals. Analytic Jacobians provide fixed-source k sensitivities for the first-law test; no high-order numerical differentiation is used. Target-connection terms are retained for t³.

For the independent extremal calculation, solve the stable Hamilton–Jacobi branch $v=W^2+G^{ij}W_iW_j$, $W(0)=1$, and the amplitude equation $G^{ij}W_iH_j=WH$. Since $z=u/g$ and $z(1)=1$, $A=H(\xi)$ with canonical normalization. This is independent of all thermal fits and implements the regular branch with $y=z^2[B+\Gamma(A,A)\log z]+\cdots$. Order-100/110-digit series versus order-140/150-digit series differ by at most $1.38\times10^{-64}$ in A. Exact-equation Wolfram shooting/integration agrees to 29–41 digits. Thus the requested 20 digits are supported numerically; the series tail is not rigorously enclosed. For example, axis $A(0.3)=0.31005940695317581180678244915206412311$. Wolfram verifies $A=\epsilon+(277/750)\epsilon^3+O(\epsilon^5)$ exactly.

**Thermodynamic and convergence checks.** For a general target, with h=g_h, a=φ′_h, p=g′_h, and Vᶦ=Gⁱʲvⱼ, differentiation at the horizon gives

$$\phi_h^{\prime\prime}=\frac{(\partial V)a/(2h^2)-Vp/h^3-2a-2k\mathcal C(a,a)}{4k},\qquad g_h^{\prime\prime}=-hG(a,a).$$

The independent NDSolve/FindRoot implementation uses this second-order start. Selected absolute differences are:

| Check | Comparison | abs(ΔF) | abs(ΔS) |
|---|---|---:|---:|
| Exponential axis, ε=.1, k=.05 | N=60→80 | 9.01e-42 | 1.74e-41 |
| Exponential axis, ε=.3, k=.001 | N=152→176 | 4.53e-50 | 1.98e-50 |
| Exponential generic, ε=.3, k=.001 | N=200→224 | 9.77e-53 | 2.78e-53 |
| Delayed, ε=.3, k=.001 | N=168→192 | 1.03e-57 | 4.99e-58 |
| Protected, ε=.3, k=.001 | N=144→168 | 4.98e-57 | 3.09e-57 |
| Wolfram, k=.05, ε=.1 | goals 40→50, WP80 | 3.79e-43 | 1.63e-44 |
| Wolfram, k=.05, ε=.1 | offset k10⁻¹²→k10⁻²⁵ | 9.38e-33 | 6.21e-32 |

These comparisons, separate precision tests and independent shooting support errors well below 10⁻²⁸ at checked points. All accepted points have constraint residual ≤9.77e-51 and |dF/dk+S(dϑ/dk)/(2π)| ≤1.23e-47. The RN analytic limit and thermodynamic identities pass. Residual gates are diagnostics, not rigorous per-point absolute-error bounds. Wolfram constraints were evaluated on actual integration nodes: its default dense interpolation was insufficiently accurate for this check. Full evidence: [convergence data](data/convergence.jsonl), [independent audit](AUDIT.md), [delivery checks](data/delivery_checks.json).

**Extraction and finite-source entropy relation.** At fixed ξ,

$$S_{\log}=-2\pi C_F\,\vartheta^4(5\log\vartheta+1),\qquad C_S=-10\pi C_F.$$

F and S are fitted independently by high-precision least squares. The primary fit subtracts the exact analytic RN background, uses analytic degrees 0–27 for F (0–26 for S), the leading log, and log/log² terms through F order 9, on ϑ∈[.001,.06]. Prediction values never enter the fit. The full data cover exactly [10⁻³,10⁻¹]. The retained ensemble changes analytic degree 21–29, upper window .03–.08, lower cutoff, RN subtraction and a free leading log². Additional cubic-log stress fits extend to .09. Both ordinary and worst-conditioned stress fits agree with independent QR through all 60 printed coefficient digits.

A ninth-degree polynomial over the full interval is biased despite tiny residuals. Input-error amplification is about 10³¹ for the primary F fit and up to 2.21e+37 for the expanded stress fits. Reported ΔC is twice the largest retained F/S/basis/window/stress deviation, including the conditional numerical floor 10⁻⁴⁸ times that amplification. It is an empirical systematic envelope, not a confidence interval or remainder certificate; higher-log-power completeness is not proved. The narrower core envelope is also saved. See [fit protocol](FIT_PROTOCOL.md), [all fit variations](data/fit_stability.csv), [ratio diagnostic](diagnostics/ratios.png) and [residual diagnostic](diagnostics/fit_residuals.png).

**Coefficients.** Eₐ=(ε,0); Eɡ=(4ε/5,3ε/5); D=(ε,ε,0); P=(x,y)=(ε,1). The ratio is C_F/C_pred. ΔC includes the cubic-log stress envelope. Extra digits display the central estimate, not its certified accuracy. Entropy-derived coefficients and all amplitudes are in the full-precision CSV.

| Source | ε | C_F extracted | C_predicted | Ratio | ΔC |
|---|---:|---:|---:|---:|---:|
| Eₐ | 0.02 | -3.4153509e-08 | -3.4153509e-08 | 0.999999999 | 4.41e-11 |
| Eₐ | 0.04 | -5.4742559e-07 | -5.4742559e-07 | 0.999999999 | 4.41e-11 |
| Eₐ | 0.08 | -8.8210969e-06 | -8.8210969e-06 | 1.000000000 | 1.77e-10 |
| Eₐ | 0.12 | -4.5186748e-05 | -4.5186748e-05 | 1.000000000 | 4.20e-10 |
| Eₐ | 0.16 | -1.4518672e-04 | -1.4518672e-04 | 1.000000001 | 8.04e-10 |
| Eₐ | 0.2 | -3.6203726e-04 | -3.6203726e-04 | 1.000000003 | 1.39e-09 |
| Eₐ | 0.3 | -1.9716888e-03 | -1.9716888e-03 | 1.000000008 | 4.48e-09 |
| Eɡ | 0.02 | -1.3528262e-08 | -1.3528262e-08 | 0.999999999 | 4.41e-11 |
| Eɡ | 0.04 | -2.0958421e-07 | -2.0958421e-07 | 0.999999999 | 4.41e-11 |
| Eɡ | 0.08 | -3.1503495e-06 | -3.1503495e-06 | 0.999999999 | 1.70e-10 |
| Eɡ | 0.12 | -1.5024456e-05 | -1.5024456e-05 | 1.000000000 | 3.97e-10 |
| Eɡ | 0.16 | -4.4857735e-05 | -4.4857735e-05 | 1.000000000 | 7.46e-10 |
| Eɡ | 0.2 | -1.0374875e-04 | -1.0374875e-04 | 1.000000001 | 1.26e-09 |
| Eɡ | 0.3 | -4.6455254e-04 | -4.6455254e-04 | 1.000000003 | 3.72e-09 |
| D | 0.05 | -3.3156225e-09 | -3.3156225e-09 | 1.000000013 | 1.36e-10 |
| D | 0.1 | -1.9842755e-07 | -1.9842755e-07 | 1.000000001 | 5.97e-10 |
| D | 0.15 | -2.1451533e-06 | -2.1451533e-06 | 1.000000002 | 1.58e-09 |
| D | 0.2 | -1.1607133e-05 | -1.1607133e-05 | 1.000000004 | 3.55e-09 |
| D | 0.3 | -1.2796178e-04 | -1.2796178e-04 | 1.000000011 | 1.69e-08 |
| P | 0.05 | -1.6334040e-17 | 0 | — | 5.06e-11 |
| P | 0.15 | -1.6213879e-16 | 0 | — | 5.04e-10 |
| P | 0.3 | -9.0017922e-16 | 0 | — | 2.84e-09 |

**Physical interpretation and limits.** The exponential-axis quartic approximation first misses the resummed coefficient by more than 1% at ε=.12, and by 12.36% at .3. Including the known ε⁶ term reduces the .3 discrepancy to 0.707%. The generic-direction leading quartic already differs by 3.35% at .02 and 52.36% at .3. The delayed leading expression −0.2304ε⁶ differs by 8.58% at .05 and 31.26% at .3; using γ(A₁²−A₂²) instead reproduces the thermal extraction. Its quartic term vanishes exactly, and the independent small-source expansion begins at ε⁶. See [source-truncation diagnostic](diagnostics/source_truncation.png).

For t³, exact Wolfram checks give spectrum (1,2), ordinary projected cubic 2/(5√3)≠0 and covariant Γ=0. Its null results test the connection cancellation in a nontrivial geometry. An apparent leading ϑ⁵log²ϑ coefficient −1.36e−11 occurs at axis ε=.3 in the restricted fit. Adding subleading cubic logarithms changes it substantially; the extended envelope includes zero. No robust extra leading logarithm is resolved. Higher-log-power identifiability limits the error assessment. The evidence supports the proposed coefficient in the tested range, without establishing a general resummation theorem.

**Reproduction.** Run `python regenerate.py`; completed points are reused from fsynced per-source JSONL checkpoints. Add `--checks-only` to regenerate fits, CSVs and diagnostics from saved data. This entry point works without changing Windows script-execution policy. Decimal strings preserve working precision; binary64 is used only for diagnostic plotting. [ARTIFACTS.md](ARTIFACTS.md) lists scripts, Wolfram commands, data and SHA-256 hashes. Original manuscripts and the earlier prototype were not modified.
