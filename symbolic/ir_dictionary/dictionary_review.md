# Independent T2/T3 normalization review

All proposed coefficients pass the review. This supplements `dictionary_derivation.md`; it does not change the dictionary.

## T2 residue

Reflection and duplication give, away from the half-integer poles,
\[
\mathcal R(c)=\tan(\pi c)\,
\frac{\Gamma_{\!E}(c+1)^2}{2^{2c+1}\Gamma_{\!E}(c+\tfrac12)\Gamma_{\!E}(c+\tfrac32)}.
\]
Thus for integer \(n\ge0\),
\[
\mathcal R'(n)=\frac{4^n}{(2n+1)\binom{2n}{n}^2}.
\]
Set \(n=2m\), \(\nu=n+\delta\), \(d=n(n+1)-\nu(\nu+1)=-(2n+1)\delta-\delta^2\). A resonant forcing \((2n+1)\Gamma\) induces homogeneous amplitude \((2n+1)\Gamma/d\) up to a sign immaterial to its square and corrections vanishing with \(k\). Its response contribution is
\[
-\frac Q2(2\nu+1)\mathcal R(\nu)
\frac{(2n+1)^2\|\Gamma\|^2}{d^2}k^{2\nu+1}
=\frac{A_{-1}}\delta k^{2n+1+2\delta}+O(k^{2n+1}),
\quad A_{-1}=-\frac Q2(2n+1)\mathcal R'(n)\|\Gamma\|^2.
\]
At fixed \(k>0\), the horizon-regular, zero-outer-source inverse exists and is analytic in positive \(\nu(\nu+1)\); therefore its apparent detuning pole must cancel. The analytic term supplies \(-A_{-1}k^{2n+1}/\delta\). The remainder is
\[
2A_{-1}k^{2n+1}\log k
=-Q\left[\frac{4^m}{\binom{4m}{2m}}\right]^2
\|\Gamma\|^2k^{4m+1}\log k.
\]
This is a fast-channel quartic identity for positive integer \(m\). For \(m\ge2\), other allowed exchange channels can contribute to the same thermal power. The term cancelling the pole should be described as an analytic term of the complete forced/matched problem, without implying that an arbitrary UV counterterm is freely chosen to enforce the answer.

## T3 entropy, poles, and the geometry check

At quadratic source order, for fixed \(c>0\) neither integer nor half-integer,
\[
F_{\rm IR}=-\frac Q2(2c+1)\mathcal R(c)|A_c|^2\vartheta^{2c+1},
\qquad
S_{\rm IR}=\pi Q^2(2c+1)^2\mathcal R(c)|A_c|^2\vartheta^{2c}.
\]
Differentiation includes \(d\vartheta/dT=2\pi Q\). In particular the entropy factor is \((2c+1)^2\). Exact small-\(c\) expansion is
\[
\mathcal R(c)=c+(\log4-2)c^2+O(c^3),\qquad
S_{\rm IR}=\pi Q^2|A_c|^2[c+O(c^2)]\vartheta^{2c}.
\]
Keep the exponent unexpanded if \(c|\log\vartheta|\) is not small. Taking \(c=0\) at this linear level does not itself produce the quartic-lifted marginal logarithm; that requires the nonlinear radial analysis.

For \(c>0\), \(\operatorname{sgn}\mathcal R(c)=\operatorname{sgn}\tan\pi c\). Positive intervals in \((0,3)\) are \((0,1/2),(1,3/2),(2,5/2)\); negative intervals are \((1/2,1),(3/2,2),(5/2,3)\). At integers there is a simple zero. At half-integers there is a simple pole that cancels an analytic thermal coefficient. The finite limits give
\[
F_{\log}=Q|A_c|^2\,a_c\,\vartheta^{2c+1}\log\vartheta,
\quad(a_{1/2},a_{3/2},a_{5/2})=
\left(\frac18,\frac9{128},\frac{225}{8192}\right).
\]
Changing the log scale changes an analytic term at the same power, not \(a_c\). The sign table concerns the isolated nonanalytic contribution; it does not determine the sign of total entropy or total heat capacity.

`linear_check.py` was independently read against the compact radial equations. Its outer slope
\(g_2'(1)=[(1-k^2)h'(1)^2-c(c+1)]/2\)
follows from the constraint, while \(g_2''=-h'^2\) determines the horizon value. The second horizon expression tests the same constraint after integrating the focusing equation. Since
\[
S_0=\pi Q^2\frac{1+k}{1-k},\quad
\frac{\vartheta_0'}{\vartheta_0}=
\frac{1-2k}{k(1-k^2)},\quad
\delta k\big|_{T}=2\frac{\vartheta_0}{\vartheta_0'}g_2(k),
\]
the fixed-temperature area correction is indeed
\[
S_2\big|_T=\frac{2S_0g_2(k)}{1-2k}.
\]
This agrees with the factor implemented in the script. The other route differentiates the exact source-work free energy \(F_2=\tfrac12Q\sqrt{1-k^2}h'(1)\), so the comparisons are an independent metric-versus-work check, not a repeated evaluation of one formula. `linear_check.json` reports agreement below \(2\times10^{-59}\) relative error at 60-digit working precision for five positive noninteger exponents, with constraint errors below \(3\times10^{-61}\).

## Exact supplementary Wolfram checks

Wolfram Language checked
`FullSimplify[FunctionExpand[Pi pref[n]/(4^n/((2n+1) Binomial[2n,n]^2))], Assumptions->Element[n,Integers]&&n>=0]`, obtaining `1`, where
`pref[c_]:=Gamma[c+1]^2/(2^(2c+1) Gamma[c+1/2] Gamma[c+3/2])`.
It also returned `{1/8,9/128,225/8192}` for `(2c+1)pref[c]/Pi` at the three half-integers, and `c+(Log[4]-2)c^2+O[c]^3` for `Series[Tan[Pi c]pref[c],{c,0,2}]`. An initial direct-gamma limit call emitted intermediate pole warnings but returned the same values; the reflection-form rerun above is regular and warning-free.
