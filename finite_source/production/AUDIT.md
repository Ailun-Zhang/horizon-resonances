# Independent mathematical and shooting audit

This audit is part of the fixed-source numerical experiment dated 2026-11-03.
The specified model equations are the authority; symbolic checks use Wolfram
Language. The independent thermal reference implementation is
`wolfram_check.wl`; exact checks are in `audit.wl`.

## Horizon expansion

Write \(h=g(k)\), \(p=g'(k)\), \(a^i=\phi^{i\prime}(k)\),
\(W^i=G^{ij}\partial_jv\), and \(\mathcal C^i{}_{jk}\) for the target connection.
For real regular data with \(k>0\) and \(h>0\),

\[
a=\frac{W}{4kh^2},\qquad p=\frac{h^2-v}{2kh},\qquad
g''(k)=-h\,G(a,a).
\]

Differentiating the scalar equation once at the horizon gives

\[
\phi''(k)=\frac{(\partial W)a/(2h^2)-Wp/h^3-2a
 -2k\mathcal C(a,a)}{4k}.
\]

Equivalently, its covariant form is

\[
D_u\phi'(k)=\frac{\nabla_aW/(2h^2)-Wp/h^3-2a}{4k}.
\]

The independent shooting code starts both fields and derivatives using this
second-order Taylor expansion at \(u=k+k10^{-d}\). The omitted field term is
third order in the offset and the omitted derivative term is second order;
actual convergence, rather than formal order, determines reliability.

## Thermodynamic and resonance checks

At fixed source, \(T=\vartheta/(2\pi Q)\) implies

\[
S_{\log}=-2\pi Q C_F[5\vartheta^4\log\vartheta+\vartheta^4],
\qquad C_S=-10\pi Q C_F.
\]

Thus \(Q=1\) and the proposed \(C_F=-4\|\Gamma(A,A)\|^2/9\)
give \(C_S=40\pi\|\Gamma(A,A)\|^2/9\) at finite source, with an additional
analytic \(-2\pi C_F\vartheta^4\) term. This is an exact differentiation
identity, conditional on the stated expansion; it is not a separate proof of
the conjectured coefficient.

With \(q(k)=g'(1;k)\), \(h(k)=g_h(k)\),

\[
S\vartheta=\frac{\pi k}{\sqrt{1-k^2}},\qquad
\frac{dM}{dk}-T\frac{dS}{dk}
=\frac{k}{\sqrt{1-k^2}}\left(q-\frac{h'}h\right)
-\sqrt{1-k^2}\,q'.
\]

Hence the fixed-source first law is equivalent to
\(q'=k(q-h'/h)/(1-k^2)\). It must be checked along the numerical family;
the algebraic identity alone does not establish that check.

For the protected model, at \((x,y)=(0,1)\) the exact Wolfram checks return
\((G^{-1}\nabla^2v)/2=\operatorname{diag}(2,6)\), so the regular exponents
are \((1,2)\). With orthonormal vectors \(e_x=e_y=2/\sqrt3\) in the
coordinate directions, the ordinary projected cubic is
\(e_x^2e_yv_{xxy}/20=2/(5\sqrt3)\), while
\(e_x^2e_y\nabla_y\nabla_x\nabla_xv/20=0\).
The nonzero target coefficients are
\(\mathcal C^x{}_{xy}=\mathcal C^x{}_{yx}=-1/y\),
\(\mathcal C^y{}_{xx}=1/y\), and \(\mathcal C^y{}_{yy}=-1/y\).

For the exponential model, \(v_{xxy}/20=2\sqrt3/5\). For the delayed
model, \(v_{x_1x_1y}/20=\gamma\) and
\(v_{x_2x_2y}/20=-\gamma\). Its exact extremal gradient flow satisfies
\(d\phi/d\log z=\nabla w/w\), because
\(w=g-ug'\), \(ug\phi'=\nabla w\), and \(z=u/g\).
For sources \((\epsilon,\epsilon,0)\), perturbing this first-order flow gives
\(A_1=\epsilon-3\lambda\epsilon^2+O(\epsilon^3)\) and
\(A_2=\epsilon+O(\epsilon^3)\). Therefore
\(\Gamma(A,A)=-6\gamma\lambda\epsilon^3+O(\epsilon^4)\) and
\(C_F=-(4/9)(6\gamma\lambda)^2\epsilon^6+O(\epsilon^7)\), as proposed.

## Independent thermal checks (completed)

The tightened reference at \(k=0.05\), source \((0.1,0)\), WP 80,
accuracy/precision goals 50, offset \(k10^{-25}\), gives

```
F = 0.98123332415335999552138436337855768929265159152010270168456644
S = 3.47402271069960658958483908351341995290173932027610242077874129
```

The initial reference agreed with the independently implemented 60-node
production collocation result to about 40 decimal places. The prototype value supplied for orientation
differs by approximately \(2.5\times10^{-17}\) in F. Its stated precision is
therefore not a valid production reference.

At \(k=0.001\), source \((0.1,0)\), WP 85, goals 52, offset \(k10^{-26}\):

```
F = 1.00450654219282820242473769079223169810124515716644078401649237
S = 3.14791367778273528979728562602162944291813075288487550015477205
```

The following comparisons separate precision, integration tolerances, and
horizon offset. `WP/goal/d` denotes working precision, equal accuracy and
precision goals, and relative offset \(10^{-d}\). Values in the table are
absolute differences, not rigorous interval bounds.

| k | Comparison | \(|\Delta F|\) | \(|\Delta S|\) |
|---|---|---:|---:|
| .05 | 65/38/20 versus 80/50/25 | 3.73e-41 | 1.55e-42 |
| .001 | 70/42/22 versus 85/52/26 | 3.57e-45 | 3.56e-48 |
| .05 | offset d=12 versus d=25; WP80, goal50 | 9.38e-33 | 6.21e-32 |
| .05 | offset d=18 versus d=25; WP80, goal50 | 9.38e-45 | 6.21e-44 |
| .05 | goal40 versus goal50; WP80, d25 | 3.79e-43 | 1.63e-44 |
| .05 | WP80 versus WP95; goal50, d25 | unresolved below 1e-80 | unresolved below 1e-79 |

Constraint residuals sampled at 21 actual integration mesh nodes are 7.81e-53
and 8.09e-55 for the tightened \(k=.05\) and \(k=.001\) points. These results
support at least 35 reliable digits in F and S at the checked points; they do
not establish the entire source/temperature scan. The low-offset d=12 point
alone remains better than the requested 1e-28 absolute accuracy, and the
offset sequence exhibits the expected quadratic truncation error from the
omitted term in the initial g' data.

Default dense interpolation in NDSolve extrapolation initially gave an interior
constraint diagnostic of only 3.6e-14 despite the endpoint agreement. An
`InterpolationOrder -> All` attempt exceeded its 180 s time limit without a
result. The final implementation instead evaluates the constraint at actual
integration mesh nodes; arbitrary default dense-output samples should not be
used as high-precision diagnostics. The `NDSolve::precw` warning arises from
cancellation in the horizon Taylor coefficients (remaining precision still
exceeds the requested integration goals); independent precision and offset
checks quantify its effect. Eight completed references are saved in
`validation_wolfram.jsonl`, and the exact symbolic outputs and numerical
differences are saved in `audit_results.json`. The stored decimal strings
retain Wolfram precision annotations and must be parsed accordingly.

## Independent extraction audit

`audit_fit.json` freezes the 48-point `exp_axis_0.02.jsonl` snapshot, its SHA-256,
the tested fit configurations, and an independent mpmath QR result. The primary
code was reviewed without changing it. The entropy conversion described below
was subsequently corrected in the production code.

For analytic degree 19, logarithms through order 8 with powers 1 and 2, and
window [0.001,0.02], the normalized design has 31 rows and 27 columns. A
separate 160-digit Householder QR calculation, including an independently
computed RN subtraction, gives

```
C_QR = -3.415351182597188303775686444853088278415289572536245849083650586...e-8
```

This matches all 60 stored digits from FLINT's normal-equation solve. The
remaining 5.86e-69 difference is output rounding. The QR-derived coefficient
functional has L1 norm 8.25056696773215288424342251163276e29, and it reproduces
the target basis coefficient with maximum error 1.22e-132. The linear system
is therefore solved adequately at this precision; this does not certify the
asymptotic model or the input solutions.

The appropriate numerical-error propagation is
\(|\delta C|\leq\sum_i|w_i|\eta_i\), conditional on actual bounds
\(|\delta F_i|\leq\eta_i\). For a uniform bound this becomes
\(\|w\|_1\eta\). Constraint and first-law residuals are useful acceptance
tests but are not, by themselves, such absolute error bounds. Grid/precision
differences or independent solutions should support the chosen \(\eta\).
The production convention `L1_gain * 1e-48` is explicitly conditional and
must remain described that way. Statistical regression errors based on the
tiny residual RMS would be misleading for these deterministic data.

There is visible truncation bias even when the channels agree. At degree 19,
logarithms through 8, window [0.001,0.03], F gives -3.41535571495e-8 and S gives
-3.41535624204e-8. Raising the lower cutoff to 0.0015 shifts them to
-3.41537071029e-8 and -3.41537505978e-8. Thus F/S agreement alone does not
measure the common bias. Increasing the analytic degree and logarithm cutoff
gives a better plateau: degree 25/log9/window .04 gives -3.41535090912073e-8,
degree 27/log9/window .05 gives -3.41535090939146e-8, and degree 27/log9/window
.06 gives -3.41535090824754e-8. Adding log10 shifts the latter family by roughly
1e-16 in C. These are empirical stability checks, not a remainder theorem.

If a free leading log-squared coefficient is fitted,
\(F\supset\vartheta^5(C_1\log\vartheta+C_2\log^2\vartheta)\), then

\[
S\supset-2\pi\vartheta^4[
(5C_1+2C_2)\log\vartheta+5C_2\log^2\vartheta+C_1].
\]

Consequently the entropy estimate of \(C_1\) is
\(-S_{\log}/(10\pi)-(2/5)C_2\); its regression weights must include the same
linear combination. The original diagnostic omitted this correction; both
the coefficient and its weights were then corrected in `extraction.py`.
The baseline fits with no leading log-squared term were unaffected. Free
leading-log-squared estimates shrink substantially as the analytic basis is
improved and do not provide stable evidence for a nonzero new term.

The final `FIT_PROTOCOL.md` and `summarize.py` were reviewed. Their retained
family and two-times-maximum-deviation envelope are coherent as an empirical
protocol chosen on the first source and then held fixed. One material limit
remains: the retained family truncates logarithm powers at two. Stress fits
allowing powers through three at orders 6--9 give C_F values
-3.415429816e-8 (degree25/window .06), -3.415378671e-8 (degree27/window .07),
and -3.415367429e-8 (degree29/window .09). Their F/S disagreement and drift
show no stable alternative plateau; their F noise gains are approximately
1e36. They should not replace the primary estimate. They do show that the
narrow retained-family envelope is not an exclusion of all higher-log-power
common bias. The reported accuracy must remain conditional on the retained
asymptotic family, or a separate broader stress-test bound must be reported.

The final uncertainty decision incorporates the three log-power-three stress
fits in a broader envelope and preserves the original core envelope
separately. This resolves their exclusion from the reported empirical error;
it still does not make the envelope a rigorous asymptotic bound.

The most strongly amplified retained stress fit was independently checked as
well: analytic degree 29, logarithm powers through three at orders 6--9,
window [0.001,0.09], 46 rows and 43 columns. A 180-digit mpmath QR solve gives
\(C=-3.415367428838766826789974826556905418582473601269950285157958545
\ldots\times10^{-8}\), agreeing with the 160-digit FLINT result through all
60 stored significant digits. Its coefficient functional has L1 norm
1.921214306548581046154644550340602e36 and basis-reproduction error 2.73e-146.
Thus arithmetic loss in normal equations is not the cause of the stress-fit
drift. `audit_fit.json` records this check under
`QR_high_log_power_validation`; the baseline QR reproduction source is
included as `reproduce_qr_python` and operates on the frozen snapshot.
