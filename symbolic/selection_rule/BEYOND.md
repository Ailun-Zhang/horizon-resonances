# Beyond the aligned branch: exact results and limits

2026-11-03. All files below were created in this working directory; prior evidence was read only. The prior binary example was used as a locator and then independently reconstructed. The ternary counterexample, the all-phase correction formula, and the fifth-jet example were derived here. No Calabi–Yau realization or charge quantization is claimed.

## 1. Exact nonsymmetric cubic counterexample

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

## 2. General special geometry needs the fifth prepotential jet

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

## 3. Imaginary constant correction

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

## Artifacts and rerun commands

- `beyond_exact.wl` → `beyond_wolfram.log`: official Wolfram symbolic construction; five cubic checks, three constant-correction checks, and four fifth-jet checks all `True`.
- `beyond_counterexample.py` → `beyond_counterexample.json`, `beyond_counterexample.log`: independent exact six-dimensional algebraic Taylor calculation.
- `beyond_alpha_and_jet.py` → `beyond_alpha_and_jet.json`, `beyond_alpha_and_jet.log`: independent SymPy phase-complete correction and general-prepotential verification.
- `beyond_alpha_tuned.py` → `beyond_alpha_tuned.json`, `beyond_alpha_tuned.log`: exact fixed-cubic first-order obstruction. Imports and reruns the counterexample baseline.

Run Python scripts from this directory using `python <script>`. Run Wolfram with `Get["<absolute path>/beyond_exact.wl"]`, or `wolfram -script beyond_exact.wl`. Hashes are recorded in `ARTIFACTS.md`.

## Remaining scope

The exact ternary counterexample settles the existence question away from alignment; no finite numerical scan is being promoted to a no-go theorem. It does not classify all cubic branches. The fifth-jet example proves failure of a general-prepotential protection theorem. The imaginary-constant analysis excludes the stated aligned continuation and one explicitly specified nonaligned continuation; an exhaustive search for corrected exact resonances remains undone.
