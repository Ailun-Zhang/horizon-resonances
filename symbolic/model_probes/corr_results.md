# Perturbative corrections and exact protection checks (2026-11-03)

All calculations below use the question's normalization. The corrected prepotential is
\(F=-D(X)/X^0+i\epsilon(X^0)^2\), hence
\[
K=-\log(8D(y)-4\epsilon),\quad
W=q_0+q_at^a+p^aD_a(t)-p^0D(t)-2i\epsilon p^0,
\quad g_{a\bar b}=\tfrac14K_{y^ay^b}.
\]
The physical region requires a positive logarithm argument and positive definite metric. Every series below assumes sufficiently small \(|\epsilon|/D(y_0)\). Charges are fixed while the attractor moves. The exact symbolic results were obtained in a dedicated Wolfram Language session and reproduced independently with SymPy derivatives and mpmath roots/eigensystems.

## First-order correction results

Notation: \(s\) is the common radial multiplier of the indicated magnetic-charge vector. An omitted term is \(O(\epsilon^2)\). For spectra which leave \(1,2\), the **continued contraction** means contraction onto the eigenvectors continuously connected to the classical slow and fast spaces; it is not an actual resonance tensor. The genuine \(E_1,E_2\) of the question must be selected at the corrected eigenvalues.

| Model/charges | Branch and point | \(Q^2\) | Exponents | Cubic contraction and minimum |
|---|---|---|---|---|
| \(t^3\), \(p^1=1,q_0=-1\) | BPS, \(x=0,y=1+\epsilon\) | \(2+\epsilon\) | \(1,1\), exactly by BPS identity | \(E_2=0\); strict minimum |
| \(t^3\), \(p^1=q_0=1\) | non-BPS \(Z\ne0\), \(x=0,y=1-2\epsilon\) | \(2-7\epsilon/2\) | \(1-5\epsilon/2,\;2-3\epsilon/2\) | Continued covariant and ordinary fast-slow-slow contractions are identically zero by reflection; strict minimum for small either sign |
| \(st^2\), \(d_{122}=1,p=(2,1),q_0=-1\) | BPS, \(x=0,y=(2,1)(1+\epsilon)\) | \(2+\epsilon\) | \(1^{\times4}\), exactly | \(E_2=0\); strict minimum |
| Same \(st^2\), \(q_0=+1\) | non-BPS \(Z\ne0\), \(x=0,y=(2,1)(1-2\epsilon)\) | \(2-7\epsilon/2\) | For \(\epsilon<0\): \(-3\epsilon/2,1-\epsilon,1-5\epsilon/2,2-3\epsilon/2\) | Continued fast-slow-slow contractions exactly zero. Strict minimum for small \(\epsilon<0\); **saddle for \(\epsilon>0\)** because \(h_{\rm formerly\ flat}=-3\epsilon/2\), which has no admissible \(c\ge0\) |
| \(st^2\), \(p=(-2,1),q_0=1\) | non-BPS \(Z=0\), \(x=0,y=(2,1-\epsilon)\) | \(2-\epsilon\) | \(1,1,1-\epsilon,1-3\epsilon\) | No fast eigenspace near this point; strict minimum for small either sign |
| \(t^3\), \(q_0=p^0=1\) | non-BPS \(Z\ne0\), \(x=-3\epsilon/4,y=1-\epsilon/12\) | \(1+O(\epsilon^2)\) | \(1+O(\epsilon^2),2-3\epsilon\) | Continued covariant contraction \(0+O(\epsilon^2)\), ordinary \((2-11\epsilon)/(5\sqrt3)\); strict minimum |

The corrected \(st^2\) zero-central-charge branch exists exactly near the stated point:
\[
y_2^3-y_2+2\epsilon=0,\qquad y_1=(1+y_2^2)/y_2,\qquad W=0.
\]
For example, the exact first-order non-BPS \(st^2\) eigenvalues of \(H\) are
\(\{-3\epsilon/2,2-3\epsilon,2-15\epsilon/2,6-15\epsilon/2\}\).

The generic \(t^3\) vector \((q_0,q_1,p^0,p^1)=(1,7/10,3/10,1)\) provides a useful contrast. At \(\epsilon=0\),
\[
(x_0,y_0)=(-0.0707388573666381,0.956008388299360),\quad Q_0^2=2.08120691480262.
\]
Independent 80-digit numerics give
\[
\begin{aligned}
x_*&=x_0-0.245406043306557\epsilon+O(\epsilon^2),\\
y_*&=y_0-2.11965117815787\epsilon+O(\epsilon^2),\\
c_{\rm slow}&=1-2.8126462640305073\epsilon+O(\epsilon^2),\\
c_{\rm fast}&=2-1.7459050806199722\epsilon+O(\epsilon^2),\\
\|\Gamma_{\rm continued}\|&=0.3576263135939958|\epsilon|+O(\epsilon^2).
\end{aligned}
\]
The ordinary norm starts at \(0.0423831367358557\) with derivative \(0.4688804881654703\). Thus the correction can generate a nonzero cubic contraction, but these charges **do not retain a genuine (1,2) resonance**. Central differences with steps \(10^{-8}\) and \(10^{-12}\) agree in the quoted exponent derivatives within \(8\times10^{-15}\), and in the norm coefficient within \(2.1\times10^{-15}\). At \(\epsilon=0\) the independently computed covariant norm was \(3.65\times10^{-80}\). These numerical derivative coefficients are not asserted as exact algebraic constants.

## Exact protection: reflection and aligned arbitrary cubics

A general elementary protection statement is: if a target-space isometry fixes the critical point, preserves the fixed-charge potential, acts as \(+1\) on \(E_1\), and as \(-1\) on \(E_2\), then \(\Gamma=0\). Invariance of \(\nabla^3V(w,u,v)\) equates it to its negative.

For any real homogeneous cubic with \(D>0,g>0\), the aligned D0-D4 non-BPS point is
\(x=0,y=s p\), \(s=\sqrt{q_0/D(p)}\), assuming \(q_0/D(p)>0\). Its blocks are
\[
H_{yy}=2I_n,\qquad H_{xx}=6P_y,\qquad
P_y(w)=y\,D_a(y)w^a/(3D(y)).
\]
Consequently \(E_1\) is the full dilaton space, \(E_2\) the radial axion, and the remaining \(n-1\) axions have zero Hessian eigenvalue. Reflection \(x\mapsto-x\) proves covariant protection, and the ordinary comparison is also zero in these coordinates. This proof does not require a symmetric target space. The same reflection persists for \(+i\epsilon\), explaining the zero continued contraction in the axion-free corrected examples.

The exact check extends to a genuinely nonsymmetric, fully charged aligned family. Normalize locally
\[
D=y_1^3-y_1\sum_{a>1}y_a^2+C(y_2,\ldots,y_n),\quad
x=0,\ y=(1,0,\ldots),
\]
where \(C\) is an arbitrary real homogeneous cubic. Choose
\[
q_0=\frac{1+3v^2}{1-v^2},\quad q_1=3v,\quad
p^0=\frac{v(3+v^2)}{1-v^2},\quad p^1=1,
\]
and zero transverse charges, for real \(v\ne\pm1\). Then
\[
Q^2=\frac{2(1+v^2)^3}{(1-v^2)^2},\qquad
c=\{0^{n-1},1^n,2\},\qquad
\Gamma_{\rm cov}=0,
\]
while the ordinary projection in orthonormal bases is
\[
\Gamma_{\rm ord}=-\frac{4v}{5\sqrt3(1+v^2)}I_n,\qquad
\|\Gamma_{\rm ord}\|=\frac{4\sqrt n|v|}{5\sqrt3(1+v^2)}.
\]
The two-modulus result with arbitrary \(C=\kappa y_2^3\) and arbitrary \(v\) was checked exactly in Wolfram. The extension in \(n\) follows because the Hessian and all third derivatives with one radial index depend only on the radial and quadratic-shape terms of \(D\); arbitrary \(C\) contributes only all-shape cubic data. The fast vector is radial. This is an aligned-family statement, not a classification of all generic-charge critical points. Hessian zero modes in nonsymmetric models still require nonlinear stability analysis.

## A stronger binary-family identity and a tuned partial resonance

For \(D=y_1^3-y_1y_2^2+\kappa y_2^3\), at the same regular point, let \(r\ne0,v\in\mathbb R\) and
\[
\kappa=\frac{8r^2-3}{9r},\quad c_0=\frac{3-4r^2}{3r},\quad
D_1W=r(1+iv),\ D_2W=1+iv,\quad
W=\frac{ic_0(1+iv)^3}{2(1+v^2)}.
\]
Write \(W=U+iB\). The corresponding real charges are
\[
(q_0,q_1,q_2;p^0,p^1,p^2)=
\left(\frac{rv}{2}+\frac U4,\frac{3B-2r}{4},1;
\frac{B+2r}{4},\frac{rv}{6}-\frac U4,-\frac v2\right).
\]
Direct differentiation verifies \(\partial V=0\) and
\[
Q^2=\frac{(3+8r^2)^2(1+v^2)}{288r^2},\quad
u=\frac{2}{\sqrt3(1+v^2)}(2v,0,v^2-1,0),\quad
Hu=2u,
\]
\[
\boxed{\frac{G^{-1}\nabla^3V(\cdot,u,u)}{20Q^2}=-\frac4{5\sqrt3}u.}
\]
Every identity here is exact, including the tensor identity. Whenever \(E_1=\mathrm{span}(u)\), its square therefore has no projection onto **any different eigenspace**, including an accidentally tuned \(E_2\). This parameterization is a verified family; a complete classification of every binary-cubic critical point is not claimed.

A particularly simple strict minimum in this family has
\[
D=y_1^3-y_1y_2^2-\frac{\sqrt{66}}9y_2^3,\quad
t=(i,0),\quad
(q_0,q_1,q_2;p^0,p^1,p^2)=
(0,\sqrt{66}/8,1;3\sqrt2/8,0,0).
\]
Here \(D=1\), \(G=\operatorname{diag}(3/4,1/2,3/4,1/2)\), \(Q^2=9/16\), and
\[
h=\{h_-,2,6,h_+\},\quad
h_\pm=\frac{15+\sqrt{33}\pm\sqrt{282+22\sqrt{33}}}{6},
\]
\[
c\simeq\{0.0825431599570290,1,2,2.15998076728009\},\qquad
\|\Gamma\|_{\rm cov}=\|\Gamma\|_{\rm ord}=0\quad\text{exactly}.
\]
The point is inside a local positive-metric region; \(y_2=0\) is not a metric/volume boundary in these coordinates. No Calabi-Yau realization of this chosen cubic is asserted. Thus an exact partial integer resonance can coexist with other noninteger modes and remain protected.

## Scope, branch obstruction, and literature

At a regular non-BPS \(Z=0\) point the special-geometry attractor equation requires
\(d_{abc}z^bz^c=0\) for nonzero \(z^a=g^{a\bar b}\overline{D_bZ}\). Euler homogeneity then gives \(D(z)=0\): the complex projective cubic must be singular. This is a necessary condition, not a sufficient attractor-existence theorem. It rules out this branch for smooth projective binary/ternary cubics.

Fake first-order equations alone do not imply analytic horizons. The applicable source is [Ceresole–Dall'Agata, hep-th/0702088](https://arxiv.org/abs/hep-th/0702088). For STU, [Gimon–Larsen–Simón, arXiv:0710.4967, §§4.2–4.3](https://arxiv.org/html/0710.4967) give explicit seed solutions and duality generation: regular nonzero radicands and denominators yield analytic near-horizon expansions. Their discussion expressly distinguishes the generic non-BPS full flow from a simple BPS sign flip. A conditional theorem is valid: analytic extremal exteriors for an open set of slow amplitudes force the quadratic resonant tensor to vanish. That openness and global existence must be proved in the theory under study.

Positive semidefinite Hessians do not establish nonlinear minima. [Nampuri–Tripathy–Trivedi, arXiv:0705.4554](https://arxiv.org/abs/0705.4554) specifically require quartic analysis of D0-D4 massless directions. The aligned proof above certifies resonance protection and the Hessian spectrum, not generic nonlinear stability.

## Artifacts and rerunning

All paths are in this folder. Core results:

- `corr_alpha.wl` → `corr_wolfram.log`: exact corrected spectra, first-order D0-D6 connection cancellation, and seven exact checks, all `True`.
- `corr_protection.wl` → `corr_protection.log`: exact arbitrary-\(\kappa,v\) aligned calculation, unaligned tensor identity, and tuned partial-resonance example.
- `corr_alpha.py` → `corr_numeric.json`, `corr_numeric.log`: independent 70-digit roots and exact symbolic derivatives for seven corrected examples at \(\epsilon=0,\pm10^{-5}\); largest gradient residual \(1.84\times10^{-68}\).
- `corr_generic.py` → `corr_generic.json`, `corr_generic.log`: 80-digit generic-charge first-order coefficients and two-step convergence check.
- `corr_resonance_independent.py` → `corr_resonance_independent.json`, `corr_resonance_independent.log`: independent 80-digit verification of the strict nonsymmetric binary example in `survey_other.json`; the universal slow square projects onto all other modes below \(8\times10^{-77}\).
- `corr_resonance_scan.py` → matching `.json`, `.log`: exploratory cubic continuation, ending when Newton became ill-conditioned near a degenerating branch; no crossing established by this scan.
- `corr_resonance_charge_scan.py` → matching `.json`, `.log`: exploratory fixed-point charge continuation; no nonzero resonant example found. These two scans use `survey_core.py`; the independent verification does not.
- `corr_checkpoint.json`: local execution checkpoint. `corr_results.md`: this supplemental report.

For Wolfram, run `Get["<absolute path>/corr_alpha.wl"]` and `Get["<absolute path>/corr_protection.wl"]` in a Wolfram Language kernel, or use `wolfram -script <file>`. For Python, use `python <script.py>` from this folder; redirect stdout to the indicated `.log` if desired. SymPy 1.14.0 and mpmath 1.4.1 were used. The exact zero claims are those supported by the Wolfram identities/reflection proofs; small numeric residuals are reported separately.
