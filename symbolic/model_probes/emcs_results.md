# Circle-reduced five-dimensional EM-CS: exact reduction and resonance exclusion

Date: 2026-11-03. This is the EM-CS subtask evidence file, not the final combined report.

**Result.** This natural one-parameter deformation does produce noninteger horizon exponents at generic fixed charges when the CS coupling leaves its supergravity value. Its cubic coupling between the two continuously identified modes also becomes nonzero. However, it does **not** give a nonzero nonlinear (1,2) resonance: exact algebra classifies every regular two-scalar attractor with exponents exactly (1,2), and its covariant resonance tensor vanishes in every case. This conclusion covers all real CS couplings and real charges, with positive circle radius; it is stronger than the numerical scan.

## Reduction and charges

Use precisely the five-dimensional normalization in [Horowitz and Santos, Eq. (4)](https://arxiv.org/html/2411.07295v2):

\[
I_5={1\over16\pi}\int\left[R*1-\frac12\hat F\wedge*\hat F
-{\lambda\over3\sqrt3}\hat A\wedge\hat F\wedge\hat F\right].
\]

Thus the component CS coefficient is \(-\lambda/(12\sqrt3)\), and \(\lambda=1\) is minimal supergravity. A spacelike circle reduction, including its Wilson-line scalar, is consistent for arbitrary \(\lambda\). The reduction ansatz and general axion-dependent CS terms agree with [Cremonini et al., Eqs. (11)–(12)](https://arxiv.org/html/2011.06083v2), after the following constant vector rescalings and sign convention:

\[
\eta=dz-\sqrt2 A^0,\qquad
d\hat s^2=y^{-1}ds_4^2+y^2\eta^2,\qquad
\hat A=\sqrt6 A^1+\sqrt3 x\eta,\quad y>0.
\]

In the usual KK variables, \(\phi=-\sqrt3\log y\), \(\chi=\sqrt3x\). The scalar metric in the question's \(-2G\) normalization is
\[
G={3\over4y^2}(dx^2+dy^2).
\]
Modulo an exact four-form, reduction of the CS term gives \(\lambda\mathcal R_{AB}F^A\wedge F^B\). The four-dimensional vector terms are \(-\tfrac12\mathcal I_{AB}F^A\cdot F^B+\tfrac\lambda2\mathcal R_{AB}F^A\cdot*F^B\), with
\[
\mathcal I=\begin{pmatrix}y^3+3x^2y&-3xy\\-3xy&3y\end{pmatrix},\qquad
\mathcal R=\begin{pmatrix}-2x^3&3x^2\\3x^2&-6x\end{pmatrix}.
\]
The symplectic charges are defined by the fluxes of \(F^A\) and \(\lambda\mathcal R_{AB}F^B-\mathcal I_{AB}*F^B\), respectively; this fixes the electric sign convention. Their ordering below is \((q_0,q_1,p^0,p^1)\): KK electric momentum/D0, five-dimensional electric/Page charge, KK monopole/D6, and five-dimensional magnetic charge, up to the displayed fixed vector rescalings. CS/Page shifts are included in the conserved electric charges.

At fixed charges the exact spherical potential is
\[
\boxed{
2V_\lambda=y^3(p^0)^2+3y(p^1-xp^0)^2+
{[q_0+xq_1+\lambda(3x^2p^1-x^3p^0)]^2\over y^3}
+{[q_1+\lambda(6xp^1-3x^2p^0)]^2\over3y}.}
\]
This follows either by eliminating the electric fields or from \(2V=p^T\mathcal Ip+(q-\lambda\mathcal Rp)^T\mathcal I^{-1}(q-\lambda\mathcal Rp)\). Wolfram `FullSimplify[V_lambda1-V_special_geometry]` gives **0** for \(F=-t^3\), \(t=x+iy\), \(K=-\log(8y^3)\), \(W=q_0+q_1t-p^0t^3+3p^1t^2\). The Python/SymPy implementation independently returns exactly zero.

## Exact subfamilies and general formula

For D0–D6, \(q_1=p^1=0\), \(q_0p^0\ne0\), the attractor is
\[
x_*=0,\quad y_*^3=|q_0/p^0|,\quad V_*=|q_0p^0|.
\]
For **every real \(\lambda\)** it is a strict local minimum with \((c_x,c_y)=(1,2)\). Exact covariant \(\Gamma=0\), whereas the ordinary projected norm is \(2/(5\sqrt3)=0.2309401076758503\). The \(\lambda\)-dependent \(xxx\) coupling is nonzero, but it is a slow-slow-slow coupling, not the requested resonance.

For D0–D4, \(q_1=p^0=0\), set \(s=\operatorname{sgn}(q_0p^1)\). Then
\[
x_*=0,\quad y_*^2=|q_0/p^1|,\quad h_y=2,\quad h_x=4\lambda^2+2s\lambda.
\]
On stable branches, \(c_y=1\), \(c_x=(|4\lambda+s|-1)/2\). In particular for \(\lambda\ge0\), the continuation of the non-BPS branch \(s=+1\) has \(c_x=2\lambda\); the continuation of the BPS branch \(s=-1\), stable for \(\lambda\ge1/2\), has \(c_x=2\lambda-1\). When \(c_x=2\), parity in \(x\) makes both the covariant and ordinary fast-slow-slow contractions exactly zero. The BPS seed therefore supplies another integer pair at \(\lambda=3/2\), but no resonance. At \(\lambda=0\), D0–D4 has a flat axion.

For arbitrary charges, shift/scale isometries allow any regular attractor to be put at \((x,y)=(0,1)\), with transformed charges. At that point criticality is exactly
\[
q_1(q_0+2\lambda p^1)=3p^0p^1,\qquad
9[(p^0)^2+(p^1)^2-q_0^2]-q_1^2=0.
\]
Writing \(M=\partial\partial V\), its entries are
\[
\begin{aligned}
M_{xx}&=3(p^0)^2+12\lambda^2(p^1)^2+6\lambda p^1q_0-2\lambda p^0q_1+q_1^2,\\
M_{xy}&=-3p^0p^1-2\lambda p^1q_1-3q_0q_1,\\
M_{yy}&=3(p^0)^2+6q_0^2+q_1^2/3.
\end{aligned}
\]
Hence the exact spectrum, including charge dependence, is
\[
h_\pm={\operatorname{tr}M\pm\sqrt{(M_{xx}-M_{yy})^2+4M_{xy}^2}\over3V_*},\qquad
c_\pm={\sqrt{1+4h_\pm}-1\over2}.
\]
The canonical third covariant components are
\[
\begin{aligned}
T_{xxx}&=9p^0p^1-36\lambda^2p^0p^1-6\lambda p^0q_0+24\lambda p^1q_1+9q_0q_1,\\
T_{xxy}&=6(p^0)^2+12\lambda^2(p^1)^2-6\lambda p^1q_0-6q_0^2-2\lambda p^0q_1-4q_1^2/3,\\
T_{xyy}&=-9p^0p^1-2\lambda p^1q_1+3q_0q_1,\\
T_{yyy}&=12[(p^0)^2-q_0^2].
\end{aligned}
\]
These equations give the continued normalized cubic coefficient for any eigenvectors, but it is called \(\Gamma\) only when the eigenvalues are precisely 2 and 6.

## Exact exclusion of a nonzero (1,2) resonance

The scalar shift \(x\mapsto x+a\) acts on charges by
\[
p^1\mapsto p^1+ap^0,\quad
q_1\mapsto q_1-6\lambda ap^1-3\lambda a^2p^0,\quad
q_0\mapsto q_0-aq_1+3\lambda a^2p^1+\lambda a^3p^0.
\]
The dilation \((x,y)\mapsto s(x,y)\), \(s>0\), acts with charge weights
\((q_0,q_1,p^0,p^1)\mapsto(s^{3/2}q_0,s^{1/2}q_1,s^{-3/2}p^0,s^{-1/2}p^1)\). Wolfram verifies the exact covariance of \(V\) under each transformation. Thus the canonical point covers every interior attractor, without assuming a special charge vector.

At the canonical point \(H=2M/(3V_*)\). Requiring exactly \(\{h_-,h_+\}=\{2,6\}\) amounts to \(\operatorname{tr}M=12V_*\), \(\det M=27V_*^2\). If \(p^1\ne0\), normalize \(p^1=1\) by overall charge scaling. Exact `Eliminate` of the two critical equations and these two spectral equations gives
\[
(\lambda^2-1)(4\lambda^2-9)=0.
\]
`Reduce[...,Reals]` gives, at \(\lambda=3/2\), only \((q_0,q_1,p^0,p^1)=(-1,0,0,1)\); at \(-3/2\) only the electric-sign reversal. They are parity protected. If \(p^1=0\), set \(p^0=1\); `Reduce` gives D0–D6 at every \(\lambda\), or D2–D6 at \(\lambda=\pm1\). If both magnetic charges vanish the canonical critical equations force all charges to vanish, excluded by regularity.

At \(\lambda=1\), form the spectral projectors \(P_1=(6-H)/4\), \(P_2=(H-2)/4\). The numerator of
\(T_{ijk}T_{abc}(P_2)_{ia}(P_1)_{jb}(P_1)_{kc}\) reduces to **exactly zero** modulo the critical and (2,6) spectral ideal. This is the squared Frobenius norm up to positive powers of \(G\), \(V_*\). The \(\lambda=-1\) case follows by electric-charge reversal. D0–D6 has \(T_{yxx}=0\) directly. All cases therefore have \(\Gamma=0\). Shift/scale orbits can have all four charges nonzero; the statement concerns all charges, not just sparse representatives.

One diagnostic identity explains why the integer spectrum is nongeneric away from supergravity:
\[
\det(M-3V_*1)\equiv48(\lambda^2-1)p^0(p^1)^2(3p^0-\lambda q_1)
\]
modulo the critical equations. Thus even the \(c=1\) eigenvalue is generally lost.

## Numerical scan and near-supergravity expansion

The scan uses 80-decimal mpmath arithmetic after SymPy constructs exact derivatives; damped optimization supplies independent starts to the high-precision root solver. Only positive-\(y\) stationary points with nonnegative Hessian eigenvalues are retained. The reported examples have gradient residuals below \(10^{-50}\), usually \(10^{-75}\). These are local-minimum checks, not global-minimum or complete exterior-flow proofs.

For fixed \((q_0,q_1,p^0,p^1)=(1,0.7,0.3,1)\), the \(\lambda=1\) attractor is non-BPS \(Z\ne0\), \((x_*,y_*)=(-0.0707388573666381,0.956008388299360)\), \(V_*=2.081206914802616\). The table's cubic quantity \(\gamma_{fss}\) uses the normalized ordered eigenmodes; away from resonance it is **not** the tensor \(\Gamma\) defined in the question.

| lambda | c_s | c_f | abs(gamma_fss)_cov | ordinary analogue | local min? |
|---|---:|---:|---:|---:|---|
| 0 | 0.869984227 | 1.994487305 | 0.129394607 | see JSON | yes |
| 0.5 | 0.734832720 | 1.263847788 | 0.205640449 | see JSON | yes |
| 0.9 | 0.983976931 | 1.817352906 | 0.005597998 | 0.027797336 | yes |
| 1 | 1 | 2 | below 2e-82; exact zero proved | 0.042383137 | yes |
| 1.1 | 1.010789065 | 2.187437714 | 0.002223030 | 0.051166176 | yes |
| 1.5 | 1.031696106 | 2.956539969 | 0.003011776 | see JSON | yes |
| 2 | 1.041169189 | 3.931009891 | 0.002004599 | see JSON | yes |

With \(\delta=\lambda-1\), symmetric steps \(10^{-20}\) at 80 digits give
\[
(c_s,c_f)=(1,2)+(0.129450011136272,1.85485610053963)\delta+O(\delta^2),
\]
\[
|\gamma_{fss}|=0.0342397453304958|\delta|+O(\delta^2).
\]
For the fixed-charge BPS seed \((-1,0.4,0.2,1)\), \((x_*,y_*)=(0.0324675324675325,0.995132077001571)\) and \(c=(1,1)\) at \(\lambda=1\). The two analytic eigenbranches have first derivatives \(0.0664868376550258\) and \(1.83062611292394\). Ordered eigenvalues exchange at the degeneracy. At \(\lambda=.9\), the spectrum is \((.8234630148,.9917601553)\); at \(1.1\), \((1.0055100449,1.1869800997)\). The \(\lambda=1\) BPS cubic eigenvector contraction is basis dependent and has no resonant meaning because \(E_2\) is empty.

Thus this is a four-dimensional static analogue of the sensitivity to CS coupling, in the precise sense of noninteger scalar horizon falloffs. It does not reproduce a nonzero quadratic (1,2) resonance. No global exterior or thermal coefficient was computed here.

## Files and rerun

- `emcs_scan.py`: independent exact SymPy construction, high-precision root search, spectrum/cubic calculations, JSON and plot generation. Run `python emcs_scan.py`; redirect stdout to `emcs_scan.log` if desired.
- `emcs_scan.json`: every scan point, charges, attractor, full spectrum, cubic contractions, residual, minimum flag, and first derivatives at lambda=1.
- `emcs_scan.log`: readable numerical output from that run.
- `emcs_symbolic.txt`: SymPy exact identity, metric/connection, and simple-charge checks.
- `emcs_exact.wl`: exact Wolfram identity, isometry checks, elimination/classification, and projector proof. Rerun in Wolfram Language with `Get[absolute_path_to_emcs_exact.wl]`.
- `emcs_wolfram.log`: saved Wolfram output from the exact proof, with zeros and classification conditions.
- `emcs_lambda_scan.png`: plotted exponents and the non-BPS-seed ordered-mode cubic contraction. Render inspected after generation.
- `emcs_results.md`: this derivation/evidence note.

Exact zeros: special-geometry identity, shift/scale covariance, classification, and resonant Gamma statements. Numerical only: arbitrary fixed-charge locations, displayed exponent decimals, derivative coefficients, and off-resonance cubic values. The sample scan is not an exhaustive search for every attractor at a charge vector; the no-(1,2)-resonance result instead follows from the exhaustive exact canonical classification.
