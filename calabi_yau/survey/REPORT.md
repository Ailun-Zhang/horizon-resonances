**2026-11-03 — Non-BPS extremal horizons in genuine Calabi–Yau models**

**Non-smooth, tidally singular extremal horizons occur in open families of both genuine Calabi–Yau compactifications studied here.** In their classical two-derivative vector-multiplet theories, stable **unaligned** attractors have noninteger exponents; every strict unaligned minimum found has a mode \(0<c<1\), whose nonzero excitation gives \(b''/b\sim-r^{2c-2}\). Stable **aligned** attractors instead have spectrum \((0,1,1,2)\): their generally lifted zero mode approaches the horizon logarithmically and gives \(b''/b\sim-1/[r^2(-\log r)^3]\). Complete numerical exteriors with generic asymptotic moduli exhibit both mechanisms. Stability depends on electric/magnetic phase: the degree-18 D0–D4 solution is a quartic saddle, although other aligned phases are stable. The perturbative prepotential correction can stabilize, destabilize, or terminate particular branches. These are results for identified open families, **not a theorem about every charge or a determination of the full string-theory horizon**.

The specified \(F,K,Z,G,H\) conventions are used throughout; \(b(r)\) denotes its area radius \(R(r)\). Charges are ordered \((q_0,q_1,q_2;p^0,p^1,p^2)\).

**Geometry and classification.** The intersection tensors and cones are verified in primary sources:

| CY | \((\kappa_{111},\kappa_{112},\kappa_{122},\kappa_{222})\) | Physical cone and cubic class |
|---|---|---|
| Bicubic, ambient hyperplane basis | \((0,3,3,0)\) | \(y_1,y_2>0\); \(\Delta=81/16>0\) |
| Degree 18, CFKM \((H,L)\) basis | \((9,3,1,0)\) | \(y_1,y_2>0\); \(\Delta=-3/16<0\) |
| Degree 8 / degree 12, \((H,L)\) | \((8,4,0,0)\) / \((4,2,0,0)\) | \(y_1,y_2>0\); both reparametrized \(st^2\) |

Sources: [bicubic intersections](https://arxiv.org/abs/2205.13408), [bicubic cone and Euler number](https://arxiv.org/abs/2506.15766), [CFKM degree 18](https://arxiv.org/abs/hep-th/9403187), and [the two controls](https://arxiv.org/abs/hep-th/9308083).

The real projective-root argument proves the two nondegenerate \(GL(2,\mathbb R)\) normal forms \(uv(u+v)\) and \(u(u^2+v^2)\). Double roots give \(st^2\); a triple root gives a **degenerate two-coordinate metric**, not a regular two-modulus theory. Real frame equivalence is generally **not an integral charge-lattice duality**. The bicubic cone is one entire \(D>0,g>0\) component. For degree 18, \(U=y_1, W=(2y_2+3y_1)/\sqrt3\) gives \(D=3U(U^2+W^2)/8\); its physical component is \(U>0,W>\sqrt3U\). The other positive-metric component, \(y_2<-3y_1\), is excluded. The controls become \(2st^2,st^2\), with \(t=y_1,s=y_2+2y_1/3\). Nonzero discriminant also excludes classical regular non-BPS \(Z=0\) attractors: their criticality would require a nonzero complex singular point \(d_{abc}v^bv^c=0\).

**Representative attractors.** All four rows below have positive metric, \(Z\ne0\), and lie strictly inside the verified cone. Coordinates are \((x_1,x_2;y_1,y_2)\).

| ID / branch | Attractor coordinates | \(Q^2\) | Full exponent spectrum \(c\) | Minimum check |
|---|---|---:|---|---|
| B-U: bicubic, unaligned | \((5.007982,-5.608327;4.911028,3.425326)\) | 19012.696630 | \((.236765214295,.532567719152,1,1.761248061965)\) | Strict Hessian |
| 18-U: degree 18, unaligned | \((-1.779866,6.652279;3.594352,4.129435)\) | 30590.152479 | \((.187046454819,1,1.370175592003,3.076195687953)\) | Strict Hessian |
| B-A: bicubic, aligned | \((0,0;4,4)\) | 384 | \((0,1,1,2)\) | \(\kappa/Q^2=1/3>0\) |
| 18-A: degree 18, aligned | \((0,0;3,6)\) | 175500 | \((0,1,1,2)\) | \(\kappa/Q^2=.246402>0\) |

Their integer charges are respectively \((-5000,600,-400;6,30,-20)\), \((0,-252,-288;-4,48,-42)\), \((192,0,0;0,4,4)\), and \((-4563,1350,378;-28,18,36)\). Their volumes are \(210.349614,180.325500,192,175.5\). Large volume uses the exact transformation
\[
t\mapsto Lt,\qquad(q_0,q_a,p^0,p^a)\mapsto(L^3q_0,L^2q_a,p^0,Lp^a),\qquad V\mapsto L^3V.
\]
Common multiplication of all charges alone does **not** move the moduli. The complete 910-row inventory supplies an integer-dilated representative of every accepted stationary point with \(y_a\ge3,D\ge30\), its spectrum and stability classification.

**Search statistics.** For each model: the same 300 seeded integer vectors in \([-8,8]^6\), eight starts per vector, damped Newton/pseudo-inverse discovery, then 65-digit refinement. All 9,600 starts, including failures, are retained. Entries below count **charges**, with percentages relative to 300; columns can overlap.

| Model | Aligned quartic-stable / exactly flat | Aligned quartic saddle | Strict unaligned | BPS / \(Z=0\) | No root found |
|---|---:|---:|---:|---:|---:|
| Bicubic | 63 (21.0%) | 9 (3.0%) | 35 (11.7%) | 62 / 0 | 117 |
| Degree 18 | 0 | 42 (14.0%) | 38 (12.7%) | 17 / 0 | 102 |
| Degree 8 | 150 (50.0%), flat | 0 | 0 | 40 / 18 | 92 |
| Degree 12 | 161 (53.7%), flat | 0 | 0 | 31 / 16 | 92 |

There are respectively 185, 309, 208, 208 verified stationary representatives, including saddles. All **73/73** strict unaligned roots have \(c_{\min}<1\), three noninteger exponents, and one exponent numerically equal to 1. The bicubic \(c_{\min}\) range/median is \([.000234345,.985402]/.401310\); degree 18 gives \([.000282937,.984636]/.678285\). Thirty structured aligned examples and 74 charge-continuation points supplement the random sample; in particular they find stable degree-18 aligned phases missed by the bounded integer sample. These frequencies describe this search, not an invariant probability measure or exhaustive branch classification. Control refinements that initially wandered outside the CY cone along flat directions were rejected and replaced; their superseded records remain explicitly labelled.

**Zero-mode lifting and charge dependence.** Let \(f\) be the \(G_*\)-unit zero amplitude and \(V_{\rm eff}=V_*+\kappa f^4+\cdots\), after relaxing massive fields. For D0–D4 charges with \(p_1,p_2>0\), put \(k_0=\kappa/V_*\):
\[
k_{0,B}=\frac{9p_1^2p_2^2(p_1+p_2)^2}{4(p_1^2+p_1p_2+p_2^2)^3}>0,
\quad
k_{0,18}=-\frac{27p_1^2(3p_1^2+3p_1p_2+p_2^2)^2}{4p_2^3(3p_1+p_2)^3}<0.
\]
At \(x=0\), with \(D_a=\partial D/\partial y^a\), parameterize the aligned phase by
\[
p^a=ay^a,\quad q_a=avD_a,\quad
p^0=\frac{av(3+v^2)}{1-v^2},\quad
q_0=\frac{aD(1+3v^2)}{1-v^2},\qquad a\ne0, v\ne\pm1.
\]
Axion translations generate the general family. The exact result is
\[
\boxed{\frac{\kappa}{V_*}=k_0(y)\left(\frac{1-v^2}{1+v^2}\right)^3.}
\]
The cubic coefficient vanishes. Thus the bicubic is quartic-stable for \(|v|<1\), whereas degree 18 is stable for \(|v|>1\). The charge map has full local rank: these are open families in continuous charge space. A universal normalized binary-cubic calculation and independent Wolfram expansion prove the formula; all 114 random-sample aligned quartics agree with it. Exact D0–D6 shape flats are an exception to quartic lifting.

The necessary massive-field exchange contributes \(-\tfrac18T_{00A}(V_{AB})^{-1}T_{B00}\), where \(T\) is the third derivative and \(A,B\) label massive directions. Omitting it gives the incorrect universal positivity inference from [Tripathy–Trivedi, Appendix B](https://arxiv.org/abs/hep-th/0511117); [Nampuri–Tripathy–Trivedi, Eq. (37)](https://arxiv.org/abs/0705.4554) supplies the correction.

**Full radial equations and exteriors.** With \(s=-\log(r/Q)\), \(w=\log(b/Q)\), \(a^2b^2=r^2\), the equations actually integrated are
\[
D_s\phi_s-\phi_s=\frac{e^{-2w}}{2Q^2}G^{-1}\partial V,
\quad w_{ss}=1+w_s-\frac{e^{-2w}V}{Q^2},
\quad (1+w_s)^2+|\phi_s|_G^2=\frac{e^{-2w}V}{Q^2}.
\]
The last equation is the radial constraint. Massive relaxation gives \(f_{ss}-f_s=2(\kappa/V_*)f^3+\cdots\), hence for \(k=\kappa/V_*>0\)
\[
f\sim[4ks]^{-1/2},\qquad \frac{b''}{b}\sim-\frac{1}{16k\,r^2s^3}.
\]
This follows from the second-order system, including backreaction, rather than an assumed first-order flow.

Boundary-value solutions impose asymptotic flatness and generic moduli at infinity and the decaying/center asymptotics at the horizon. Finite endpoints and tolerances were varied.

| Exterior | Numerical domain in \(s\) | Measured decay | Constraint / equation residual |
|---|---|---|---|
| B-U | \([-18,65]\) | \(c=.2367655\pm.0000008\) | \(<6\times10^{-13}\) normalized / \(3.0\times10^{-10}\) |
| 18-U | \([-18,65]\) | \(c=.1870445\pm.0000040\) | \(<6\times10^{-13}\) normalized / \(3.0\times10^{-10}\) |
| B-A, four fields | \([-16,1000]\) | \(f\propto(s+s_0)^{-p}\), \(p=.501398\) on \([400,900]\) | \(2.29\times10^{-14}\) absolute / \(9.99\times10^{-12}\) |

The unaligned uncertainties are **fit-window systematics**, larger than OLS standard errors \(5.7\times10^{-9},3.3\times10^{-8}\). Tidal slopes are \(-1.5264687,-1.6259134\), approaching \(2c-2=-1.5264696,-1.6259071\). Slow amplitudes are nonzero. Faster raw eigendirection projections contain nonlinear forcing and are not independently fitted homogeneous amplitudes.

For B-A, asymptotic moduli are \((1.20,-.96;4.40,4.32)\); four independent perturbations yield a nonsingular asymptotic-to-interior map. Its logarithmic fit drifts from \(p=.503787\) to .501398 as the window moves inward; the latter regression error is \(2.1\times10^{-6}\), **not** the asymptotic systematic error. At \(s=900\), \(r^2s^3(-b''/b)=.17538\), approaching \(3/16\). The two finest solutions differ by \(<8\times10^{-11}\) at 20,002 comparison points through \(s=400\). For unaligned solutions the exact RN linear profile \((1+e^s)^{-c}\) gives an invertible local amplitude map; the constructed nonlinear solutions preserve nonzero slow excitation. These checks support local open families, not a map of the entire asymptotic cone.

**Perturbative correction.** The stated normalization is correct:

\[
\epsilon=\frac{\chi\zeta(3)}{16\pi^3},\quad e^{-K}=8D-4\epsilon,
\qquad \epsilon_B=-.392527818480,\quad\epsilon_{18}=-1.308426061598.
\]

This matches [Alexandrov–Ketov–Wakimoto, Eqs. (2.2), (2.3), (2.8)](https://arxiv.org/abs/1607.05293). The following 70-digit continuations hold charges fixed after choosing the **classical** volume; exact-volume choices use continuous charge families.

| Branch | Corrected \(c\), classical \(D=30\) | Corrected \(c\), classical \(D=100\) |
|---|---|---|
| Bicubic D0–D4 | \((.018261,1.012122,1.031007,2.018190)\) | \((.005758,1.003834,1.009654,2.005751)\) |
| Bicubic unaligned B-U family | \((.255314,.529207,1.019268,1.759449)\) | \((.242442,.531283,1.005797,1.760781)\) |
| Degree-18 D0–D4 | \((.052494,1.034528,1.092103,2.051843)\) | \((.018261,1.012122,1.031007,2.018190)\) |
| Degree-18 unaligned 18-U family | \((.081203,1.049730,1.309330,3.030075)\) | \((.163748,1.010241,1.357161,3.067709)\) |
| Degree-18 aligned \(v=2\) continuation | \((-.048299,.903993,1.089497,2.206443)\), saddle | \((-.012442,.978216,1.024379,2.053753)\), saddle |

Exactly to first order,
\[
\boxed{h_0=c_0(c_0+1)=-\frac{3\epsilon}{2D}\frac{1-v^2}{1+v^2}+O((\epsilon/D)^2).}
\]
For the stable bicubic phase it is positive; for the stable classical degree-18 phase it is negative. Displaced degree-18 minima nevertheless exist: at classical \(D=100\), one has \(c=(.040598,.978107,1.047994,2.054022)\). At \(D=10\), the D0–D4 zero exponents become .048183 and .114216; the selected degree-18 unaligned branch instead meets a verified minimum/saddle fold at \(\epsilon/\epsilon_{\rm CY}=.409604188683\), before the full correction. Disconnected roots are not excluded. At \(D=100\), unaligned spectral shifts are at most .00580 and .02330, smaller than their classical noninteger deviations; nearer a bifurcation the effect is substantial.

**Evidence, limits, and reproduction.** Exact results: binary classification and metric domains, \(Z=0\) exclusion, aligned spectrum, relaxed quartics/phase factor, D0–D6 flats, radial equations, and the first-order \(h_0\) correction. Numerical evidence: 65-digit survey refinements with metric-gradient residual \(<10^{-52}\); 70–80-digit targeted calculations; independent direct-\(K,W\) Wolfram checks of eight representatives, polished to residuals \(<2\times10^{-75}\); double-precision SciPy exteriors with the reported finite-endpoint errors. All 45 delivery checks pass. The print check is four A4 pages with 11-point text. This is computational research evidence, not external peer review.

Seven source PDFs contain embedded text; no OCR was needed. Fifteen decisive pages were visually inspected at 300 DPI: CFKM18 pp.6,7,50; controls pp.6,7; bicubic sources pp.22 and 10; correction pp.7,8; TT pp.28,29; NTT pp.3,8,9,10. Render filenames and agreement records are in `literature/visual_qa.json` and `render_manifest.json`; decisive equations agree. An irrelevant CFKM figure-caption inconsistency is documented. Main spectrum/exterior/logarithmic PNGs were also inspected.

Open: exhaustive charge/orbit classification; the full asymptotic basin; continuation of the second displaced corrected branch; worldsheet instantons, spacetime higher derivatives and the full quantum horizon; an additional \(h^{1,1}=3\) example was not attempted. The correction calculation alone does not settle ultraviolet regularity. Detailed derivations and independent review are in `ZERO_MODE.md`, `GEOMETRY_SOURCES.md`, and `INDEPENDENT_CHECK.md`; [ARTIFACTS.md](ARTIFACTS.md) contains the complete SHA-256 inventory and rerun commands.
