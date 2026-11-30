# Independent symmetric-model baseline (2026-11-03)

All computations here are independent definitions from `K=-log(8D)` and `W=q0+q_a t^a-p0 D(t)+p^a D_a(t)`. The quick-probe code was read only after the independent results were obtained. Coordinates are `(x1,...,xn,y1,...,yn)`, `t=x+iy`, `G=g⊕g`; `D=t^3`, `st^2/2`, or `stu`. The norm sums over all ordered pairs of orthonormal slow vectors and all orthonormal fast vectors. A zero for a BPS or Z=0 row is vacuous because `E2=0`.

## Results

All entries marked exact were obtained by rational SymPy differentiation, exact nullspaces and exact metric Gram–Schmidt, including all three connection terms. Official Wolfram independently verified the CV-frame STU result and t³ BPS, D0–D4 and D0–D6 results. All physical-domain metrics are positive definite.

Define seeds `B=(-D(1),0;0,1)`, `N=(D(1),0;0,1)`, and `Z=(D(1),0;0,-1,1,...)` in charge order `(q0,q_a;p0,p^a)`, with every seed attractor `t^a=i`. For STU, `D(1)=1`; for st², `D(1)=1/2`; for t³, `D(1)=1`. Here `1^m` means multiplicity m.

| Model | Charges | Branch | Exponents c | Covariant norm | Ordinary norm | Minimum? |
|---|---|---|---|---|---|---|
| t³ | B | BPS | `1^2` | 0 (no E2) | 0 (no E2) | strict |
| t³ | N | non-BPS Z≠0 | `1,2` | 0 exact | 0 exact | strict |
| t³ | `(±1,0;1,0)` at `t=i` | non-BPS Z≠0 | `1,2` | 0 exact | `2/(5√3)` | strict |
| t³ | B-generic below | BPS | `1^2` | 0 (no E2) | 0 (no E2) | strict |
| t³ | N-generic below | non-BPS Z≠0 | `1,2` | 0 exact | `16√3/255 = 0.108677697730` | strict |
| t³ | `(1,7/10;3/10,1)` | non-BPS Z≠0 | `1,2` | `<6×10^-72` numerical | `0.0423831367358557` | strict |
| st² | B, Z | BPS, non-BPS Z=0 | `1^4` | 0 (no E2) | 0 (no E2) | strict |
| st² | N | non-BPS Z≠0 | `0,1^2,2` | 0 exact | 0 exact | modulo 1 flat modulus |
| st² | B-generic, Z-generic | BPS, non-BPS Z=0 | `1^4` | 0 (no E2) | 0 (no E2) | strict |
| st² | N-generic | non-BPS Z≠0 | `0,1^2,2` | 0 exact | `8√1167/1275 = 0.214345924424` | modulo 1 flat modulus |
| STU | B, Z | BPS, non-BPS Z=0 | `1^6` | 0 (no E2) | 0 (no E2) | strict |
| STU | N | non-BPS Z≠0 | `0^2,1^3,2` | 0 exact | 0 exact | modulo 2 flat moduli |
| STU | B-generic, Z-generic | BPS, non-BPS Z=0 | `1^6` | 0 (no E2) | 0 (no E2) | strict |
| STU | N-generic | non-BPS Z≠0 | `0^2,1^3,2` | 0 exact | `8√60387/6375 = 0.308376677648` | modulo 2 flat moduli |
| STU in supplied CV frame | supplied charges, origin | non-BPS Z≠0 | `0^2,1^3,2` | 0 exact | `2/5` exact | modulo 2 flat moduli |

The t³ model has **no regular finite-area non-BPS Z=0 attractor**: the attractor equation at Z=0 is proportional to the nonzero Yukawa coupling times `(conjugate(DZ))^2`, forcing DZ=0 and hence V=0. This agrees with [Bellucci et al., Attractors with Vanishing Central Charge](https://arxiv.org/abs/0707.2730), which gives the st² and STU Z=0 branches for generic charges. The symmetric non-BPS flat directions are true moduli, not merely zero Hessian eigenvalues; the STU flat manifold is `(SO(1,1))^2`, and st² is its one-modulus truncation. See [Bellucci et al., stu Black Holes Unveiled](https://arxiv.org/abs/0807.3503), also [published full text](https://www.mdpi.com/1099-4300/10/4/507). Positive transverse Hessians therefore establish local minima modulo these moduli.

## Explicit full-charge examples and attractors

These examples have every electric and magnetic component nonzero. They were chosen by a scalar isometry/symplectic duality of the seed, not drawn randomly. For modulus a, use `f_a(t)=(t+b_a)/(c_a t+1+b_a c_a)` with `b_a=a/3`, `c_a=a/4`, and `W_new=Π(c_a t+1+b_a c_a)^{w_a} W_seed(f(t))`, where weights are `(3)`, `(1,2)`, or `(1,1,1)`. This gives `V_new(t)=V_seed(f(t))` exactly and the following shared attractor coordinates:

- First modulus: `t1=-29/51+(16/17)i`.
- Second modulus when present: `t2=-16/15+(4/5)i`.
- Third modulus when present: `t3=-37/25+(16/25)i`.

| Model and branch | Exact charges `(q0,[q_a];p0,[p^a])` | Q² |
|---|---|---|
| t³ BPS | `(-1573/1728,[263/192];-47/64,[227/192])` | 2 |
| t³ non-BPS Z≠0 | `(2821/1728,[601/192];-49/64,[253/192])` | 2 |
| st² BPS | `(-23/54,[13/18,5/9];-19/16,[55/48,5/3])` | 1 |
| st² non-BPS Z≠0 | `(3/2,[7/6,2];-21/16,[27/16,2])` | 1 |
| st² non-BPS Z=0 | `(55/54,[19/18,5/9];-13/16,[-23/48,5/3])` | 1 |
| STU BPS | `(-35/36,[25/12,85/96,1/4];-45/32,[35/32,7/4,73/32])` | 2 |
| STU non-BPS Z≠0 | `(49/12,[13/4,89/32,29/12];-51/32,[61/32,9/4,87/32])` | 2 |
| STU non-BPS Z=0 | `(95/36,[35/12,59/96,35/36];-35/32,[-25/96,23/12,71/32])` | 2 |

The independent 70-digit solve for the specified untransformed generic t³ vector gives

`t*=-0.0707388573666381322462484122526431661 + 0.9560083882993595163122289670889101634 i`,

`Q²=2.081206914802615732992426097469531278`, gradient norm `<4×10^-71`, h=`(2,6)` and Γ norm `5.221400533×10^-72`. No finite-difference derivative is used: exact symbolic derivatives are evaluated by mpmath. The generic specified-vector zero is numerical; the orbit argument below explains why it should be exact.

## Exact protection and discrepancy in the quick summary

At the aligned D0–D4 non-BPS point, `E1` is the complete dilatonic y-space and `E2` is the axionic charge direction. The potential is invariant under simultaneous axion reversal `x→−x`. Because the metric is block diagonal and x-independent, this reversal is an isometry. Thus both the ordinary and covariant cubic with one axion and two dilatons vanish at x=0. This proves the projected zero exactly in the seed, without requiring the full covariant cubic to vanish. The classical regular non-BPS Z≠0 charge orbit of each symmetric model is generated by duality from such a seed; covariance then propagates this zero to every regular point on these charge orbits, including their flat moduli. For BPS and Z=0 branches in these models, no c=2 mode exists. This proves protection for the specified channel in these symmetric theories; it does not establish protection in a generic nonsymmetric theory or for other resonance channels.

The ordinary contraction is **coordinate dependent**. It is 0 for D0–D4 in special coordinates but nonzero at generic charges and in the CV STU frame. In that frame the exact contracted third derivative before division by 20 is `(8/√3)diag(1,-1,-1)`; the connection terms cancel it, yielding Γ=0. In t³ D0–D6 it is `2/(5√3)` after division by `20Q²` and is similarly canceled. Therefore the quick statement that the D0–D4 t³ **ordinary resonant projection** is O(1) is incorrect. The supplied probe loops over both mode orderings (fast²→slow as well as slow²→fast), which can explain the summary error.

## Artifacts and rerun

- `base_pipeline.py`: exact special-geometry potential, charge transformation, covariant tensor, spectra and projected norms.
- `base_pipeline.log`: stdout of all 18 exact seed/generic checks.
- `base_exact_results.json`: exact locations, charges, Hessian operators, spectra, central-charge data and contractions for those checks.
- `base_numerics.py`: 70-digit specified generic t³ numerical solve and tensor projection.
- `base_numerics.log`, `base_numeric_results.json`: numerical results.
- `base_wolfram.wl`: independent exact CV STU and t³ Wolfram checks.
- `base_wolfram.log`: exact Wolfram association exported from the successful fresh-session evaluation (no computation messages).
- `base_results.md`: this report.

Run in this folder with `python base_pipeline.py` and then `python base_numerics.py`. For Wolfram, evaluate `Get["<absolute path>/base_wolfram.wl"]`. The Python package versions used are SymPy 1.14.0, mpmath 1.4.1 and NumPy 2.5.1 (NumPy is not used in these exact/70-digit calculations).
