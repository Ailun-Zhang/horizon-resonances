# Proofs of Lemmas L4, L5 and of the real-exponent extension

This record supports the proofs of Lemmas L4 and L5 (Appendices B.4 and B.5) and the real-exponent extension of L1 and L2 (Appendix G.4). Implementation A checks the computational steps of the written proofs in their order. Implementation B is a separate recomputation of the key identities and coefficients, including an explicit two-scalar model with a curved target.

Run each command from its implementation folder with `python -B` and the [repository requirements](../../requirements.txt) (SymPy and mpmath). The stored outputs were produced with Python 3.12, SymPy 1.14.0 and mpmath 1.4.1.

## Implementation A

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B check_inner.py` | Lemma L4, steps 1–5, and Lemma L5: inner degrees after $t=u/k$; homogeneous and particular solutions of both radial operators; the matched fast block and its horizon coefficient $2P/3$ of $k^2\log k$; the complete scalar, curvature and metric forcing through degree three; the closed regular inverses of Eqs. (B.7d)–(B.7e); the stable boundary map; the L5 coefficients $4/45$, $4/15$ and $J(1)=0$, and the thermal logarithm $(16\log k-8\log u)/27$ per unit $C$. Prints the named checks in `inner.log`: 76 exact zero residuals and an 85-digit quadrature comparison with largest error $7.7\times10^{-85}$. | 2 s. |
| `python -B check_real.py` | Appendix G.4: the regular scalar inverse (horizon factor $2n^2$, Wronskian $-1$), both expansions at infinity (log coefficient $1/8$ at $d=1/2$), the radial primitives for log degrees 0–6, the scalar and metric exponent ladders, the fixed-temperature unit, the uniform Green bound and the simultaneous scalar–metric induction. Prints the checks in `real.log`, with 85-digit comparisons at $d=1/3,1/2,3/4,2,5/2,\sqrt2$ (largest error $4.8\times10^{-86}$) and eight moving-horizon Green inverses within $6.1\times10^{-53}$ of the extremal answer. | 2 s. |
| `Get["check_wolfram.wl"]` | In a Wolfram kernel whose working directory is this folder: the fast coefficient $4/45$, the constant-power logarithms of $J$, the slow coefficient $16/27$, eleven exact identities and ten Legendre Wronskians at 75 digits. The returned transcript is `wolfram.log`. | Seconds. |

## Implementation B

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B ref_inner.py` | The operators and inverse table of Eqs. (B.7a), (B.7b), (B.7d), the L4 inner hierarchy and the L5 tails $16/27$, $-8/27\log u$ and $4/45$. Ends with `54/54 passed` (`ref_inner.log`). | 2 s. |
| `python -B ref_model.py` | The inner hierarchy of L4 through degree three on two scalars with a curved target in Riemann normal coordinates and general cubic and quartic potential jets; the target curvature drops out of the degree-three equations. Ends with `19/19 passed` (`ref_model.log`). | About 2 min. |
| `python -B ref_flux.py` | Closure: the unstable tails of L5 pair with the extremal variations into an exact, $u$-independent one-form with coefficient $-4/9$, reproducing the form $-\frac49\langle P,\widetilde B+P\log k\rangle$ of Appendix B.8, which is derived there without L3–L7 (`ref_flux.log`). | 0.4 s. |
| `python -B ref_real.py` | Symbolic identities of Appendix G.4: horizon recursion, Laplace integral, horizon identity and Eq. (G.34d). Ends with `16/16 passed` (`ref_real.log`). | 1 s. |
| `python -B ref_real_num.py` | Numerical part of Appendix G.4: type-3 Legendre functions, Wronskian, the logarithmic coefficients at $d=1/2,3/2,5/2$ ($1/8$, $9/256$, $75/8192$) against direct numerics, and the Green estimate of Eq. (G.34g). Ends with `21/21 passed` (`ref_real_num.log`). | About 1 min. |
