# RESULTS — independent second implementation (verify2), 2026-11-03

All code was written from scratch for this check, and all of it is in this folder (`work/`). No other scripts were imported or read.
Python: `python -I` (mpmath 1.4.1, pure-Python backend).

Shared machinery (`work/jets.py`):
- truncated multivariate Taylor polynomials ("jets"), so 1st, 2nd and 3rd derivatives are exact up to rounding (no finite differences);
- exact arithmetic in the field Q(√2,√33) = Q(√2,√66) and its complexification, using Python `Fraction`s;
- the potential exactly as specified: F = −(1/6)d X³/X⁰, K = −log(8 vol), Z = e^{K/2}(q_Λ X^Λ − p^Λ F_Λ), D_aZ = e^{K/2}(∂_aW + ∂_aK·W), V = |Z|² + g^{ab̄} D_aZ conj(D_bZ), G = g ⊕ g, Levi-Civita connection of G.

Cross-validation (`work/validate.py`):
- V from this formula matches the separately coded period-matrix formula V = −½ Qᵀ M(𝒩) Q to a relative ~1e-40 at 6 random points (3 in each model).
- Jet derivatives of orders 1–3 match mpmath finite differences to a relative ≤ 5e-40.

---------------------------------------------------------------------------------------------------

## Chunk 1 — three-modulus counterexample: **all claims CONFIRMED (exactly)**

Scripts: `work/chunk1.py` (60-digit mpmath plus an exact Q(√2,√33)(i) pass), log in `work/chunk1_full.log`; convention side-checks in `work/chunk1_alt.py`.

**Convention note (important):** the polynomial D in the problem specification has to be read as the volume, vol = D(y), i.e. F = −D(X)/X⁰ and d_abc y^a y^b y^c = 6D. That gives:
- d_111 = 6
- d_122 = d_133 = −2
- d_222 = −2√66/3
- d_233 = (√66 − 9√2)/6

Under the other reading (vol = D/6), t* is not a critical point: max|∂V| = 2.46 and V(t*) = 2.5546875. So that reading is excluded.

| check | result |
|---|---|
| gradient at t* = (i,0,0) | **exactly 0** (all 6 real components; 60-digit run: max\|∂V\| = 3.9e-62) |
| V* | **exactly 9/16**. Split: \|Z\|² = (21+3√33)/128 ≈ 0.29866 and \|DZ\|² = (51−3√33)/128 ≈ 0.26384, so the point is non-BPS |
| metric at t* | G = diag(3/4, 1/2, 1/2; 3/4, 1/2, 1/2) on (x1,x2,x3; y1,y2,y3) |
| spectrum of G⁻¹∂∂V/(2V) | **exactly as claimed** (see below) |
| ⟨w,Γ(u_i,u_j)⟩ | **exactly [[0,0],[0,(9−√33)/15]]** |

**Spectrum.**
- Exact: det(h − M) = h⁶ − (52/3)h⁵ + (326/3 − (2/3)√33)h⁴ + (−896/3 + (160/27)√33)h³ + (1024/3 − (304/27)√33)h² + (−64 − (128/27)√33)h + (−96 + (160/9)√33).
- This is identical, coefficient by coefficient in exact arithmetic, to the claimed product (h−2)²(h−6)(h−(7−√33)/3)(h² − ((15+√33)/3)h + (2√33−6)/9).
- 60-digit eigenvalues (each differs from its closed form by ≤ 1.3e-60):

| eigenvalue | closed form | c, with c(c+1) = eigenvalue |
|---|---|---|
| 0.08935653321272070155716489434979484899405116873 | h₋ | 0.082543159957029022155 |
| 0.41847911782065711338312951059369022725991184734 | (7−√33)/3 | 0.31760572271765387478 |
| 2 (double) | 2 | 1 |
| 6 | 6 | 2 |
| 6.82549768229995551839303892838984825707937031726 | h₊ | 2.1599807672800860908 |

Eigenvectors (exact):
- u1 = (2/√3)∂_{y1} and u2 = √2∂_{x3} span the eigenvalue-2 eigenspace (c = 1).
- w = √2∂_{y2} is the eigenvalue-6 eigenvector (c = 2).
- All three have unit G-norm. So this is the resonance c_w = c_{u_i} + c_{u_j} = 2.

**Resonance matrix ⟨w,Γ(u_i,u_j)⟩ = ∇³V(w,u_i,u_j)/(20V).**
- Exact coordinate components of the covariant third derivative:
  - ∇³V_{y2 y1 y1} = 0
  - ∇³V_{y2 y1 x3} = 0
  - ∇³V_{y2 x3 x3} = (27√2 − 3√66)/16 = 0.863228185635355327266621553054
- Hence, exactly, ⟨w,Γ(u1,u1)⟩ = 0, ⟨w,Γ(u1,u2)⟩ = 0, ⟨w,Γ(u2,u2)⟩ = (9−√33)/15 = 0.21702915689746475600995923545207137878531570280115.
- The 60-digit run reproduces the (2,2) entry to 5.8e-62 and gives the (1,1) entry as 4.6e-62.
- ∇³V at t* is totally symmetric (max asymmetry 0), as it must be at a critical point.

**The Christoffel terms matter.** The raw partial derivative is ∂³V_{y2 x3 x3} = (81√2 − 9√66)/64 = 0.647421…. Using it without the connection terms would give (9−√33)/20 = 0.16277…, not (9−√33)/15. The claimed value is the covariant one, and it is reproduced exactly.

**Verdict, Chunk 1:** every stated number agrees, exactly in algebraic-number arithmetic and to ≥ 60 digits numerically. No discrepancy.

---------------------------------------------------------------------------------------------------

## Chunk 2 — bicubic CY (d_112 = d_122 = 3), charges (q0,q1,q2; p0,p1,p2) = (−5000, 600, −400; 6, 30, −20)

### (a) Attractor and spectrum — **CONFIRMED**

Script: `work/chunk2a.py` (70 digits), log in `work/chunk2a.log`, data in `work/attractor.json`.

**Newton solve.** Starting from the quoted point, Newton iteration with the exact jet Hessian reduced |∂V| from 1.2e-3 to 2e-67 in 4 iterations.

**Attractor:**
- x1 = 5.0079815925898268574898839139050519657807
- x2 = −5.6083265259832155926880020153022501460178
- y1 = 4.9110277023413234528060887067200680025354
- y2 = 3.4253261782424778786146534658112258261884

This is the quoted point (5.007982, −5.608327; 4.911028, 3.425326) to all quoted digits.

**Potential and metric at the attractor:**
- V* = Q² = 19012.696629753365801349392150892818010931, so the entropy is S = πV*.
- |Z|² = 2068.3403470754598 and |DZ|² = 16944.3562826779060, so the attractor is non-BPS.
- The Hessian of V is positive definite (eigenvalues 241.23, 507.91, 1770.50, 2511.42), so it is a stable minimum.
- g = [[0.0139630106416853, 0.00359739166540887], [0.00359739166540887, 0.0249050704582841]].

**Spectrum** of G⁻¹∂∂V/(2V) and c = (−1 + √(1+4μ))/2:

| μ | c (this work) | expected | eigenvector (G-unit, (x1,x2,y1,y2)) |
|---|---|---|---|
| 0.29282298099580628229 | 0.23676521429544044556 | 0.2367652143 | (3.552798150, 3.447752382, −1.156860355, 4.281429621) |
| 0.81619609463568007196 | 0.53256771915244380835 | 0.5325677192 | (−0.574075640, 3.723861383, 6.314578721, −3.191311910) |
| 2 (μ−2 = 3e-70) | 1 (exactly, to 70 digits) | 1 | (−2.696745132, −1.880916227, 4.988502429, 3.479362976) |
| 4.86324279774059443814 | 1.76124806196502785154 | 1.7612480620 | (7.359458947, −3.523134719, 2.878996533, −1.040858377) |

- All four c agree with the expected values to every quoted digit. The differences (≤ 5e-11) are just the rounding of the quoted 10-decimal values.
- The eigenvectors are G-orthonormal to 4e-71.

### (b) Extremal exterior on the stable manifold — **CONFIRMED**: slow decay r^c with c ≈ 0.23677, and b''/b ∝ r^{2c−2}

**Equations** (`work/radial.py`). I used exactly the specified form, with s = −log(r/Q), w = log(b/Q), Q² = V*:
- D_sφ_s − φ_s = e^{−2w}G⁻¹∂V/(2Q²)
- w_ss = 1 + w_s − e^{−2w}V/Q²
- C ≡ (1+w_s)² + |φ_s|²_G − e^{−2w}V/Q² = 0

These are the static equations for ds² = −e^{2U}dt² + e^{−2U}(dr² + r²dΩ²) with b = e^{−U}r. I re-derived the map: U = −w − s.

**Tidal quantity.** The same metric can be written −f dt² + dr²/f + b²dΩ² with f = e^{2U}. So b''/b (′ = d/dr) is the E²-enhanced angular tidal component for radial infall, and the rr Einstein equation gives b''/b = −|dφ/dr|²_G.
- I compute b''/b = (e^{2s}/Q²)(w_ss + w_s + w_s²), taking w_ss from the w-equation only (the constraint is not used).
- Its difference from −(e^{2s}/Q²)|φ_s|²_G equals (e^{2s}/Q²)C, which gives a second residual check.

**Integrator.**
- Fixed-step Gragg–Bulirsch–Stoer (modified midpoint plus Aitken–Neville extrapolation in h²), in 60-digit mpmath.
- The right-hand side comes from degree-1 jets: exact ∂V and ∂G, and the Levi-Civita connection of G.
- Main runs use step 0.25 with 10 extrapolation levels; the check run uses step 0.2 with 12 levels.
- Tested on y′ = λy with the main settings (step 0.25, 10 levels). Per-step errors were 4e-24 for λ = −2.76 (the fastest mode, decaying outward), 3e-28 for λ = 1.76 and 2e-46 for λ = −0.24.

**Pitfall found on the first attempt (worth knowing when reproducing).**
- I started at s0 = 50 with *linearised* stable-manifold data: δφ = Σ a_k v_k e^{−c_k s}, plus the second-order w.
- The outward integration ran away at s ≈ 32: δx1 grew from 1.6e-4 at s = 38 to 8.3 at s = 32 at rate ≈ 1.76, w_s rose to +4.9 (b shrinking outward), and then exp(−2w) overflowed.
- Cause: going outward, every stable mode grows like e^{c_k Δs}, and the fastest (c4 = 1.7612) grows most. The O(ε²) ≈ 1e-14 mismatch of linear data seeds that mode, and e^{1.76·18} ≈ 1e14 brings it to O(1) by s ≈ 32.
- So a deep start with linear data gives a singular exterior dominated by the fast mode, not the intended solution.
- That first trajectory file was overwritten later; the code is `work/chunk2b.py` plus `radial.initial_data`.

**Fix: high-order stable-manifold data** (`work/param.py`, parameterisation method).
- On the stable manifold the solution is a power series in ξ_k = a_k e^{−c_k s} (k = 1..4) and η = B e^{−s} (the metric mode, b ≈ Q + Br).
- A monomial m has decay rate λ_m = Σ m_k c_k + m_η. Its coefficients solve (λ_m² + λ_m − M)Φ_m = R_m and (λ_m² + λ_m − 2)W_m = R^w_m, where R and R^w are the nonlinear remainders, evaluated exactly with nested jets.
- I kept all 84 monomials with λ_m ≤ 2.6 (maximum total degree 10). Picard iteration converged to 3e-58.
- There are no exact resonances. The closest near-resonances are 2c1 + c2 − c3 = 0.0061 and c1 + c2 + 1 − c4 = 0.0081, which drive coefficients up to 3.3e5.
- c3 = 1 coincides with the metric-mode rate but gives no obstruction, because the two sectors decouple at linear order.
- Independent checks:
  - The constraint is **not** imposed in the construction, yet the series data satisfy it to C = −1.6e-61 (with |φ_s|² = 2.6e-15).
  - The series gives W_{ξ1²} = 0.224861252343, equal to the analytic c1/(2(1−2c1)).

**Runs.** a_k multiply the G*-unit eigenvectors, measured at the reference radius r = Q. All runs integrate outward from s0 to s = −12 (r/Q = 1.6e5). Integrator settings are (step, extrapolation levels).

| run | s0 (r/Q at start) | (a1, a2, a3, a4); B | integrator | purpose |
|---|---|---|---|---|
| A  | 50 (1.9e-22) | (0.03, −0.02, 0.015, 0.01); 1 | 0.25, 10 levels | main |
| A2 | 50 (1.9e-22) | same as A | 0.2, 12 levels | integration-error check |
| B  | 45 (2.9e-20) | (−0.12, 0.08, 0.1, −0.06); 0.5 | 0.25, 10 levels | different generic data, strongly nonlinear exterior |
| C  | 50 (1.9e-22) | (0, 0.03, 0.015, 0.01); 1 | 0.25, 10 levels | control: slow mode switched off |

**Residual checks** (over the whole run, horizon region to r/Q = 1.6e5):

| run | max\|C\| | max \|C\|/\|φ_s\|²_G | max \|C\|/(e^{−2w}V/Q²) | b''/b: w-eq vs −\|φ′\|²_G | \|integrated − series\|/\|δφ\| |
|---|---|---|---|---|---|
| A  | 5.6e-31 | 1.4e-26 | 1.2e-30 | 1.4e-26 | 1.4e-33 (s=45) … 5.8e-10 (s=10) |
| A2 | 3.7e-40 | 1.0e-35 | 7.3e-40 | 1.0e-35 | 1.6e-41 (s=45) … 1.2e-11 (s=10) |
| B  | 7.5e-30 | 3.4e-27 | 2.2e-29 | 3.4e-27 | 1.9e-32 (s=40) … 9.6e-12 (s=10) |
| C  | 5.6e-31 | 1.4e-26 | 1.2e-30 | 1.4e-26 | 6.6e-38 (s=45) … 1.5e-10 (s=10) |

**A versus A2.**
- The two runs agree to 1.4e-33 at s = 45 and to 1.5e-16 at s = 20.
- The difference grows outward like the c4 mode and reaches about 1e-3 in the asymptotic region. This is integration error amplified outward, about a 3% shift in A's effective a4.
- The local exponents below agree between A and A2 to all digits shown.
- The window-fit slopes differ by ≤ 1e-9 (e.g. 0.2367659196 in A vs 0.2367659190 in A2 for [40,47]), and the extrapolated exponents by ≤ 5e-11 (e.g. tidal [25,45]: −1.52646956602 vs −1.52646956606). Both differences come only from sampling the same windows on different s-grids (spacing 0.25 vs 0.2), not from the integration.

**The exteriors are regular and asymptotically flat.** In every run:
- y stays inside the Kähler cone: min(y1,y2) = 3.425 (A), 2.386 (B), 3.368 (C).
- w_s < 0 throughout, so the area radius b is monotonic in r.
- The moduli freeze: at r/Q = 1.6e5, max|φ_s| = 7.7e-7 (A), 1.1e-4 (B), 1.5e-6 (C).
- b/r tends to a constant: 0.99784 (A), 0.49877 (B), 0.99620 (C). Each run is therefore a regular, asymptotically flat extremal exterior once t is rescaled.
- Asymptotic moduli: φ_∞ = (5.16461, −5.63159; 4.86496, 3.67134) for A2, and (7.74142, −6.71640; 8.78532, 2.38636) for B.
- In the far region b''/b → r⁻⁴, as it must when φ ≈ φ_∞ + Σ/r.

**Slowest mode — log-log fits (run A).**
- x = log(r/Q). P1 = ⟨v1, δφ⟩_{G*} is the slow-mode projection; |δφ|_{G*} uses no eigenvector at all.
- "±" is the formal least-squares error. The real error is systematic (next paragraph).

| window s | r/Q | slope log\|P1\| | slope log\|δφ\|_{G*} | slope log\|b''/b\| |
|---|---|---|---|---|
| [40,47] | 4e-21 – 4e-18 | 0.2367659196 ± 3.0e-8 | 0.2367659197 | −1.526467187 ± 1.0e-7 |
| [35,45] | 3e-20 – 6e-16 | 0.2367669493 ± 8.5e-8 | 0.2367669493 | −1.526463706 ± 2.9e-7 |
| [30,40] | 4e-18 – 9e-14 | 0.2367708824 ± 2.8e-7 | 0.2367708828 | −1.526450407 ± 9.4e-7 |
| [25,35] | 6e-16 – 1e-11 | 0.2367837329 ± 9.1e-7 | 0.2367837399 | −1.526406901 ± 3.1e-6 |
| [20,30] | 9e-14 – 2e-9 | 0.2368257329 ± 3.0e-6 | 0.2368258618 | −1.526263700 ± 1.0e-5 |
| [10,20] | 2e-9 – 5e-5 | 0.237414068 ± 3.2e-5 | 0.237457782 | −1.52384950 ± 1.5e-4 |
| **prediction** | | **c1 = 0.2367652143** | | **2c1 − 2 = −1.5264695714** |

**Local exponents (run A).**
- Both are exact log-derivatives computed from the state.
- The tidal one was also obtained independently by 4th-order finite differences of the stored b''/b, using only the w data. The two agree to 1e-11.

| s | r/Q | c_loc(P1) | c_loc − c1 | p_loc (b''/b) | p_loc − (2c1−2) |
|---|---|---|---|---|---|
| 45 | 2.9e-20 | 0.2367656741 | +4.6e-7 | −1.5264680170 | +1.6e-6 |
| 40 | 4.3e-18 | 0.2367667165 | +1.5e-6 | −1.5264644933 | +5.1e-6 |
| 35 | 6.3e-16 | 0.2367701218 | +4.9e-6 | −1.5264529803 | +1.7e-5 |
| 30 | 9.4e-14 | 0.2367812474 | +1.6e-5 | −1.5264153411 | +5.4e-5 |
| 20 | 2.1e-9 | 0.2369364994 | +1.7e-4 | −1.5258798420 | +5.9e-4 |
| 10 | 4.5e-5 | 0.2386047377 | +1.8e-3 | −1.5168645552 | +9.6e-3 |

**The offset is quantitatively explained.**
- It scales exactly as ξ1 = a1(r/Q)^{c1}, i.e. by a factor e^{5c1} = 3.27 per Δs = 5.
- It is the second-order self-coupling of the slow mode: c_loc − c1 = c1κξ1, with κ = ⟨v1, Φ_{ξ1²}⟩_{G*} = 2.74356 taken from the series (`work/kappa.py`).
- Predicted vs measured:

| run | s | predicted c1κξ1 | measured c_loc − c1 |
|---|---|---|---|
| A | 45 | 4.598e-7 | 4.6e-7 |
| A | 40 | 1.502e-6 | 1.5e-6 |
| B | 40 | −6.009e-6 | −6.0e-6 |
| B | 35 | −1.963e-5 | −2.0e-5 |

**Removing the offset.** I fit c_loc(s) = c + A(r/Q)^{c1} + B(r/Q)^{2c1}, and the same model for the tidal exponent:

| run, fit range | c (extrapolated) | c1 − c | p (tidal, extrapolated) | (2c1−2) − p |
|---|---|---|---|---|
| A, s ∈ [25,45] | 0.23676521431 | −1.7e-11 | −1.5264695660 | −5.4e-9 |
| A, s ∈ [20,45] | 0.23676521444 | −1.5e-10 | −1.5264695048 | −6.7e-8 |
| A, s ∈ [15,40] | 0.23676521476 | −4.6e-10 | −1.5264683834 | −1.2e-6 |
| A2, s ∈ [25,45] | 0.23676521431 | −1.7e-11 | −1.5264695661 | −5.3e-9 |
| B, s ∈ [25,42] | 0.23676521420 | +9.7e-11 | −1.5264695670 | −4.4e-9 |
| B, s ∈ [20,42] | 0.23676521342 | +8.8e-10 | −1.5264695095 | −6.2e-8 |

**Fitted exponents (answer to (b)).**

| quantity | direct fit, deepest window r/Q ∈ [4e-21, 4e-18] | extrapolated | prediction |
|---|---|---|---|
| slow decay exponent c | 0.2367659 ± 1.0e-6 | 0.2367652143 ± 5e-10 | 0.2367652142954 |
| tidal exponent of b''/b | −1.5264672 ± 3.5e-6 | −1.52646957 ± 1.2e-6 | 2c − 2 = −1.5264695714 |

- The direct-fit errors are the drift between adjacent windows, which is set by the known (r/Q)^c nonlinear correction.
- The extrapolated errors are the spread over fit ranges and over runs A and B.
- So b''/b ∝ r^{−1.5265} diverges as r → 0.

**Control run C (a1 = 0).** With the slow mode switched off, the slowest excited mode is c2.
- The deepest-window slope is 0.5325677191516 ± 7.5e-14; extrapolated 0.532567719152449, against c2 = 0.5325677191524.
- b''/b ∝ r^{−0.934864561695}, i.e. r^{2c2−2} with 2c2 − 2 = −0.9348645617.
- So the procedure resolves which mode sets the tidal exponent. In a generic exterior (a1 ≠ 0) it is the c ≈ 0.2368 mode.

**Verdict, Chunk 2:**
- (a) The attractor and spectrum are reproduced to all quoted digits, with c3 = 1 exactly.
- (b) Regular, asymptotically flat extremal exteriors were built on the stable manifold and integrated outward with the full equations, keeping the constraint residual ≤ 1.4e-26 relative to |φ_s|². On their near-horizon part:
  - the slowest mode decays as r^c with c = 0.2367652143 ± 5e-10 (extrapolated; direct deepest-window fit 0.2367659 ± 1e-6);
  - b''/b ∝ r^{2c−2}, with exponent −1.52646957 ± 1.2e-6 (direct fit −1.5264672 ± 3.5e-6).
- No discrepancy with the stated claims.
- Caveat for reproduction: linearised initial data at a deep starting radius is not adequate (fast-mode runaway). High-order stable-manifold data, or a much shallower start, is required.

**Files (all in `work/`):**
- `chunk2a.py` / `chunk2a.log` / `attractor.json`: attractor and spectrum.
- `radial.py`: equations, residuals, GBS integrator.
- `param.py`: stable-manifold series; `manifold_L2.6.json` holds the coefficients.
- `chunk2b2.py`: integration driver.
- `run_{A,A2,B,C}.log` and `traj_{A,A2,B,C}.jsonl`: run logs and full trajectories at 55 digits.
- `chunk2c.py`, `fits_{A,A2,B,C}.log`: fits and diagnostics; `fits_A2.log` also contains the A-vs-A2 comparison.
- `kappa.py` / `kappa.log`: predicted nonlinear offset.
- `chunk2b.py`: the first attempt with linear data.
- `validate.log`: the cross-validation output.

