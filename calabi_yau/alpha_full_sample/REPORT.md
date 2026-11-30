**At classical volume threshold \(D\ge100\), 35/35 bicubic and 37/38 degree-18 sampled minima remain strict minima through the full prescribed correction. At \(D\ge1000\), all 73 survive.** All 146 critical-point continuations reach \(s=1\). The sole loss of stability is a degree-18 branch crossing at \(s=0.5345496887115003\), after which the sampled branch is a saddle. **No minimum–saddle fold was found in these 146 continuations.** The historical fold at \(s=0.409604188683\) belongs to the different, continuously dilated 18-U case with classical \(D=10\).

**Fold provenance.** The historical record selects `degree18_certified.json` → `accepted[22]`, `charge_index = 20`, the 18-U representative. Its original charges, in the order \((q_0,q_1,q_2;p^0,p^1,p^2)\), are

\[
(0,-7,-8;-4,8,-7),\qquad D_0=0.834840275716810381153096255820.
\]

Both `correction_survey.py` and `alpha_fold.py` use the continuous dilation \(L=(10/D_0)^{1/3}=2.2880501317251365\ldots\), producing classical \(D=10\) and the charges

\[
(0,-36.6462138370119,-41.8813872422993;
-4,18.3044010538011,-16.0163509220760).
\]

These dilated charges are not integers. `degree18_alpha_fold.json` records

\[
s_\mathrm{fold}=0.409604188682531220717008698203\ldots,\qquad
\epsilon_\mathrm{fold}=-0.53593679541210944\ldots,
\]

with **corrected volume at the fold** \(D=5.3576965875315883\ldots\). Thus \(D=10\) is the classical starting volume. A fresh high-precision augmented solve reproduces the fold; the metric stays positive, one Hessian eigenvalue vanishes, and the other three are approximately \(2.28637942018,2.83364937874,11.8137116788\). The nonzero projected parameter derivative and cubic derivative support a nondegenerate minimum–saddle fold. Full charges, points, source locators, and the recheck are saved in [fold_provenance.json](fold_provenance.json) and [historical_fold_recheck.json](historical_fold_recheck.json).

**Full-sample results.** Each of the original 35 bicubic and 38 degree-18 strict unaligned minima is retained as a separate member. For each threshold \(T\in\{100,1000\}\), the calculation selects the smallest positive integer \(L\) satisfying \(L^3D_0\ge T\), verifies \((L-1)^3D_0<T\), and applies exactly

\[
t\mapsto Lt,\qquad
(q_0,q_a,p^0,p^a)\mapsto(L^3q_0,L^2q_a,p^0,Lp^a).
\]

All resulting charges are integers. The spectra below use ascending eigenvalue order, \(c_i=(-1+\sqrt{1+4h_i})/2\), and endpoint shifts \(\Delta c_i=c_i(1)-c_i(0)\). Statistics are **absolute shifts over all continued endpoints**, including the one saddle. “Pooled median” uses all \(4N\) exponent shifts; “median member maximum” is the median of \(\max_i\lvert \Delta c_i\rvert\) across the \(N\) members. Statistics restricted to surviving minima are also retained in `summary.json`.

| Threefold | Classical threshold \(T\) | Strict survivors | Max \(\lvert \Delta c_\min\rvert\) | Median \(\lvert \Delta c_\min\rvert\) | Max \(\lvert \Delta c_i\rvert\), all modes | Pooled median \(\lvert \Delta c_i\rvert\) | Median member maximum |
|---|---:|---:|---:|---:|---:|---:|---:|
| Bicubic | 100 | 35/35 | 0.005273679385 | 0.002080044911 | 0.009185955672 | 0.002272203383 | 0.005359273694 |
| Bicubic | 1000 | 35/35 | 0.0005526087877 | 0.0002377653076 | 0.001056898253 | 0.0002491273803 | 0.0005589079441 |
| Degree 18 | 100 | 37/38 | 0.05963057737 | 0.008379361162 | 0.05963057737 | 0.006832444179 | 0.01714819731 |
| Degree 18 | 1000 | 38/38 | 0.008647004809 | 0.0009326670923 | 0.008647004809 | 0.0007665934628 | 0.001876785822 |

Integer dilations give the following actual classical volumes and corrected smallest exponents:

| Threefold | \(T\) | Actual classical \(D\) range | \(c_\min(1)\) range |
|---|---:|---:|---:|
| Bicubic | 100 | 100.23580615–181.38566444 | 0.00028822927346 to 0.98728185311 |
| Bicubic | 1000 | 1000.1042904–1398.5631732 | 0.00023961932553 to 0.98560773092 |
| Degree 18 | 100 | 102.84505062–184.90573715 | -0.00025511193874 to 0.98805221699 |
| Degree 18 | 1000 | 1011.9593173–1434.2836772 | 0.00023028255948 to 0.98547290283 |

Exactly **one** \(c_\min\) leaves \((0,1)\): the degree-18 \(T=100\) member detailed below, which reaches zero and becomes negative. No other sampled continuation node or endpoint leaves this interval, and none crosses the upper boundary \(c_\min=1\). Per-member integer charges, \(L\), volumes, classical and corrected \(h,c\) spectra, largest exponent shifts, and stability records are in [all_results.json](all_results.json) and [member_results.csv](member_results.csv).

**The only non-surviving minimum.** This is `degree18_certified.json` → `accepted[205]`, `charge_index = 206`, `discovery_index = 205` (all indices are those stored in the source; `accepted[...]` is zero-based).

- Original charges: \((8,-4,5;-6,2,8)\); original classical volume \(D_0=0.00261928868877210384285\ldots\).
- At \(T=100\): \(L=34\), charges \((314432,-4624,5780;-6,68,272)\), and classical \(D=102.94852262349877\).
- \(c_\min(0)=0.00028293737465695032\). Stability is lost at \(s_*=0.53454968871150030182983781792654\), with \(D(s_*)=103.79376382887569\).
- The continued branch reaches \(s=1\) with \(D=104.52699664633643\), \(c_\min(1)=-0.00025511193874280319\), and \(\max_i\lvert \Delta c_i\rvert=0.01903260935188\).
- Its corrected spectra at \(s=1\) are

\[
h=(-0.000255046856641514, 1.99687465228382, 2.05746006827437, 6.08195910941776),
\]
\[
c=(-0.000255111938742803, 0.998957855406156, 1.01903260935188, 2.01633843300494).
\]

This is numerically resolved as a **transcritical stability exchange**, not a minimum–saddle fold: two nearby stationary branches exist on both sides of \(s_*\). At \(s=0.5345\), their smallest \(h\) values are approximately \(+2.6799260\times10^{-8}\) and \(-2.6799090\times10^{-8}\); at \(s=0.5346\), the tracked branch has \(-2.7135136\times10^{-8}\) and the other branch has \(+2.7135310\times10^{-8}\). The projected parameter derivative at the crossing tends to zero under increased precision, unlike the historical \(D=10\) fold. The sampled branch was followed through the crossing with a secant predictor and 100-digit Newton refinement; no switch to the other minimum was used to count survival.

The same original member **survives at \(T=1000\)**: \(L=73\), charges \((3112136,-21316,26645;-6,146,584)\), classical \(D=1018.9478278400575\), and \(c_\min(1)=0.00023028255947993425\). There are no other non-surviving members, unresolved continuations, or full-sample fold events. The detailed classification evidence is in [exception_diagnosis.json](exception_diagnosis.json).

**Required B-U cross-check.** The archived `bicubic_alpha.json` unaligned \(D=100\) result was reproduced **before** the full-sample runs. Its classical and corrected exponent spectra are

\[
c(0)=(0.23676521429544, 0.532567719152444, 1.0, 1.76124806196503),
\]
\[
c(1)=(0.242442035059599, 0.531282709717551, 1.00579742755775, 1.76078071937062).
\]

The corrected volume is \(D=100.39509255614606\). Against the archived values, the maximum absolute differences are \(1.93\times10^{-59}\) in \(c\), \(4.69\times10^{-59}\) in \(h\), \(7.18\times10^{-59}\) in coordinates, and \(2.66\times10^{-57}\) in volume, all below the declared \(10^{-48}\) comparison tolerance.

There is a charge/volume mismatch in the originally specified benchmark: the stated integer charges \((-5000,600,-400;6,30,-20)\) are the B-U seed dilated by \(L=10\), so their classical volume is **\(D=210.34961377399416\ldots\)**. The archived exact-\(D=100\) benchmark instead uses the noninteger dilation \(L=7.8046379322224721\ldots\). Both cases were checked separately; the stated integer-charge case remains a strict minimum and has corrected \(c_\min=0.23947366885700014\). See [benchmark.json](benchmark.json).

**Numerical verification and scope.** The main continuations use 70 decimal digits, \(\Delta s\le0.02\), exact integer charges, and \(\epsilon=\chi\zeta(3)/(16\pi^3)\) evaluated at working precision. Newton convergence requires the invariant gradient residual \(\sqrt{\partial V^T G^{-1}\partial V}/V<10^{-55}\). All 7,456 authoritative continuation nodes pass the geometry and residual checks; the largest residual is \(9.90\times10^{-56}\). The Kähler-cone coordinates, metric eigenvalues, \(V\), and \(8D-4\epsilon_\mathrm{eff}\) stay positive. Near the exceptional crossing, the calculation uses 100–120 digits.

An independent Wolfram Language calculation constructs \(V\) directly from \(K=-\log(8D-4\epsilon)\) and the holomorphic superpotential \(W=q_\Lambda X^\Lambda-p^\Lambda F_\Lambda\), differentiates it with `D`, and computes the generalized spectrum through `CholeskyDecomposition` and `Eigenvalues`. **All 146 endpoints pass** at tolerance \(10^{-48}\); maximum discrepancies are \(2.13\times10^{-68}\) in \(h\) and \(2.19\times10^{-69}\) in \(c\). Tiny numerical zero blocks were removed only after measuring their scale; the largest discarded matrix norm, \(2.83\times10^{-70}\), is included in the comparison bound. Fourteen cases covering the largest shifts and the smallest/uppermost positive \(c_\min\) values were also rerun with 90 digits and \(\Delta s=0.01\); all pass, with endpoint exponent differences below \(6.71\times10^{-56}\).

These are high-precision numerical continuation results for the prescribed perturbative prepotential, not an interval proof between continuation nodes or an all-charge classification. Worldsheet instantons and spacetime higher-derivative terms are outside this calculation. A large total \(D\) alone does not guarantee that every individual cycle is large.

**Files.** All new files are in this folder. Original survey inputs were read-only, imported with bytecode writing disabled, and their recorded SHA-256 hashes are unchanged.

- `REPORT.md`: this report.
- `all_results.json`, `member_results.csv`: canonical results for all 146 continuations, including every endpoint spectrum.
- `summary.json`, `verification.json`: full-precision group statistics, survivor-only statistics, coverage, residual checks, and input-hash verification.
- `bicubic_results.jsonl`, `degree18_results.jsonl`: resumable result events. **The last event for each `case_id` is authoritative**; the degree-18 exception's final event supersedes the preliminary determinant-zero/fold candidate.
- `bicubic_steps.jsonl`, `degree18_steps.jsonl`: incremental original continuation traces; `degree18_exception_steps.jsonl` is the authoritative replacement trace for the resolved crossing. `degree18_rejected.jsonl` retains rejected attempts.
- `inputs.json`, `fold_provenance.json`, `historical_fold_recheck.json`, `benchmark.json`, `exception_diagnosis.json`: input inventory, historical provenance, fold recheck, required benchmark, and exceptional-branch evidence.
- `sensitivity_checks.json`, `wolfram_benchmark.json`, `wolfram_endpoints.json`: independent and increased-precision verification results.
- `inspect_sources.py`, `continue_sample.py`, `diagnose_exception.py`, `summarize_verify.py`, `sensitivity_checks.py`, `build_report.py`, `final_qa.py`: reproducible preparation, continuation, diagnosis, statistics, and delivery scripts. `wolfram_check.wl` and `wolfram_endpoints.wl` reproduce the independent Wolfram checks.
- `bicubic_complete.json`, `degree18_complete.json`, `artifact_manifest.json`, `final_qa.json`: run completion records, artifact hashes, and final read-back checks.

To reproduce or resume, use `python -I` with, in order, `inspect_sources.py`, `continue_sample.py --benchmark`, both `continue_sample.py --model bicubic` and `continue_sample.py --model degree18`, `diagnose_exception.py`, `summarize_verify.py`, and `sensitivity_checks.py`. Evaluate `Get[".../wolfram_endpoints.wl"]` in a Wolfram Language kernel, then run `build_report.py` and `final_qa.py`. The continuation commands skip completed cases and resume saved steps.
