"""Render the requested English report from checked canonical numerical records."""
import json
import re
from pathlib import Path
import mpmath as mp
ROOT=Path(__file__).resolve().parent
mp.mp.dps=80
def load(n):return json.loads((ROOT/n).read_text(encoding='utf-8'))
def fmt(x,n=10):return mp.nstr(mp.mpf(x),n)
def vector(v,n=14):return '('+', '.join(fmt(x,n) for x in v)+')'
def link(n):return f'[{n}]({n})'
s=load('summary.json');v=load('verification.json');b=load('benchmark.json');p=load('fold_provenance.json')
a=load('all_results.json')['records'];e=next(r for r in a if r['status']=='lost_strict_minimum')
e1000=next(r for r in a if r['model']=='degree18' and r['accepted_index']==205 and r['threshold']==1000)
diag=load('exception_diagnosis.json');sens=load('sensitivity_checks.json');wl=load('wolfram_endpoints.json')
assert v['status']==b['status']==sens['status']==wl['status']=='PASS'
assert sens['completed']==sens['selected_cases']==14 and wl['cases']==146
table=[];ranges=[]
for r in s['summary']:
    name='Bicubic' if r['model']=='bicubic' else 'Degree 18'
    table.append('| '+ ' | '.join([name,str(r['threshold']),f"{r['survived']}/{r['total']}",
        *[fmt(r[k],10) for k in ['max_abs_delta_c_min','median_abs_delta_c_min','max_abs_delta_c_any','median_abs_delta_c_pooled','median_member_max_abs_delta_c']]])+' |')
    ranges.append('| '+' | '.join([name,str(r['threshold']),
        '–'.join(fmt(x,11) for x in r['classical_volume_range']),
        ' to '.join(fmt(x,11) for x in r['c_min_after_range'])])+' |')
report=rf'''**At classical volume threshold (D\ge100), 35/35 bicubic and 37/38 degree-18 sampled minima remain strict minima through the full prescribed correction. At (D\ge1000), all 73 survive.** All 146 critical-point continuations reach (s=1). The sole loss of stability is a degree-18 branch crossing at (s=0.5345496887115003), after which the sampled branch is a saddle. **No minimum–saddle fold was found in these 146 continuations.** The historical fold at (s=0.409604188683) belongs to the different, continuously dilated 18-U case with classical (D=10).

**Fold provenance.** The historical record selects `degree18_certified.json` → `accepted[22]`, `charge_index = 20`, the 18-U representative. Its original charges, in the order ((q_0,q_1,q_2;p^0,p^1,p^2)), are

\[
(0,-7,-8;-4,8,-7),\qquad D_0=0.834840275716810381153096255820.
\]

Both `correction_survey.py` and `alpha_fold.py` use the continuous dilation (L=(10/D_0)^{{1/3}}=2.2880501317251365\ldots), producing classical (D=10) and the charges

\[
(0,-36.6462138370119,-41.8813872422993;
-4,18.3044010538011,-16.0163509220760).
\]

These dilated charges are not integers. `degree18_alpha_fold.json` records

\[
s_\mathrm{{fold}}=0.409604188682531220717008698203\ldots,\qquad
\epsilon_\mathrm{{fold}}=-0.53593679541210944\ldots,
\]

with **corrected volume at the fold** (D=5.3576965875315883\ldots). Thus (D=10) is the classical starting volume. A fresh high-precision augmented solve reproduces the fold; the metric stays positive, one Hessian eigenvalue vanishes, and the other three are approximately (2.28637942018,2.83364937874,11.8137116788). The nonzero projected parameter derivative and cubic derivative support a nondegenerate minimum–saddle fold. Full charges, points, source locators, and the recheck are saved in {link('fold_provenance.json')} and {link('historical_fold_recheck.json')}.

**Full-sample results.** Each of the original 35 bicubic and 38 degree-18 strict unaligned minima is retained as a separate member. For each threshold (T\in\{{100,1000\}}), the calculation selects the smallest positive integer (L) satisfying (L^3D_0\ge T), verifies ((L-1)^3D_0<T), and applies exactly

\[
t\mapsto Lt,\qquad
(q_0,q_a,p^0,p^a)\mapsto(L^3q_0,L^2q_a,p^0,Lp^a).
\]

All resulting charges are integers. The spectra below use ascending eigenvalue order, (c_i=(-1+\sqrt{{1+4h_i}})/2), and endpoint shifts (Delta c_i=c_i(1)-c_i(0)). Statistics are **absolute shifts over all continued endpoints**, including the one saddle. “Pooled median” uses all (4N) exponent shifts; “median member maximum” is the median of (max_i|Delta c_i|) across the (N) members. Statistics restricted to surviving minima are also retained in `summary.json`.

| Threefold | Classical threshold (T) | Strict survivors | Max (|Delta c_\min|) | Median (|Delta c_\min|) | Max (|Delta c_i|), all modes | Pooled median (|Delta c_i|) | Median member maximum |
|---|---:|---:|---:|---:|---:|---:|---:|
{chr(10).join(table)}

Integer dilations give the following actual classical volumes and corrected smallest exponents:

| Threefold | (T) | Actual classical (D) range | (c_\min(1)) range |
|---|---:|---:|---:|
{chr(10).join(ranges)}

Exactly **one** (c_\min) leaves ((0,1)): the degree-18 (T=100) member detailed below, which reaches zero and becomes negative. No other sampled continuation node or endpoint leaves this interval, and none crosses the upper boundary (c_\min=1). Per-member integer charges, (L), volumes, classical and corrected (h,c) spectra, largest exponent shifts, and stability records are in {link('all_results.json')} and {link('member_results.csv')}.

**The only non-surviving minimum.** This is `degree18_certified.json` → `accepted[205]`, `charge_index = 206`, `discovery_index = 205` (all indices are those stored in the source; `accepted[...]` is zero-based).

- Original charges: ((8,-4,5;-6,2,8)); original classical volume (D_0=0.00261928868877210384285\ldots).
- At (T=100): (L=34), charges ((314432,-4624,5780;-6,68,272)), and classical (D={fmt(e['classical_volume'],17)}).
- (c_\min(0)={fmt(e['c_min_before'],17)}). Stability is lost at (s_*={fmt(diag['stability_boundary']['s'],32)}), with (D(s_*)={fmt(diag['stability_boundary']['volume'],17)}).
- The continued branch reaches (s=1) with (D={fmt(e['corrected']['volume'],17)}), (c_\min(1)={fmt(e['c_min_after'],17)}), and (max_i|Delta c_i|={fmt(e['max_abs_delta_c'],13)}).
- Its corrected spectra at (s=1) are

\[
h={vector(e['corrected']['h'],15)},
\]
\[
c={vector(e['corrected']['c'],15)}.
\]

This is numerically resolved as a **transcritical stability exchange**, not a minimum–saddle fold: two nearby stationary branches exist on both sides of (s_*). At (s=0.5345), their smallest (h) values are approximately (+2.6799260\times10^{{-8}}) and (-2.6799090\times10^{{-8}}); at (s=0.5346), the tracked branch has (-2.7135136\times10^{{-8}}) and the other branch has (+2.7135310\times10^{{-8}}). The projected parameter derivative at the crossing tends to zero under increased precision, unlike the historical (D=10) fold. The sampled branch was followed through the crossing with a secant predictor and 100-digit Newton refinement; no switch to the other minimum was used to count survival.

The same original member **survives at (T=1000)**: (L=73), charges ((3112136,-21316,26645;-6,146,584)), classical (D={fmt(e1000['classical_volume'],17)}), and (c_\min(1)={fmt(e1000['c_min_after'],17)}). There are no other non-surviving members, unresolved continuations, or full-sample fold events. The detailed classification evidence is in {link('exception_diagnosis.json')}.

**Required B-U cross-check.** The archived `bicubic_alpha.json` unaligned (D=100) result was reproduced **before** the full-sample runs. Its classical and corrected exponent spectra are

\[
c(0)={vector(b['classical']['c'],15)},
\]
\[
c(1)={vector(b['corrected']['c'],15)}.
\]

The corrected volume is (D={fmt(b['corrected']['volume'],17)}). Against the archived values, the maximum absolute differences are (1.93\times10^{{-59}}) in (c), (4.69\times10^{{-59}}) in (h), (7.18\times10^{{-59}}) in coordinates, and (2.66\times10^{{-57}}) in volume, all below the declared (10^{{-48}}) comparison tolerance.

There is a charge/volume mismatch in the originally specified benchmark: the stated integer charges ((-5000,600,-400;6,30,-20)) are the B-U seed dilated by (L=10), so their classical volume is **(D=210.34961377399416\ldots)**. The archived exact-(D=100) benchmark instead uses the noninteger dilation (L=7.8046379322224721\ldots). Both cases were checked separately; the stated integer-charge case remains a strict minimum and has corrected (c_\min={fmt(b['user_stated_integer_charges']['corrected']['c'][0],17)}). See {link('benchmark.json')}.

**Numerical verification and scope.** The main continuations use 70 decimal digits, (Delta s\le0.02), exact integer charges, and (epsilon=\chi\zeta(3)/(16\pi^3)) evaluated at working precision. Newton convergence requires the invariant gradient residual (sqrt{{\partial V^T G^{{-1}}\partial V}}/V<10^{{-55}}). All {v['total_nodes']:,} authoritative continuation nodes pass the geometry and residual checks; the largest residual is (9.90\times10^{{-56}}). The Kähler-cone coordinates, metric eigenvalues, (V), and (8D-4\epsilon_\mathrm{{eff}}) stay positive. Near the exceptional crossing, the calculation uses 100–120 digits.

An independent Wolfram Language calculation constructs (V) directly from (K=-\log(8D-4\epsilon)) and the holomorphic superpotential (W=q_\Lambda X^\Lambda-p^\Lambda F_\Lambda), differentiates it with `D`, and computes the generalized spectrum through `CholeskyDecomposition` and `Eigenvalues`. **All 146 endpoints pass** at tolerance (10^{{-48}}); maximum discrepancies are (2.13\times10^{{-68}}) in (h) and (2.19\times10^{{-69}}) in (c). Tiny numerical zero blocks were removed only after measuring their scale; the largest discarded matrix norm, (2.83\times10^{{-70}}), is included in the comparison bound. Fourteen cases covering the largest shifts and the smallest/uppermost positive (c_\min) values were also rerun with 90 digits and (Delta s=0.01); all pass, with endpoint exponent differences below (6.71\times10^{{-56}}).

These are high-precision numerical continuation results for the prescribed perturbative prepotential, not an interval proof between continuation nodes or an all-charge classification. Worldsheet instantons and spacetime higher-derivative terms are outside this calculation. A large total (D) alone does not guarantee that every individual cycle is large.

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
'''
# Raw f-strings preserve LaTeX, so collapse only the deliberately doubled slash
# used in this source for readable patch transport, leaving filesystem paths intact.
report=report.replace('\\\\','\\')
def format_inline_math(text):
    """Format the template's parenthesized mathematics; preserve code and links."""
    slash=chr(92)
    math_prefix=re.compile(r'^(?:[A-Za-z](?:$|[=^_,(\\])|4N$|Delta |epsilon=|sqrt|max_i|[+-]?[0-9]|[(][q0-9+-])')
    output=[];display=False
    for line in text.splitlines():
        if line==slash+'[': display=True
        if display:
            output.append(line)
            if line==slash+']':display=False
            continue
        rendered=[];i=0;code=False
        while i<len(line):
            if line[i]=='`':code=not code;rendered.append(line[i]);i+=1;continue
            if line[i]!='(' or code:
                rendered.append(line[i]);i+=1;continue
            depth=1;j=i+1
            while j<len(line) and depth:
                if line[j]=='(':depth+=1
                elif line[j]==')':depth-=1
                j+=1
            if depth:rendered.append(line[i:]);break
            body=line[i+1:j-1]
            if (i==0 or line[i-1]!=']') and (math_prefix.match(body) or body.startswith('|') or body.startswith('(L-1)')):
                body=re.sub(r'(?<!\\)\b(Delta|epsilon|sqrt|max_i)\b',lambda m:slash+m.group(1),body)
                body=re.sub(r'\|([^|]*)\|',lambda m:slash+'lvert '+m.group(1)+slash+'rvert',body)
                rendered.append(slash+'('+body+slash+')')
            else:rendered.append(line[i:j])
            i=j
        output.append(''.join(rendered))
    return '\n'.join(output)+'\n'
report=format_inline_math(report)
(ROOT/'REPORT.md').write_text(report,encoding='utf-8')
print('REPORT.md written:',len(report.split()),'words',flush=True)
