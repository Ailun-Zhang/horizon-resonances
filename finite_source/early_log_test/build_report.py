"""Generate the requested report from saved, verified numerical results."""
import sys
sys.dont_write_bytecode = True
import json
import hashlib
from decimal import Decimal as D, getcontext
from pathlib import Path

getcontext().prec = 90
HERE = Path(__file__).resolve().parent
PROD = HERE.parent / 'production'
data = json.loads((HERE / 'results.json').read_text())
rows = data['results']
verification = json.loads((HERE / 'verification.json').read_text())
stress = json.loads((HERE / 'truncation_check.json').read_text())
assert verification['all_passed'] and len(verification['checks']) == 18
assert data['inputs_unchanged']
assert all(hashlib.sha256((PROD / p.replace('\\', '/')).read_bytes()).hexdigest() == h
           for p, h in data['input_sha256_before'].items())
assert sum(len(r['early']) for r in rows) == 220
assert all(D(e['abs_over_low_analytic_scale']) < D('1e-12') for r in rows for e in r['early'])


def sci(x, digits=3):
    return format(D(x), f'.{digits-1}E').replace('E+', 'e+').replace('E-', 'e-')


def short(key):
    model, direction, amplitude = key.split('_')
    return {'exp_axis': 'EA', 'exp_generic': 'EG', 't3_axis': 'T3',
            'delayed_diagonal': 'D'}[model+'_'+direction] + ' ' + amplitude


def subset(ch, variant):
    return [r for r in rows if r['channel'] == ch and r['variant'] == variant]


lines = [
'**Earlier thermal logarithms: finite-source refit results (2026-11-03).**',
'',
'**The requested refits do not establish a robust logarithm below order five.** All 220 added coefficients are numerically negligible relative to the low-order analytic coefficients: the largest ratio is **7.09e-15**. They are nevertheless nonzero, and many exceed the propagated production data-error floor. Thus these results support a scale-limited numerical null result; they do **not** establish exact absence of earlier logarithms.',
'',
'**For the 19 sources with a nonzero predicted fifth-order coefficient, the largest relative change in F-derived C_F is 8.22014e-6 = 0.000822014% (8.22 ppm)**, at `delayed_diagonal_0.05` when all three early terms are added. Including the three protected near-zero controls, the literal largest relative change is **622.409 = 62,240.9%**, at `t3_axis_0.3`; its absolute change is only **5.60279e-13**, from a primary coefficient of −9.00179e-16. Relative stability is therefore meaningful separately for the nonzero-signal sources.',
'',
'The calculation used `python -I`, read-only imports of production `extraction.py`/`thermal.py` and vendored python-flint, and **160 decimal digits**. The last record per temperature index was retained. Each fit uses the same 42 temperatures selected by 0.001 ≤ ϑ ≤ 0.06, RN subtraction, and the production basis with `p=27, logstop=9`. All 44 primary F/S coefficients reproduce the strings in `data/coefficients.csv` exactly.',
'',
'Variant **A** adds `(3,1),(4,1)` to F; variant **B** adds `(2,1),(3,1),(4,1)`. `basis()` automatically shifts these powers down by one in S. The calls are `fit(rows,27,"0.06",channel=channel,logstop=9,extra_terms=extras)`. F has 39/40 columns and 3/2 residual degrees of freedom in A/B; S has 38/39 columns and 4/3 degrees of freedom. Production rejects F–B solely because its guard requires three residual degrees of freedom. For that case an in-memory copy relaxes only this guard; independent QR verifies full column rank. The production files were unchanged.',
'',
'For a fitted coefficient a_j, its ℓ¹ regression gain is G_j = Σᵢ|w_ji|, where a_j = Σᵢw_ji y_i for RN-subtracted data y. At fixed temperatures and basis, |δa_j| ≤ G_j‖δy‖∞. Gains below refer to the **raw F/S coefficients**; G_C refers to C_F or the S-derived equivalent C_S = −[ϑ⁴logϑ]S/(10π). Each listed early-term gain applies to **every one of the 22 series** in that row; their stored 40-significant-digit values agree across sources.',
'',
'| Channel / variant | G₁ | G₂ | G₃ | G₄ | G_C |',
'|---|---:|---:|---:|---:|---:|'
]
for ch in ('F', 'S'):
    for v, label in (('34', 'A'), ('234', 'B')):
        rr = subset(ch, v)
        gains = {e['power']: e['L1_gain'] for e in rr[0]['early']}
        for power in gains:
            assert len({e['L1_gain'] for r in rr for e in r['early'] if e['power'] == power}) == 1
        lines.append('| '+ch+' / '+label+' | '+' | '.join(sci(gains[j], 6) if j in gains else '—' for j in range(1,5))+' | '+sci(rr[0]['L1_noise_gain'],6)+' |')

lines += [
'',
'The production summary uses an empirical absolute data-error floor of 1e-48. Only **78/220** early coefficients satisfy |a_j| ≤ G_j × 1e-48: F–A 20/44, F–B 58/66, S–A 0/44, S–B 0/66. Consequently, **statistical consistency with exact zero is not demonstrated by that floor**. The floor itself is conditional, and it does not bound omitted asymptotic terms. Small least-squares residuals also do not bound that truncation bias.',
'',
'For the requested scale comparison, define A_low = max|a_n,analytic| over n=0…5 for F and n=0…4 for S, after RN subtraction, and R = max_j|a_j,early|/A_low. **Every source and variant has R < 1e-12**, a descriptive negligibility tolerance. The largest R is 7.09217e-15 in F and 5.72930e-15 in S. Against the primary nonzero C_F instead, the largest early coefficient ratio is 1.25349e-9 in F, or 1.94172e-9 after converting S coefficients to F units with a_j^F = −a_(j−1)^S/(2πj). These are coefficient-size comparisons, not confidence intervals or asymptotic bounds.',
'',
'In the tables, `EA` = exponential axis, `EG` = exponential generic, `T3` = protected t³ axis, and `D` = delayed diagonal; the number is the source amplitude. A column a_j denotes the coefficient of ϑʲlogϑ in the indicated channel. **ΔC always uses the production primary F coefficient as reference**: C_F,new − C_F,primary for F and C_S,new − C_F,primary for S. Residuals are absolute, in the fitted channel. All displayed numbers are rounded; full coefficients, gains, scales and residual vectors are saved locally.',
]
for ch in ('F', 'S'):
    for v, label in (('34', 'A'), ('234', 'B')):
        rr = subset(ch, v)
        powers = sorted(e['power'] for e in rr[0]['early'])
        lines += ['', f'{ch}, variant {label}:', '',
                  '| Source | '+' | '.join(f'a{j}' for j in powers)+' | ΔC | R | RMS / max residual |',
                  '|---|'+'---:|'*(len(powers)+3)]
        for r in rr:
            early = {e['power']: e for e in r['early']}
            ratio = max(D(e['abs_over_low_analytic_scale']) for e in r['early'])
            vals = [sci(early[j]['coefficient']) for j in powers]
            vals += [sci(r['delta_C_F_primary']), sci(ratio), sci(r['rms'])+' / '+sci(r['max_residual'])]
            lines.append('| '+short(r['key'])+' | '+' | '.join(vals)+' |')

lines += [
'',
'Across the requested refits, the largest relative changes for the 19 nonzero-signal sources all occur at `delayed_diagonal_0.05`:',
'',
'| Channel / variant | Max |ΔC|/|C_F,primary| | Percent | Largest absolute change, all sources |',
'|---|---:|---:|---:|'
]
# Avoid unescaped pipe characters inside Markdown table headings.
lines[-2] = '| Channel / variant | Max relative change | Percent | Largest absolute change, all sources |'
for ch in ('F','S'):
    for v,label in (('34','A'),('234','B')):
        rr = subset(ch,v)
        relative = max(D(r['relative_delta_C_F_primary']) for r in rr if r['model']!='t3')
        absolute = max(abs(D(r['delta_C_F_primary'])) for r in rr)
        lines.append(f'| {ch} / {label} | {sci(relative,6)} | {sci(relative*100,6)}% | {sci(absolute,6)} |')

stress_ratios = []
for r in stress:
    ref = next(x for x in rows if x['key']==r['key'] and x['channel']==r['channel'] and x['variant']=='234')
    stress_ratios += [abs(D(e['coefficient'])/D(e0['coefficient'])) for e,e0 in zip(r['early'],ref['early'])]
stress_f = next(r for r in stress if r['key']=='delayed_diagonal_0.05' and r['channel']=='F')
stress_s = next(r for r in stress if r['key']=='delayed_diagonal_0.05' and r['channel']=='S')
base = D(next(r['production_C_F'] for r in rows if r['key']=='delayed_diagonal_0.05'))
stress_percent_f = abs((D(stress_f['C_equivalent'])-base)/base)*100
stress_percent_s = abs((D(stress_s['C_equivalent'])-base)/base)*100
lines += [
'',
'The largest absolute changes above occur at `exp_axis_0.3`. In the protected controls, the maximum absolute shifts are 5.60279e-13 for F and 8.68614e-13 for S. The S-derived largest relative change over all 22 sources is 964.935 at `t3_axis_0.3`, again reflecting division by a near-zero primary coefficient. Using each S primary as its own reference gives a maximum nonzero-signal relative change of 1.27359e-5.',
'',
f'A supplementary truncation check on `exp_axis_0.3`, `delayed_diagonal_0.05`, and `t3_axis_0.3` retained variant B and the same sample/column counts, but replaced the two highest analytic powers with the next two subleading logarithms (`p=25, logstop=10`). The early coefficients grew by factors {min(stress_ratios):.1f}–{max(stress_ratios):.0f}; at delayed amplitude 0.05, C_F shifted by {stress_percent_f:.4f}% and C_S by {stress_percent_s:.4f}% relative to the original F primary. This demonstrates substantial dependence on truncation choices. **The 8.22 ppm stability claim is restricted to the two requested additions to the production basis.** The supplementary check does not identify the correct asymptotic remainder.',
'',
'Independent 160-digit mpmath Householder QR checked 18 fits: both requested variants and the supplementary truncation basis, both channels, for those three sources. All have full column rank. Early and leading-log coefficients agree with FLINT to at least 55 significant digits; early gains agree within 1e-38 relative, and stored leading gains and RMS residuals within 1e-23. All 132 main fits also passed a regression-weight normalization check. Local Wolfram Language verification returned `True` for `FullSimplify[D[t^j Log[t],t] == t^(j-1)(j Log[t]+1), Assumptions -> t>0 && Element[j,Integers] && j>=2]`, giving entropy factors −4π, −6π, −8π, −10π; an exact pseudoinverse example verified the ℓ¹ sensitivity normalization.',
'',
'The supported conclusion is that **no stable, appreciable early-log signal is resolved in these fits**. Tiny early logarithms remain unexcluded, particularly outside the sampled temperature window. The requested test strengthens the numerical evidence beyond a basis that forbids early logs, while leaving a uniform fixed-source absence theorem unproved.',
'',
'Reproduce from this directory with:',
'',
'```powershell',
"python -I .\\run_earlylog.py",
"python -I .\\check_truncation.py",
"python -I .\\verify_earlylog.py",
"python -I .\\build_report.py",
'```',
'',
'Artifacts: [earlylog_coefficients.csv](earlylog_coefficients.csv) contains all 88 requested augmented fits; [results.json](results.json) contains all 132 main fits, full residual vectors, and before/after SHA-256 hashes of the 25 inputs; [verification.json](verification.json), [truncation_check.json](truncation_check.json), and [wolfram_check.json](wolfram_check.json) record the checks. All writes stayed in this folder; Python bytecode generation was disabled before production imports.'
]
report = '\n'.join(lines)+'\n'
(HERE / 'REPORT.md').write_text(report, encoding='utf-8')
assert len(rows) == 132 and all(len(subset(c,v)) == 22 for c in ('F','S') for v in ('34','234'))
assert sum(e['within_conditional_floor'] for r in rows for e in r['early']) == 78
print('REPORT.md written;', len(report.split()), 'whitespace-delimited words;',len(verification['checks']),'QR checks passed')
