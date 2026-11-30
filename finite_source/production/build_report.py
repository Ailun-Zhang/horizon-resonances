"""Build the compact final report from checked full-precision data."""
import json
from decimal import Decimal,getcontext
from pathlib import Path
ROOT=Path(__file__).resolve().parent
getcontext().prec=100

def sci(x,d=3):return f'{float(x):.{d}e}'
def main():
    result=json.loads((ROOT/'data'/'results.json').read_text());qa=json.loads((ROOT/'data'/'delivery_checks.json').read_text())
    if not qa['all_pass']:raise RuntimeError('Delivery checks must pass before final report')
    rows=result['summaries'];st=qa['statistics'];conv=[json.loads(l) for l in (ROOT/'data'/'convergence.jsonl').read_text().splitlines()]
    nonnull=[r for r in rows if r['ratio'] is not None]
    maxdev=max(abs(Decimal(r['ratio'])-1) for r in nonnull)
    maxerr=max(Decimal(r['ratio_error']) for r in nonnull)
    maxfs=max(abs(Decimal(r['C_F'])-Decimal(r['C_from_S']))/abs(Decimal(r['C_predicted'])) for r in nonnull)
    maxgain=max(Decimal(r['conditional_numerical_floor'])/Decimal('1e-48') for r in rows)
    null=[r for r in rows if r['model']=='t3'];nullbound=max(abs(Decimal(r['C_F']))+Decimal(r['error_estimate']) for r in null)
    lines=['# Fixed-finite-source thermal logarithm — production report',
      '*2026-11-03 · Q=1 · 22 sources · 48 temperatures each · 1,056 accepted thermal points*','',
      f'**Result.** The thermal data support the conjectured resummed coefficient at every tested nonzero source. Primary free-energy ratios differ from one by at most {sci(maxdev,2)}; all lie inside the deliberately broader systematic envelopes below (largest relative envelope {100*float(maxerr):.2f}%). Independently fitted entropy agrees: the largest relative F/S coefficient difference is {sci(maxfs,2)}. The protected model is consistent with zero, with worst-case bound |C| ≤ {sci(nullbound,2)}. These are numerical tests over a finite temperature interval, not a uniform asymptotic theorem.','',
      '**Method and independent amplitude.** Production uses Chebyshev collocation in s=log[(u+k)/(2k)]/L, L=log[(1+k)/(2k)]. The scalar differential operator becomes a∂²_s+L∂_s with a=(u−k)/(u+k). Regularity is imposed at the exact horizon, avoiding an offset; k is an additional Newton unknown enforcing each physical-temperature target. The production arithmetic is 80 decimal digits, with '+str(st['N_min'])+'–'+str(st['N_max'])+' intervals. Analytic Jacobians provide fixed-source k sensitivities for the first-law test; no high-order numerical differentiation is used. Target-connection terms are retained for t³.','',
      r'For the independent extremal calculation, solve the stable Hamilton–Jacobi branch $v=W^2+G^{ij}W_iW_j$, $W(0)=1$, and the amplitude equation $G^{ij}W_iH_j=WH$. Since $z=u/g$ and $z(1)=1$, $A=H(\xi)$ with canonical normalization. This is independent of all thermal fits and implements the regular branch with $y=z^2[B+\Gamma(A,A)\log z]+\cdots$. Order-100/110-digit series versus order-140/150-digit series differ by at most $1.38\times10^{-64}$ in A. Exact-equation Wolfram shooting/integration agrees to 29–41 digits. Thus the requested 20 digits are supported numerically; the series tail is not rigorously enclosed. For example, axis $A(0.3)=0.31005940695317581180678244915206412311$. Wolfram verifies $A=\epsilon+(277/750)\epsilon^3+O(\epsilon^5)$ exactly.', '',
      '**Thermodynamic and convergence checks.** For a general target, with h=g_h, a=φ′_h, p=g′_h, and Vᶦ=Gⁱʲvⱼ, differentiation at the horizon gives', '',
      r'$$\phi_h^{\prime\prime}=\frac{(\partial V)a/(2h^2)-Vp/h^3-2a-2k\mathcal C(a,a)}{4k},\qquad g_h^{\prime\prime}=-hG(a,a).$$','',
      'The independent NDSolve/FindRoot implementation uses this second-order start. Selected absolute differences are:', '',
      '| Check | Comparison | abs(ΔF) | abs(ΔS) |','|---|---|---:|---:|']
    specs=[('Exponential axis, ε=.1, k=.05','exp','0.05',['0.1','0'],60,80),('Exponential axis, ε=.3, k=.001','exp','0.001',['0.3','0'],152,176),('Exponential generic, ε=.3, k=.001','exp','0.001',['0.24','0.18'],200,224),('Delayed, ε=.3, k=.001','delayed','0.001',['0.3','0.3','0'],168,192),('Protected, ε=.3, k=.001','t3','0.001',['0.3','1'],144,168)]
    for label,model,k,src,n1,n2 in specs:
        r1=next(r for r in conv if r['model']==model and r['k_input']==k and r['source_input']==src and r['n']==n1)
        r2=next(r for r in conv if r['model']==model and r['k_input']==k and r['source_input']==src and r['n']==n2)
        df=abs(Decimal(r1['F'])-Decimal(r2['F']));ds=abs(Decimal(r1['S'])-Decimal(r2['S']))
        lines.append(f'| {label} | N={n1}→{n2} | {sci(df,2)} | {sci(ds,2)} |')
    lines+=['| Wolfram, k=.05, ε=.1 | goals 40→50, WP80 | 3.79e-43 | 1.63e-44 |','| Wolfram, k=.05, ε=.1 | offset k10⁻¹²→k10⁻²⁵ | 9.38e-33 | 6.21e-32 |','',
      f'These comparisons, separate precision tests and independent shooting support errors well below 10⁻²⁸ at checked points. All accepted points have constraint residual ≤{sci(st["max_constraint"],2)} and |dF/dk+S(dϑ/dk)/(2π)| ≤{sci(st["max_firstlaw"],2)}. The RN analytic limit and thermodynamic identities pass. Residual gates are diagnostics, not rigorous per-point absolute-error bounds. Wolfram constraints were evaluated on actual integration nodes: its default dense interpolation was insufficiently accurate for this check. Full evidence: [convergence data](data/convergence.jsonl), [independent audit](AUDIT.md), [delivery checks](data/delivery_checks.json).','',
      '**Extraction and finite-source entropy relation.** At fixed ξ,', '',
      r'$$S_{\log}=-2\pi C_F\,\vartheta^4(5\log\vartheta+1),\qquad C_S=-10\pi C_F.$$','',
      'F and S are fitted independently by high-precision least squares. The primary fit subtracts the exact analytic RN background, uses analytic degrees 0–27 for F (0–26 for S), the leading log, and log/log² terms through F order 9, on ϑ∈[.001,.06]. Prediction values never enter the fit. The full data cover exactly [10⁻³,10⁻¹]. The retained ensemble changes analytic degree 21–29, upper window .03–.08, lower cutoff, RN subtraction and a free leading log². Additional cubic-log stress fits extend to .09. Both ordinary and worst-conditioned stress fits agree with independent QR through all 60 printed coefficient digits.','',
      f'A ninth-degree polynomial over the full interval is biased despite tiny residuals. Input-error amplification is about 10³¹ for the primary F fit and up to {sci(maxgain,2)} for the expanded stress fits. Reported ΔC is twice the largest retained F/S/basis/window/stress deviation, including the conditional numerical floor 10⁻⁴⁸ times that amplification. It is an empirical systematic envelope, not a confidence interval or remainder certificate; higher-log-power completeness is not proved. The narrower core envelope is also saved. See [fit protocol](FIT_PROTOCOL.md), [all fit variations](data/fit_stability.csv), [ratio diagnostic](diagnostics/ratios.png) and [residual diagnostic](diagnostics/fit_residuals.png).','',
      '**Coefficients.** Eₐ=(ε,0); Eɡ=(4ε/5,3ε/5); D=(ε,ε,0); P=(x,y)=(ε,1). The ratio is C_F/C_pred. ΔC includes the cubic-log stress envelope. Extra digits display the central estimate, not its certified accuracy. Entropy-derived coefficients and all amplitudes are in the full-precision CSV.','',
      '| Source | ε | C_F extracted | C_predicted | Ratio | ΔC |','|---|---:|---:|---:|---:|---:|']
    order={'exp_axis':0,'exp_generic':1,'delayed_diagonal':2,'t3_axis':3}
    for r in sorted(rows,key=lambda r:(order[r['model']+'_'+r['direction']],float(r['epsilon']))):
        label={'exp_axis':'Eₐ','exp_generic':'Eɡ','delayed_diagonal':'D','t3_axis':'P'}[r['model']+'_'+r['direction']]
        rat=f"{float(r['ratio']):.9f}" if r['ratio'] is not None else '—'
        lines.append(f"| {label} | {r['epsilon']} | {sci(r['C_F'],7)} | {sci(r['C_predicted'],7) if r['ratio'] is not None else '0'} | {rat} | {sci(r['error_estimate'],2)} |")
    lines+=['',
      '**Physical interpretation and limits.** The exponential-axis quartic approximation first misses the resummed coefficient by more than 1% at ε=.12, and by 12.36% at .3. Including the known ε⁶ term reduces the .3 discrepancy to 0.707%. The generic-direction leading quartic already differs by 3.35% at .02 and 52.36% at .3. The delayed leading expression −0.2304ε⁶ differs by 8.58% at .05 and 31.26% at .3; using γ(A₁²−A₂²) instead reproduces the thermal extraction. Its quartic term vanishes exactly, and the independent small-source expansion begins at ε⁶. See [source-truncation diagnostic](diagnostics/source_truncation.png).','',
      'For t³, exact Wolfram checks give spectrum (1,2), ordinary projected cubic 2/(5√3)≠0 and covariant Γ=0. Its null results test the connection cancellation in a nontrivial geometry. An apparent leading ϑ⁵log²ϑ coefficient −1.36e−11 occurs at axis ε=.3 in the restricted fit. Adding subleading cubic logarithms changes it substantially; the extended envelope includes zero. No robust extra leading logarithm is resolved. Higher-log-power identifiability limits the error assessment. The evidence supports the proposed coefficient in the tested range, without establishing a general resummation theorem.','',
      '**Reproduction.** Run `python regenerate.py`; completed points are reused from fsynced per-source JSONL checkpoints. Add `--checks-only` to regenerate fits, CSVs and diagnostics from saved data. This entry point works without changing Windows script-execution policy. Decimal strings preserve working precision; binary64 is used only for diagnostic plotting. [ARTIFACTS.md](ARTIFACTS.md) lists scripts, Wolfram commands, data and SHA-256 hashes. Original manuscripts and the earlier prototype were not modified.']
    (ROOT/'REPORT.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('REPORT.md',len(' '.join(lines).split()),'whitespace-separated words')

if __name__=='__main__':main()
