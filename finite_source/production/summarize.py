"""Fit every completed source; export decimal CSV and diagnostic PNG files."""
import os,json,csv,hashlib
from extraction import *

def writecsv(path,rows):
    if not rows:return
    fields=list(dict.fromkeys(k for r in rows for k in r))
    with open(path,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader()
        for r in rows:w.writerow({k:json.dumps(v) if isinstance(v,(list,dict)) else v for k,v in r.items()})

def summarize():
    ctx.dps=160
    ext=[json.loads(l) for l in (ROOT/'extremal_results.jsonl').read_text().splitlines()]
    mapping={'exponential':'exp','protected':'t3','delayed':'delayed'}
    summaries=[];allthermal=[];fitrows=[];pending=[]
    base=[(21,9,'0.03'),(23,9,'0.04'),(25,9,'0.05'),(27,9,'0.06'),(29,9,'0.07'),(29,10,'0.08')]
    for e in ext:
        model=mapping[e['model']];key=f"{model}_{e['direction']}_{e['epsilon']}";path=ROOT/'data'/(key+'.jsonl')
        if not path.exists():pending.append(key);continue
        rows=read_rows(path)
        if len(rows)!=48 or any(abs(arb(r['constraint_max']))>=arb('1e-50') or abs(arb(r['firstlaw_residual']))>=arb('1e-46') for r in rows):pending.append(key);continue
        allthermal+=rows
        fits=[]
        for p,stop,hi in base:
            for ch in ['F','S']:
                fits.append(fit(rows,p,hi,channel=ch,logstop=stop))
        for ch in ['F','S']:
            fits.append(fit(rows,27,'0.06',lo='0.0012',channel=ch,logstop=9))
            fits.append(fit(rows,27,'0.06',channel=ch,logstop=9,subtract_rn=False))
            for p,hi in [(25,'0.05'),(27,'0.06')]:fits.append(fit(rows,p,hi,channel=ch,logstop=9,leadlog2=True))
        fits=[r for r in fits if r]
        for r in fits:r['role']='retained_ensemble'
        corefits=list(fits)
        for p,hi in [(25,'0.06'),(27,'0.07'),(29,'0.09')]:
            for ch in ['F','S']:
                r=fit(rows,p,hi,channel=ch,logstop=9,logmax=3)
                if r:r['role']='higher_log_power_stress';fits.append(r)
        for extras in [[(9,3)],[(8,3),(9,3)],[(7,3),(8,3),(9,3)]]:
            for p,hi in [(27,'0.07'),(29,'0.09')]:
                for ch in ['F','S']:
                    r=fit(rows,p,hi,channel=ch,logstop=9,leadlog2=True,extra_terms=extras)
                    if r:r['role']='leading_log2_subleading_basis_stress';fits.append(r)
        diagnostic=[]
        for ch in ['F','S']:
            for p,hi in [(9,'0.1'),(9,'0.01'),(15,'0.01'),(19,'0.02')]:
                r=fit(rows,p,hi,channel=ch,logstop=min(9,p),subtract_rn=(p!=9 or hi!='0.1'))
                if r:r['role']='truncation_diagnostic';diagnostic.append(r)
        cf=next(r for r in fits if r['channel']=='F' and r['p']==27 and r['hi']=='0.06' and r['lo']=='0.001' and r['subtract_RN'] and not r['lead_log2'])
        cs=next(r for r in fits if r['channel']=='S' and r['p']==27 and r['hi']=='0.06' and r['lo']=='0.001' and r['subtract_RN'] and not r['lead_log2'])
        central=arb(cf['C_equivalent']);pred=arb(e['C_predicted'])
        variation=max(abs(arb(r['C_equivalent'])-central).mid() for r in fits)
        noise=max(arb(r['L1_noise_gain'])*arb('1e-48') for r in fits)
        error=2*max(variation,noise)
        core_error=2*max([abs(arb(r['C_equivalent'])-central).mid() for r in corefits]+[arb(r['L1_noise_gain'])*arb('1e-48') for r in corefits])
        eps=arb(e['epsilon'])
        leading=(-arb(16)/75*powi(eps*(arb(4)/5 if e['direction']=='generic' else 1),4) if model=='exp' else -arb('0.2304')*powi(eps,6) if model=='delayed' else arb(0))
        log2=[arb(r['C_log2_equivalent']) for r in fits if r['lead_log2']]
        l2=next(arb(r['C_log2_equivalent']) for r in fits if r['lead_log2'] and r['p']==27 and r['channel']=='F')
        l2noise=max(arb(r['C_log2_L1_noise_gain'])*arb('1e-48') for r in fits if r['lead_log2'])
        l2err=2*max([abs(v-l2).mid() for v in log2]+[l2noise])
        summary={'key':key,'model':model,'direction':e['direction'],'epsilon':e['epsilon'],'A':e['A'],'C_predicted':e['C_predicted'],'C_F':cf['C_equivalent'],'C_from_S':cs['C_equivalent'],'error_estimate':astr(error,50),'ratio':astr(central/pred,40) if pred!=0 else None,'ratio_error':astr(error/abs(pred),30) if pred!=0 else None,'leading_C':astr(leading,50),'leading_over_predicted':astr(leading/pred,40) if pred!=0 else None,'log2_C':astr(l2,40),'log2_error':astr(l2err,40),'F_rms':cf['rms'],'S_rms':cs['rms'],'conditional_numerical_floor':astr(noise,35),'max_constraint':astr(max(arb(r['constraint_max']) for r in rows),30),'max_firstlaw':astr(max(abs(arb(r['firstlaw_residual'])).mid() for r in rows),30),'N_min':min(r['n'] for r in rows),'N_max':max(r['n'] for r in rows),'points':len(rows),'thermal_sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
        summary['core_logmax2_error']=astr(core_error,50)
        summaries.append(summary)
        for r in fits+diagnostic:fitrows.append(dict(key=key,**{k:v for k,v in r.items() if k not in ['terms','coefficients','theta','residuals']}))
        (ROOT/'data'/(key+'_extraction.json')).write_text(json.dumps({'summary':summary,'fits':fits,'diagnostics':diagnostic},indent=2))
        print(key,'ratio',summary['ratio'],'error',summary['error_estimate'],flush=True)
    result={'date':'2026-11-03','complete_sources':len(summaries),'pending':pending,'summaries':summaries}
    (ROOT/'data'/'results.json').write_text(json.dumps(result,indent=2))
    writecsv(ROOT/'data'/'thermal.csv',allthermal);writecsv(ROOT/'data'/'extremal.csv',ext);writecsv(ROOT/'data'/'coefficients.csv',summaries);writecsv(ROOT/'data'/'fit_stability.csv',fitrows)
    if summaries:plots(summaries)
    return result

def plots(summaries):
    os.environ['MPLCONFIGDIR']=str(ROOT/'diagnostics'/'mpl_cache')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(2,2,figsize=(10,7))
    for ax,(model,di) in zip(axes.flat,[('exp','axis'),('exp','generic'),('delayed','diagonal'),('t3','axis')]):
        rr=[r for r in summaries if r['model']==model and r['direction']==di]
        x=[float(r['epsilon']) for r in rr]
        if model=='t3':
            ax.errorbar(x,[float(r['C_F']) for r in rr],yerr=[float(r['error_estimate']) for r in rr],fmt='o',capsize=3);ax.axhline(0,color='gray');ax.set_ylabel('C (null control)')
        else:
            ax.errorbar(x,[float(r['ratio']) for r in rr],yerr=[float(r['ratio_error']) for r in rr],fmt='o',capsize=3,label='F')
            ax.plot(x,[float(r['C_from_S'])/float(r['C_predicted']) for r in rr],'x',label='entropy');ax.axhline(1,color='gray');ax.set_ylabel('C extracted / C predicted');ax.legend()
        ax.set_title(model+' / '+di);ax.set_xlabel('epsilon');ax.ticklabel_format(axis='y',style='sci',scilimits=(-3,3),useOffset=False)
    fig.tight_layout();fig.savefig(ROOT/'diagnostics'/'ratios.png',dpi=140);plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(10,4))
    for r in summaries:
        if r['epsilon']!='0.3':continue
        obj=json.loads((ROOT/'data'/(r['key']+'_extraction.json')).read_text())
        for ax,ch in zip(axes,['F','S']):
            f=next(f for f in obj['fits'] if f['channel']==ch and f['p']==27 and f['hi']=='0.06' and f['lo']=='0.001' and not f['lead_log2'] and f['subtract_RN'])
            ax.loglog([float(t) for t in f['theta']],[max(abs(float(z)),1e-100) for z in f['residuals']],'.-',label=r['model']+'/'+r['direction'])
            ax.set_xlabel('theta');ax.set_ylabel('|'+ch+' - fit|');ax.legend(fontsize=7)
    fig.tight_layout();fig.savefig(ROOT/'diagnostics'/'fit_residuals.png',dpi=140);plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,4))
    for model,di in [('exp','axis'),('exp','generic'),('delayed','diagonal')]:
        rr=[r for r in summaries if r['model']==model and r['direction']==di]
        ax.plot([float(r['epsilon']) for r in rr],[float(r['leading_over_predicted']) for r in rr],'o-',label=model+'/'+di)
    ax.axhline(1,color='gray');ax.set_xlabel('epsilon');ax.set_ylabel('leading source polynomial / resummed prediction');ax.legend();fig.tight_layout();fig.savefig(ROOT/'diagnostics'/'source_truncation.png',dpi=140);plt.close(fig)

if __name__=='__main__':
    r=summarize();print('Complete',r['complete_sources'],'pending',r['pending'])
