"""Independent least-squares extraction of free-energy and entropy logarithms.

No numerical differentiation. Columns normalized, 160 digit arithmetic;
normal equations solved in FLINT with ample precision, then checked by residuals.
Independent QR comparison is included in validation.
"""
import json,sys,math,argparse
from pathlib import Path
from thermal import ROOT,arb,arb_mat,ctx,astr,powi,append_jsonl

def rn(theta):
    k=theta/(1-2*theta)
    for _ in range(20):
        b=(1-k*k).sqrt();t=k*b/(1+k)**2
        step=(t-theta)/(t*(1/k-k/(1-k*k)-2/(1+k)))
        k=(k-step).mid()
        if abs(step)<arb('1e-130'):break
    return (1-k/2)/b,arb.pi()*(1+k)/(1-k)

def basis(p,channel,logmax=2,leadlog2=False,logstop=None,extra_terms=None):
    start=5 if channel=='F' else 4
    stop=p if channel=='F' else p-1
    terms=[(j,0) for j in range(stop+1)]+[(start,1)]
    if leadlog2:terms.append((start,2))
    if logstop is not None:stop=logstop if channel=='F' else logstop-1
    for j in range(start+1,stop+1):
        for l in range(1,logmax+1):terms.append((j,l))
    for n,l in extra_terms or []:
        term=(n if channel=='F' else n-1,l)
        if term not in terms:terms.append(term)
    return terms

def fit(rows,p=9,hi='0.02',lo='0.001',channel='F',logmax=2,subtract_rn=True,leadlog2=False,logstop=None,extra_terms=None):
    ctx.dps=160
    rows=[r for r in rows if arb(r['theta']).mid()<=arb(hi)*(1+arb('1e-70')) and arb(r['theta']).mid()>=arb(lo)*(1-arb('1e-70'))]
    terms=basis(p,channel,logmax,leadlog2,logstop,extra_terms)
    if len(rows)<len(terms)+3:return None
    ts=[arb(r['theta']) for r in rows];t0=max(ts);ys=[]
    for t,r in zip(ts,rows):
        yy=arb(r[channel])
        if subtract_rn:yy-=rn(t)[0 if channel=='F' else 1]
        ys.append(yy)
    raw=[[powi(t/t0,n)*powi(t.log(),l) for n,l in terms] for t in ts]
    scales=[sum(powi(row[j],2) for row in raw).sqrt() for j in range(len(terms))]
    mat=arb_mat([[row[j]/scales[j] for j in range(len(terms))] for row in raw]);Y=arb_mat([[v] for v in ys])
    mt=mat.transpose();co=(mt*mat).solve(mt*Y,algorithm='approx')
    coeff=[co[j,0]/scales[j]/powi(t0,terms[j][0]) for j in range(len(terms))]
    residual=mat*co-Y
    idx=terms.index((5 if channel=='F' else 4,1))
    c=coeff[idx] if channel=='F' else -coeff[idx]/(10*arb.pi())
    if leadlog2 and channel=='S':
        c-=arb(2)/5*(-coeff[terms.index((4,2))]/(10*arb.pi()))
    unit=arb_mat(len(terms),1);unit[idx,0]=1/scales[idx]/powi(t0,terms[idx][0])
    if channel=='S':unit[idx,0]/=-10*arb.pi()
    if leadlog2 and channel=='S':
        il2=terms.index((4,2));unit[il2,0]=(arb(2)/5)/(10*arb.pi())/scales[il2]/powi(t0,4)
    weights=mat*((mt*mat).solve(unit,algorithm='approx'))
    rms=(sum(powi(residual[i,0],2) for i in range(len(rows)))/len(rows)).sqrt()
    result={'channel':channel,'p':p,'hi':hi,'lo':lo,'logmax':logmax,'logstop':logstop,'subtract_RN':subtract_rn,'lead_log2':leadlog2,'points':len(rows),'columns':len(terms),'C_equivalent':astr(c,60),'rms':astr(rms,25),'max_residual':astr(max(abs(residual[i,0]).mid() for i in range(len(rows))),25),'L1_noise_gain':astr(sum(abs(weights[i,0]).mid() for i in range(len(rows))),25),'terms':terms,'coefficients':[astr(x,65) for x in coeff],'theta':[r['theta'] for r in rows],'residuals':[astr(residual[i,0],40) for i in range(len(rows))]}
    if leadlog2:
        i2=terms.index((5 if channel=='F' else 4,2))
        result['C_log2_equivalent']=astr(coeff[i2]*(1 if channel=='F' else -1/(10*arb.pi())),60)
        unit2=arb_mat(len(terms),1);unit2[i2,0]=1/scales[i2]/powi(t0,terms[i2][0])
        if channel=='S':unit2[i2,0]/=-10*arb.pi()
        weights2=mat*((mt*mat).solve(unit2,algorithm='approx'))
        result['C_log2_L1_noise_gain']=astr(sum(abs(weights2[i,0]).mid() for i in range(len(rows))),25)
    result['extra_terms']=extra_terms or []
    return result

def read_rows(path):
    records=[json.loads(line) for line in Path(path).read_text().splitlines() if line.strip()]
    return sorted({r['index']:r for r in records}.values(),key=lambda r:r['index'])

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('file');p.add_argument('--all',action='store_true');a=p.parse_args();rows=read_rows(a.file)
    fits=[]
    for subtract in [True,False]:
      for order in [8,9,10,11,12]:
       for hi in ['0.01','0.015','0.02','0.03','0.05','0.1']:
        for ch in ['F','S']:
         r=fit(rows,order,hi,channel=ch,subtract_rn=subtract)
         if r:
          fits.append(r)
          print(ch,'RN',int(subtract),'p',order,'hi',hi,'C',r['C_equivalent'][:24],'rms',r['rms'],flush=True)
    dest=ROOT/'data'/(Path(a.file).stem+'_fits.json')
    dest.write_text(json.dumps(fits,indent=2))
