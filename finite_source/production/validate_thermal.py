"""Resolution/precision and independent-reference checks, separate from scan."""
import json
from thermal import *

cases=[('exp','0.05',['0.1','0'],[60,80], [65,85]),
 ('exp','0.001',['0.1','0'],[120,152],[80,90]),
 ('exp','0.001',['0.3','0'],[120,152,176],[80,80,95]),
 ('exp','0.001',['0.24','0.18'],[144,176,200,224],[80,90,100,110]),
 ('delayed','0.001',['0.3','0.3','0'],[144,168,192],[80,90,100]),
 ('t3','0.001',['0.3','1'],[120,144,168],[80,80,95]),
 ('exp','0.05',['0','0'],[80],[80])]
out=ROOT/'data'/'convergence.jsonl'
old=[json.loads(l) for l in out.read_text().splitlines()] if out.exists() else []
for model,k,src,ns,dpss in cases:
 for n,dp in zip(ns,dpss):
  if any(r['model']==model and r['k_input']==k and r['source_input']==src and r['n']==n and r['dps']==dp for r in old):continue
  r,_=solve(model,k,src,n=n,dps=dp)
  r.update(k_input=k,source_input=src)
  if src==['0','0']:
   kk=arb(k);r['RN_F_error']=astr(arb(r['F'])-(1-kk/2)/(1-kk*kk).sqrt());r['RN_S_error']=astr(arb(r['S'])-arb.pi()*(1+kk)/(1-kk))
  append_jsonl(out,r);print(model,k,src,n,dp,'F',r['F'],'law',r['firstlaw_residual'],flush=True)

