"""65-digit certification and de-duplication of the complete discovery inventory."""
from cy_core import *
import sys

def run(name):
    m=Model(name);path=ROOT/'data'/f'{name}_discovery.json';raw=json.loads(path.read_text())
    accepted=[];failed=[];t0=time.time()
    for ri,r in enumerate(raw['records']):
        try:
            if r['branch']=='aligned' and name not in ['degree8','degree12']:
                try:rr=m.aligned_refine(r['point'],r['charges'])
                except Exception:rr=m.refine(r['point'],r['charges'],maxit=180)
            else:rr=m.refine(r['point'],r['charges'],maxit=180)
            if not rr['cone'] or rr['V']<=0 or rr['volume']<=0 or rr['metric_min']<=0:
                raise ValueError('post-refinement physical-domain rejection')
            rr['charge_index']=r['charge_index'];rr['discovery_index']=ri
            h=list(map(float,rr['h']));zr=float(rr['Z2_over_V'])
            rr['branch']='BPS' if abs(zr-1)<1e-30 else ('Z0' if abs(zr)<1e-40 else ('aligned' if max(abs(np.array(h)-[0,2,2,6]))<1e-18 else 'unaligned'))
            rr['minimum']='strict' if h[0]>1e-18 else ('saddle' if h[0]<-1e-18 else 'needs_higher_order')
            distance=np.linalg.norm(np.array(list(map(float,rr['point'])))-np.array(r['point']))/(1+np.linalg.norm(r['point']))
            rr['discovery_to_refined_relative_distance']=float(distance)
            duplicate=any(p['charge_index']==rr['charge_index'] and p['branch']==rr['branch'] and abs(float(p['V']/rr['V'])-1)<1e-30 for p in accepted)
            if duplicate:rr['duplicate_after_refinement']=True;failed.append(dict(discovery_index=ri,reason='duplicate_after_refinement',refined=rr))
            else:accepted.append(rr)
        except Exception as exc:failed.append(dict(discovery_index=ri,reason=repr(exc),record=r))
        if (ri+1)%10==0 or ri+1==len(raw['records']):
            dump(ROOT/'data'/f'{name}_certified.json',dict(model=name,dps=65,N=raw['N'],starts=raw['starts'],accepted=accepted,failed=failed,elapsed=time.time()-t0))
            print(name,ri+1,'/',len(raw['records']),'certified',len(accepted),'fail',len(failed),'seconds',round(time.time()-t0,1),flush=True)

if __name__=='__main__':run(sys.argv[1])
