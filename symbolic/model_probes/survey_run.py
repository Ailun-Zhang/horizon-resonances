"""Run generic-charge cubic survey, preserve unsuccessful searches in JSON."""
from survey_core import *
import time,sys

def main():
    rng=np.random.default_rng(20261103); results=[]; failures=[]
    selected=sys.argv[1:]
    for name,d in MODELS.items():
        if selected and name not in selected:continue
        model=Cubic(name,d);n=model.n;p=np.ones(n);Dp=model.geometry(p)[0]
        if not model.valid(np.r_[np.zeros(n),p]):
            print('INVALID base point',name,flush=True);continue
        start=np.r_[Dp,np.zeros(n),0,p]
        targets=[np.r_[Dp,[.23,-.17,.11][:n],.19,p],np.r_[Dp*1.17,[.71,-.43,.29][:n],.63,[1.13,.87,1.19][:n]],np.r_[-Dp,[.31,.19,-.17][:n],.23,p]]
        print('MODEL',name,'D',Dp,flush=True)
        pt=np.r_[np.zeros(n),p]
        rr=model.analyze(pt,start);rr['label']='D0D4_seed';results.append(rr);print(json.dumps(rr),flush=True)
        for k,target in enumerate(targets):
            seed=pt.copy();base=start.copy()
            if target[0]<0:base[0]=-base[0]
            last=None
            for s in np.linspace(0,1,21):
                ch=(1-s)*base+s*target
                candidate=model.newton(seed,ch)
                if candidate is None:
                    failures.append(dict(model=name,target=k,step=float(s),seed=seed.tolist()));break
                seed=candidate;last=s
                if s in [0,.25,.5,.75,1]:
                    rr=model.analyze(seed,ch);rr['label']=f'target{k}_s{s:.2f}';results.append(rr);print(json.dumps(rr),flush=True)
            # Multiple-start independent checks, critical points can be saddles.
            found=[]
            for attempt in range(10):
                init=np.r_[rng.normal(0,.5,n),p*np.exp(rng.normal(0,.35,n))]
                candidate=model.newton(init,target,maxit=70)
                if candidate is not None and not any(np.linalg.norm(candidate-f)<1e-4 for f in found):
                    found.append(candidate);rr=model.analyze(candidate,target);rr['label']=f'target{k}_multistart{attempt}';results.append(rr);print(json.dumps(rr),flush=True)
            print('FINISHED_TARGET',name,k,'continuation',last,'distinct multistart',len(found),flush=True)
        with open('survey_results.json','w') as f:json.dump(dict(results=results,failures=failures,seed=20261103),f,indent=2)
    print('DONE',len(results),'results',len(failures),'continuation failures',flush=True)

if __name__=='__main__':main()
