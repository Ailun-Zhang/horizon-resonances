"""Random charges in a neighborhood of a strict representative on singular cubics."""
import itertools
import json
import numpy as np
from census import ROOT, core, diagnose, symmetric

def run():
    rng=np.random.default_rng(24112027)
    stats={}
    with (ROOT/"data"/"singular_charges.jsonl").open("w",encoding="utf8") as out:
        for n in (3,4):
            summary=dict(cubics=6,charges=0,starts=0,hits=0,hit_charges=0,
                         strict_hits=0,saddle_hits=0,gamma_applicable=0)
            for model in range(6):
                d=np.zeros((n,)*3)
                symmetric(d,(0,1,1),2)
                a=np.diag(rng.choice([-2.,-1.75,-1.5,-1.25],size=n-2))
                if n==4:a[0,1]=a[1,0]=rng.choice([-.25,0,.25])
                for i,j in itertools.combinations_with_replacement(range(n-2),2):
                    symmetric(d,(0,i+2,j+2),2*a[i,j])
                    symmetric(d,(1,i+2,j+2),-2*(int(i==j)+a[i,j]))
                for ids in itertools.combinations_with_replacement(range(2,n),3):
                    symmetric(d,ids,rng.integers(-5,6))
                seed=np.zeros(2*n+2,dtype=int);seed[0]=20;seed[n+2:n+4]=[-20,20]
                for j in range(12):
                    ch=seed+rng.integers(-4,5,size=2*n+2);hit=False
                    summary["charges"]+=1
                    for k in range(2):
                        start=np.r_[np.zeros(n),1,1,np.zeros(n-2)]+rng.normal(0,.09,2*n)
                        z,log=core.newton(d,ch,start,maxit=45,tol=2e-11)
                        row=dict(n=n,model=model,charge_id=j,start_id=k,d=d.tolist(),
                                 charges=ch.tolist(),start=start.tolist(),solver=log)
                        summary["starts"]+=1
                        if z is not None:
                            obs=diagnose(d,z,ch);row["point_data"]=obs
                            if obs["Z2_over_V"]<1e-18 and obs["residual"]<1e-9:
                                summary["hits"]+=1;hit=True
                                h=np.array(obs["h"])
                                summary["strict_hits"]+=int(min(h)>1e-8)
                                summary["saddle_hits"]+=int(min(h)<-1e-8)
                                summary["gamma_applicable"]+=int(np.any(abs(h-6)<1e-8)
                                                            and np.any(abs(h-2)<1e-8))
                        out.write(json.dumps(row)+"\n")
                    summary["hit_charges"]+=int(hit)
            stats[n]=summary
    (ROOT/"data"/"singular_charge_summary.json").write_text(json.dumps(stats,indent=2)+"\n",encoding="utf8")
    print(stats)

if __name__=="__main__":run()
