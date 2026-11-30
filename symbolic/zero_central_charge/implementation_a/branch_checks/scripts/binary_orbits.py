"""Exercise the fixed-charge binary and STU formulas with independent central charges."""
import json
import numpy as np
from census import ROOT, core, symmetric
from check_spectrum import charge_inverse

def st2(ch,sign=1):
    q0,qs,qt,p0,ps,pt=ch
    a=2*ps*pt+p0*qt;b=ps*qs+p0*q0;c=qt*qs-2*pt*q0
    I=a*c-b*b
    if I<=0 or np.sign(a)!=-sign:
        return None
    t=(-b-1j*np.sqrt(I))/a
    s=-(q0+qt*t+ps*t*t)/(qs+2*pt*t-p0*t*t)
    return np.array([s,t]),np.sqrt(I)

def stu(ch,axis):
    idx=np.roll(np.arange(3),-axis)
    qs,qt,qu=ch[1:4][idx];ps,pt,pu=ch[5:8][idx]
    q0,p0=ch[[0,4]]
    coeff=[-qs*p0-pu*pt,qs*ps-q0*p0-qt*pt-qu*pu,q0*ps-qt*qu]
    roots=[]
    for s in np.roots(coeff):
        if s.imag<=0:continue
        e=ps-p0*s
        t,u=-(qu+pt*s)/e,-(qt+pu*s)/e
        if min(t.imag,u.imag)>0:
            zz=np.zeros(3,dtype=complex);zz[idx]=[s,t,u];roots.append(zz)
    return roots

def run():
    rng=np.random.default_rng(24112028)
    errors=[];checks=0;random_rows=[]
    for n in (2,3):
        d=np.zeros((n,)*3)
        symmetric(d,(0,1,1) if n==2 else (0,1,2),2 if n==2 else 1)
        if n==2:
            for line in (ROOT/"data"/"random_charges.jsonl").read_text().splitlines():
                row=json.loads(line)
                if row["model"]!="st2" or row["start_id"]:continue
                branch=st2(np.array(row["charges"]))
                assert (branch is not None)==row["analytic_orbit"]
                if branch is not None:
                    zz,Q=branch;a=core.analyze(d,np.r_[zz.real,zz.imag],row["charges"])
                    assert a["residual"]<1e-10 and abs(a["V"]-Q)<1e-10
                    random_rows.append(dict(charge_id=row["charge_id"],charges=row["charges"],
                                      point=core.serial(a["point"]),V=a["V"],h=core.serial(a["h"])))
        for j in range(96):
            axis=0 if n==2 else j%3
            z=np.r_[rng.normal(0,.4,n),rng.uniform(.6,1.8,n)]
            if n==2 and j%2:z[-1]*=-1
            w=np.zeros(n,dtype=complex);w[axis]=np.exp(1j*rng.uniform(-np.pi,np.pi))
            ch=charge_inverse(d,z,w)
            if n==2:
                zz,Q=st2(ch,np.sign(z[-1]))
                errors.append(abs(core.analyze(d,z,ch)["V"]-Q))
            else:
                roots=stu(ch,axis)
                assert len(roots)==1
                zz=roots[0]
            errors.append(np.max(abs(np.r_[zz.real,zz.imag]-z)));checks+=1
    assert max(errors)<2e-12
    out=dict(round_trips=checks,max_error=max(errors),analytic_st2_random=random_rows)
    (ROOT/"data"/"binary_orbits.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf8")
    print(checks,max(errors),len(random_rows))

if __name__=="__main__":run()
