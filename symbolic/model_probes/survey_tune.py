"""Explore accidental partial (1,2) resonance along fixed full-charge families."""
from survey_core import *

def main():
    out=[];ch=np.array([55/54,19/18,5/9,-13/16,-23/48,5/3]);pt0=np.array([-29/51,-16/15,16/17,4/5]);base=tensor(2,{(0,1,1):1})
    for sign in [1,-1]:
        pt=pt0.copy()
        for a in sign*np.linspace(0,1,101):
            d=base.copy();d[0,0,0]=a;m=Cubic('binary_variable_d111',d)
            xp=m.newton(pt,ch,tol=1e-12,maxit=120)
            if xp is None:print('FAIL',a,flush=True);break
            pt=xp;r=m.analyze(pt,ch);r['d111']=float(a);out.append(r)
            if abs(a*10-round(a*10))<1e-9 or max(r['h'])>6:print(json.dumps(r),flush=True)
    with open('survey_tune.json','w') as f:json.dump(out,f,indent=2)
if __name__=='__main__':main()
