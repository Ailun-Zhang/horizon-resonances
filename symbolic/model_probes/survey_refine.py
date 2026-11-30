"""Refine noninteger, unaligned attractors and vary charges at fixed cubic."""
from survey_precision import *

def refine(m,pt,ch):
    pt=list(map(mq,pt))
    for k in range(12):
        j=m.jet(pt,ch,2,True)
        if mp.norm(mat(j.g))/j.v<mp.mpf('1e-62'):break
        step=mp.lu_solve(mat(j.h),mat(j.g));pt=[pt[i]-step[i] for i in range(2*m.n)]
    return pt

def main():
    rows=json.load(open('survey_other.json'));out=[]
    for r in rows:
        if r['deformation']!=1:continue
        n=len(r['point'])//2;m=Cubic(r['model'],np.array(r['d']));pt=r['point']
        qs=['55/54','19/18','5/9','-13/16','-23/48','5/3'] if n==2 else ['95/36','35/12','59/96','35/36','-35/32','-25/96','23/12','71/32']
        ch=[mp.mpf(Fraction(q).numerator)/Fraction(q).denominator for q in qs]
        for factor in ['1','0.99','1.01','0.95','1.05']:
            cc=ch.copy();cc[0]*=mp.mpf(factor)
            # nearby double precision solve before exact refinement
            p=m.newton(np.array(list(map(float,pt))),list(map(float,cc)),tol=1e-12,maxit=140)
            if p is None:out.append(dict(model=m.name,q0_factor=factor,failed=True));continue
            p=refine(m,p,cc);a=analyze_mp(m,p,cc);a.update(model=m.name,q0_factor=factor,point=list(map(str,p)),charges=list(map(str,cc)));out.append(a);print(json.dumps(a),flush=True)
            with open('survey_refined.json','w') as f:json.dump(out,f,indent=2)
if __name__=='__main__':main()
