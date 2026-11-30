"""Independent fixed-temperature area/source-work check, using 60-digit arithmetic."""
import json
from pathlib import Path
import mpmath as mp

mp.mp.dps = 60

def check(c, k):
    lam = c*(c+1)
    P = lambda x: mp.legenp(c, 0, x)
    norm = P(1/k)
    def hp(u):
        x=u/k
        if x==1:
            return lam/(2*k*norm)
        return c*(x*P(x)-mp.legenp(c-1,0,x))/((x*x-1)*k*norm)
    Dc = hp(mp.mpf(1))
    outer_slope = ((1-k*k)*Dc**2-lam)/2
    cuts=[k,mp.sqrt(k),mp.mpf(1)]
    gh=(k-1)*outer_slope-mp.quad(lambda u:(u-k)*hp(u)**2,cuts)
    gh_constraint=k*(outer_slope+mp.quad(lambda u:hp(u)**2,cuts))+lam/(2*norm**2)
    area_entropy=2*mp.pi*(1+k)/(1-k)*gh/(1-2*k)
    def work(kk):
        x=1/kk
        dc=c*(x*P(x)-mp.legenp(c-1,0,x))/((x*x-1)*kk*P(x))
        return mp.sqrt(1-kk*kk)*dc/2
    theta=lambda kk:kk*mp.sqrt(1-kk*kk)/(1+kk)**2
    work_entropy=-2*mp.pi*mp.diff(work,k)/mp.diff(theta,k)
    return {"c":str(c),"k":str(k),"g2_h":mp.nstr(gh,30),
            "entropy_area":mp.nstr(area_entropy,30),
            "entropy_work":mp.nstr(work_entropy,30),
            "relative_discrepancy":mp.nstr(abs((area_entropy-work_entropy)/work_entropy),8),
            "constraint_discrepancy":mp.nstr(abs(gh-gh_constraint),8)}

if __name__ == '__main__':
    result={"Q":1,"precision_digits":mp.mp.dps,"amplitude_convention":"coefficient of epsilon^2 at phi_infinity=epsilon",
            "rows":[check(mp.mpf(c),mp.mpf('0.03')) for c in ('0.2','0.7','1.2','1.8','2.7')]}
    Path('linear_check.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))
