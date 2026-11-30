"""Massive-relaxed quartic for EVERY certified aligned root (65 digits).
The flat eigenvector is G-unit. Veff=V+ kappa f^4+O(f^5).
"""
from cy_core import *
import sys
def run(name):
    mp.mp.dps=65;m=Model(name);rows=json.loads((ROOT/'data'/f'{name}_certified.json').read_text())['accepted'];out=[]
    for r in rows:
        if r['branch']!='aligned':continue
        z=mp.matrix(list(map(mp.mpf,r['point'])));ch=list(map(mp.mpf,r['charges']))
        V,d,H,Z=m.evaluate(z,ch,high=True)
        U=[mp.matrix(list(map(mp.mpf,u))) for u in r['eigenvectors']];h=list(map(mp.mpf,r['h']));f=U[0]
        bare=mp.diff(lambda t:m.evaluate(z+t*f,ch,high=True)[0],0,4)/24
        mixed=[]
        for a in range(1,4):
            mixed.append(mp.diff(lambda t:(f.T*m.evaluate(z+t*U[a],ch,high=True)[2]*f)[0],0))
        kap=bare-sum(mixed[a-1]**2/(16*V*h[a]) for a in range(1,4))
        shift=sum(((-mixed[a-1]/(4*V*h[a]))*U[a] for a in range(1,4)),start=mp.zeros(4,1))
        out.append(dict(charge_index=r['charge_index'],charges=ch,V=V,kappa=kap,kappa_over_V=kap/V,bare_over_V=bare/V,flat_vector=list(f),massive_quadratic_shift=list(shift),classification='quartic_minimum' if kap/V>mp.mpf('1e-35') else ('quartic_saddle' if kap/V<-mp.mpf('1e-35') else 'flat_to_quartic')))
    dump(ROOT/'data'/f'{name}_quartics.json',out)
    print(name,'quartics',len(out),{s:sum(r['classification']==s for r in out) for s in ['quartic_minimum','quartic_saddle','flat_to_quartic']},flush=True)
if __name__=='__main__':run(sys.argv[1])
