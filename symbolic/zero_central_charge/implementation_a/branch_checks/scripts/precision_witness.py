"""Independent high-precision finite differences of the six-modulus central-charge potential."""
import json
from functools import lru_cache
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path
import mpmath as mp

ROOT=Path(__file__).resolve().parents[1]
mp.mp.dps=110
step=mp.mpf("1e-18")
slow=(0,2,3,6,8,9,11);fast=10
h0=(2,0,2,2,0,0,2,0,2,2,6,2)

def check(ell,eta):
    ell,eta=mp.mpf(ell),mp.mpf(eta)
    base=mp.matrix([0,mp.mpf(".47"),0,0,mp.mpf("-.32"),mp.mpf(".21"),1,ell,0,0,0,0])
    entries={}
    for ids,value in [((0,1,1),2),((0,2,2),-2),((0,3,3),-2),
                      ((1,4,4),-2),((1,5,5),-2),((2,4,4),2*mp.sqrt(6)),
                      ((2,5,5),2*mp.sqrt(2)),((4,5,5),2*eta)]:
        for p in set(permutations(ids)):entries[p]=value

    @lru_cache(None)
    def at(offset):
        z=base+step*mp.matrix(offset);y=mp.matrix(list(z)[6:])
        t=[z[k]+1j*y[k] for k in range(6)]
        B=mp.zeros(6)
        for (i,j,k),value in entries.items():B[i,j]+=value*y[k]
        da=B*y/2;vol=mp.fdot(da,y)/3
        L=da/(2*vol);g=L*L.T-B/(4*vol)
        W=2*t[2]+2*t[0]*t[3]
        a=mp.matrix([2*t[3],0,2,2*t[0],0,0])+1j*W*L
        V=(abs(W)**2+mp.fdot(a,mp.lu_solve(g,a),conjugate=True).real)/(8*vol)
        return V,g

    def diff(ids,f):
        # Tensor product of centered first differences, repeated indices allowed.
        terms=[]
        for signs in product((-1,1),repeat=len(ids)):
            offset=[0]*12
            for i,s in zip(ids,signs):offset[i]+=s
            terms.append(mp.fprod(signs)*f(at(tuple(offset))))
        return mp.fsum(terms)/(2*step)**len(ids)

    def dmetric(i,j,k):
        if (i//6)!=(j//6):return 0
        return diff([k],lambda pair:pair[1][i%6,j%6])
    def christ(i,j,k):
        return (dmetric(i,j,k)+dmetric(i,k,j)-dmetric(j,k,i))/2

    V,g=at((0,)*12);G=[g[i%6,i%6] for i in range(12)]
    value=lambda pair:pair[0]
    grad=max(abs(diff([i],value)) for i in range(12))
    hes=max(abs(diff([i,j],value)/(2*V*mp.sqrt(G[i]*G[j]))-(h0[i] if i==j else 0))
            for i,j in combinations_with_replacement(range(12),2))
    projection=mp.matrix(len(slow));theory=mp.sqrt(2)*(7+4*mp.sqrt(3))*eta/(10*mp.sqrt(ell))
    for a,i in enumerate(slow):
        for c in range(a,len(slow)):
            j=slow[c];k=fast
            raw=diff([i,j,k],value)
            correction=2*V*(h0[i]*christ(i,j,k)+h0[j]*christ(j,i,k)+h0[k]*christ(k,i,j))
            projection[a,c]=projection[c,a]=(raw-correction)/(20*V*mp.sqrt(G[i]*G[j]*G[k]))
    ge=max(abs(projection[a,c]-(theory if a==c==6 else 0)) for a,c in product(range(7),repeat=2))
    assert max(grad,hes,ge)<mp.mpf("1e-29")
    return dict(ell=str(ell),eta=str(eta),V=str(V),gradient_error=mp.nstr(grad,5),
                Hessian_error=mp.nstr(hes,5),Gamma_error=mp.nstr(ge,5),
                Gamma_mm=mp.nstr(projection[6,6],40))

if __name__=="__main__":
    rows=[check("1","1"),check("1.7","-0.6"),check(".8","0")]
    out=dict(decimal_precision=mp.mp.dps,step=str(step),rows=rows)
    (ROOT/"data"/"precision_witness.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf8")
    print(rows)
