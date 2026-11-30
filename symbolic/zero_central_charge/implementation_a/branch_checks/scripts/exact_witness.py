"""Fixed-charge Taylor series of |Z|^2+|DZ|^2 using exact univariate jets.

Coordinates are (x^s,x^r,x^X,x^Y,x^b,y^s,...,y^b).  Invert the metric
order by order. Polarization of ordinary derivatives is followed by the
three Levi-Civita terms. No special-geometry Hessian identities are used.
"""
import json
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path

import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
S = sp.S
n = 5
s, r, X, Y, b = coords = sp.symbols("s r X Y b", real=True)
alpha, eta = sp.symbols("alpha eta", real=True)
D = s*(r**2-X**2-Y**2-b**2) + alpha*X*b**2 + eta*b*(s-r)**2
base = {s:1, r:1, X:0, Y:0, b:0}
subs = {alpha:sp.sqrt(6), eta:1}
g = (sp.hessian(-sp.log(D), coords)/4)
g0 = g.subs(base)
dG = [sp.diag(m,m) for m in [sp.zeros(n)]*n +
      [g.diff(q).subs(base).subs(subs) for q in coords]]
G = sp.diag(g0,g0)
unit = [sp.eye(2*n)[:,i] for i in range(2*n)]
slow = [0,2,3,5,7,8]
fast = 9
masses = [2,0,2,2,0,2,0,2,2,6]
Q2 = S(2)

def conv(a,b,k):
    return sum((a[j]*b[k-j] for j in range(k+1)), a[0]*b[0]*0)

@lru_cache(None)
def jet(direction):
    """Coefficients V0..V3 for a straight coordinate line."""
    x = sp.Matrix(direction[:n])
    y = sp.Matrix(direction[n:])
    y0 = sp.Matrix([base[q] for q in coords])
    ds = D.subs(subs)
    third = [sp.hessian(ds.diff(q),coords) for q in coords]
    B0 = sp.hessian(ds,coords).subs(base)
    By = sum((v*m for v,m in zip(y,third)),sp.zeros(n))
    grad0 = B0*y0/2
    vol = [S.One,grad0.dot(y),y.dot(B0*y)/2,y.dot(By*y)/6]
    grad = [grad0,B0*y,By*y/2,sp.zeros(n,1)]
    inv = [S.One]
    for k in range(1,4):
        inv.append(-sum(vol[j]*inv[k-j] for j in range(1,k+1)))
    L = [conv(inv,grad,k)/2 for k in range(4)]
    metric = [conv(L,[v.T for v in L],k) -
              (B0*inv[k]+(By*inv[k-1] if k else sp.zeros(n)))/4
              for k in range(4)]
    # W=2t_X+2t_s t_Y, from q_X=2, p^Y=-1.
    z=x+sp.I*y
    w=[S.Zero,2*(z[2]+sp.I*z[3]),2*z[0]*z[3],S.Zero]
    a=[sp.Matrix([0,0,2,2*sp.I,0]),sp.Matrix([2*z[3],0,0,2*z[0],0]),
       sp.zeros(n,1),sp.zeros(n,1)]
    a=[a[k]+sp.I*conv(L,w,k) for k in range(4)]
    raised=[]
    for k in range(4):
        rhs=a[k]-sum((metric[j]*raised[k-j] for j in range(1,k+1)),sp.zeros(n,1))
        raised.append((g0.inv()*rhs).applyfunc(sp.expand))
    v=[sum(sp.conjugate(w[j])*w[k-j]+a[j].conjugate().dot(raised[k-j])
           for j in range(k+1)).expand() for k in range(4)]
    return [sp.simplify(conv(inv,v,k)/8) for k in range(4)]

def directional(ids,k):
    v=sum((unit[i] for i in ids),sp.zeros(2*n,1))
    return sp.factorial(k)*jet(tuple(v))[k]

def gamma_lower(i,j,k):
    return (dG[j][i,k]+dG[k][i,j]-dG[i][j,k])/2

def run():
    H=sp.zeros(2*n)
    for i,j in combinations_with_replacement(range(2*n),2):
        H[i,j]=H[j,i]=(directional([i,j],2)-directional([i],2)-directional([j],2))/2
    assert [directional([i],1) for i in range(2*n)]==[0]*(2*n)
    assert G.inv()*H/(2*Q2)==sp.diag(*masses)
    ordinary=sp.zeros(len(slow)); norm=ordinary.copy()
    for a,i in enumerate(slow):
        for c in range(a,len(slow)):
            j=slow[c]; k=fast
            raw=(directional([i,j,k],3)-directional([i,j],3)-directional([i,k],3)
                 -directional([j,k],3)+sum(directional([l],3) for l in (i,j,k)))/6
            corr=2*Q2*(masses[i]*gamma_lower(i,j,k)+masses[j]*gamma_lower(j,i,k)
                       +masses[k]*gamma_lower(k,i,j))
            ordinary[a,c]=ordinary[c,a]=sp.simplify(raw)
            norm[a,c]=norm[c,a]=sp.simplify((raw-corr)/(20*Q2*sp.sqrt(G[i,i]*G[j,j]*G[k,k])))
    assert norm!=sp.zeros(len(slow))
    def strings(mat):return [[str(v) for v in row] for row in mat.tolist()]
    return dict(V=str(Q2),metric=list(map(str,G.diagonal())),h=masses,
                slow=slow,fast=fast,ordinary_Bij=strings(ordinary),Gamma_unit=strings(norm))

if __name__=="__main__":
    out=run()
    (ROOT/"data").mkdir(exist_ok=True)
    (ROOT/"data"/"exact_witness.json").write_text(json.dumps(out,indent=2)+"\n",encoding="utf8")
    print(sp.Matrix(out["Gamma_unit"]))
