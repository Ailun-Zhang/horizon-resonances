"""Independent exact cubic Taylor polynomial for the Z!=0 spectator plane.

Rationalize the phase via cos(2 delta) and sin(2 delta). The only remaining
field extensions in gamma squared are small, and its sign is fixed by the
chosen unit fast vector.
"""
import json
from itertools import permutations
from pathlib import Path
import sympy as sp
import mpmath as mp

ROOT=Path(__file__).resolve().parents[1]
X,Y,a,p0,ps,pt,q0,qs,qt=sp.symbols("X Y a p0 ps pt q0 qs qt",real=True)
C,S=sp.symbols("C S",real=True)
g7=sp.sqrt(7)
b=-1-a
B0=sp.Matrix([[0,2,0],[2,2,0],[0,0,-2]])
B1=sp.Matrix([[0,0,2*a],[0,0,2*b],[2*a,2*b,6]])
charges={p0:2*S/g7,ps:2*C*(1-1/g7),pt:-2*C/g7,q0:2*C/g7,
         qs:2*S*(1+1/g7),qt:4*S/g7}
phase={C**2:(1+2/g7)/2,S**2:(1-2/g7)/2,C*S:sp.sqrt(3)/(2*g7)}

def direct(gamma):
    """Use complex W and the inverse metric independently of the dressed potential."""
    mp.mp.dps=90
    g=mp.sqrt(7);a=-(1+g)/2;c=mp.sqrt((1+2/g)/2);s=mp.sqrt((1-2/g)/2)
    P=mp.matrix([2*c*(1-1/g),-2*c/g,0]);Q=mp.matrix([2*s*(1+1/g),4*s/g,0])
    d={}
    for ids,v in [((0,1,1),2),((0,2,2),2*a),((1,2,2),-2*(1+a)),((2,2,2),6)]:
        for key in set(permutations(ids)):d[key]=v
    def bmat(y):
        B=mp.zeros(3)
        for (i,j,k),v in d.items():B[i,j]+=v*y[k]
        return B
    def potential(v):
        y=mp.matrix([1+v[3],1+v[4],v[5]]);t=mp.matrix(list(v)[:3])+1j*y
        B=bmat(y);da=B*y/2;vol=(da.T*y)[0]/3
        L=da/(2*vol);metric=L*L.T-B/(4*vol)
        Bt=bmat(t);dt=Bt*t/2;d0=(dt.T*t)[0]/3
        W=2*c/g+(Q.T*t)[0]+(P.T*dt)[0]-(2*s/g)*d0
        f=Q+Bt*P-(2*s/g)*dt+1j*W*L
        return (abs(W)**2+mp.fdot(f,mp.lu_solve(metric,f),conjugate=True).real)/(8*vol)
    j=-mp.sqrt(3)/(2*g+5);norm=mp.sqrt(2/(1+j*j))
    F=norm*mp.matrix([0,0,1,0,0,j]);U=norm*mp.matrix([0,0,-j,0,0,1])
    raw=mp.diff(lambda z:potential(z*(F+U)),0,3)/6+mp.diff(lambda z:potential(z*(F-U)),0,3)/6
    raw-=mp.diff(lambda z:potential(z*F),0,3)/3
    value=(raw-12*F[5])/40
    measured=mp.nstr(value,50)
    assert abs(value-mp.mpf(str(sp.N(gamma,75))))<mp.mpf("1e-70")
    return measured

def run():
    vol=1-Y**2+Y**3
    grad=sp.Matrix([1+a*Y**2,2+b*Y**2,-2*Y+3*Y**2])
    mag=sp.Matrix([ps,pt,-p0*X])
    q=sp.Matrix([qs,qt,0])+B1*sp.Matrix([ps,pt,0])*X-p0*X**2*sp.Matrix([a,b,3])
    qzero=q0+(a*ps+b*pt)*X**2-p0*X**3
    y=sp.Matrix([1,1,Y]); inv=[B0.inv()]
    for _ in range(3):inv.append(-inv[0]*B1*inv[-1])
    Bi=sum((v*Y**i for i,v in enumerate(inv)),sp.zeros(3))
    V=(qzero**2/2+q.dot(y)**2/4+mag.dot(grad)**2/2)*(1+Y**2-Y**3)
    V+=(vol*p0**2-mag.dot((B0+Y*B1)*mag)-q.dot(Bi*q))/2
    poly=sp.Poly(V,X,Y)
    def coefficient(i,j):
        f=poly.coeff_monomial(X**i*Y**j).subs(charges).subs(a,-(1+g7)/2)
        return sp.simplify(sp.expand(f).subs(phase))
    terms=[coefficient(3-i,i) for i in range(4)]
    def cubic(x,y):return sum(v*x**(3-i)*y**i for i,v in enumerate(terms))
    j=sp.radsimp(-sp.sqrt(3)/(2*g7+5))
    # Unit fast and slow directions are K(1,j), K(-j,1).
    K2=sp.radsimp(2/(1+j*j))
    raw=sp.expand(cubic(1-j,j+1)+cubic(1+j,j-1)-2*cubic(1,j))
    corrected=sp.simplify(raw-6*j*(1+j*j))
    squared=sp.simplify(sp.expand(K2**3*corrected**2/1600))
    gamma=sp.simplify(sp.sqrt(squared))
    assert corrected.is_positive and gamma>2
    # Masses in the spectator plane come from the same fixed-charge jet.
    H=sp.Matrix([[2*coefficient(2,0),coefficient(1,1)],
                 [coefficient(1,1),2*coefficient(0,2)]])/2
    for v,h in [(sp.Matrix([1,j]),6),(sp.Matrix([-j,1]),2)]:
        assert (H*v-h*v).applyfunc(sp.simplify)==sp.zeros(2,1)
    result=dict(V=str(coefficient(0,0)),spectator_H=str(H),ordinary_cubic=list(map(str,terms)),
                Gamma_squared=str(squared),Gamma=str(gamma),decimal=str(sp.N(gamma,35)),
                direct_W_90_digit_calculation=direct(gamma))
    (ROOT/"data"/"optional_check.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")
    print(result)

if __name__=="__main__":run()
