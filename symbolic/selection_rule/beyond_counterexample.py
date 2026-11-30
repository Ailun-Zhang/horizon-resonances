"""Independent exact SymPy jet check of a cubic nonaligned (1,2) resonance.

This constructs K, W, D_a W, g and g^{-1} directly from the prepotential.
The truncated Taylor algebra uses QQ(sqrt(2),sqrt(33)); no floating derivatives.
Run: python beyond_counterexample.py
"""
from pathlib import Path
from math import factorial
import json
import sympy as s
from sympy.polys.domains import QQ

ROOT=Path(__file__).resolve().parent
K=QQ.algebraic_field(s.sqrt(2),s.sqrt(33))
N=3
zero,one=K.zero,K.one
def fld(v):
    return v if isinstance(v,type(zero)) else K.from_sympy(s.sympify(v))
def expr(v): return s.simplify(K.to_sympy(v))

class J:
    def __init__(self,v=0):
        self.a=([fld(t) for t in v]+[zero]*(N+1-len(v))) if isinstance(v,list) else [fld(v)]+[zero]*N
    def __add__(a,b):
        b=b if isinstance(b,J) else J(b)
        return J([x+y for x,y in zip(a.a,b.a)])
    __radd__=__add__
    def __neg__(a): return J([-v for v in a.a])
    def __sub__(a,b): return a+-b if isinstance(b,J) else a+(-J(b))
    def __rsub__(a,b): return J(b)+-a
    def __mul__(a,b):
        b=b if isinstance(b,J) else J(b)
        return J([sum((a.a[j]*b.a[k-j] for j in range(k+1)),zero) for k in range(N+1)])
    __rmul__=__mul__
    def inv(a):
        out=[one/a.a[0]]
        for k in range(1,N+1): out.append(-sum((a.a[j]*out[k-j] for j in range(1,k+1)),zero)/a.a[0])
        return J(out)
    def __truediv__(a,b): return a*(b if isinstance(b,J) else J(b)).inv()
    def __rtruediv__(a,b): return J(b)*a.inv()
    def __pow__(a,k):
        if k<0:return a.inv()**(-k)
        out=J(1)
        for _ in range(k):out=out*a
        return out

class C:
    def __init__(self,re=0,im=0):
        self.re=re if isinstance(re,J) else J(re)
        self.im=im if isinstance(im,J) else J(im)
    def __add__(a,b):
        b=b if isinstance(b,C) else C(b)
        return C(a.re+b.re,a.im+b.im)
    __radd__=__add__
    def __neg__(a):return C(-a.re,-a.im)
    def __sub__(a,b):return a+-(b if isinstance(b,C) else C(b))
    def __rsub__(a,b):return C(b)+-a
    def __mul__(a,b):
        b=b if isinstance(b,C) else C(b)
        return C(a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re)
    __rmul__=__mul__
    def __pow__(a,k):
        out=C(1)
        for _ in range(k):out=out*a
        return out
    def conj(a):return C(a.re,-a.im)

aa=fld(-s.sqrt(66)/9)
cc=fld((s.sqrt(66)-9*s.sqrt(2))/12)
p0=fld(3*s.sqrt(2)/8)
q1=fld(s.sqrt(66)/8)
def cubic(y):
    u,v,w=y
    return u**3-u*(v*v+w*w)+aa*v**3+cc*v*w*w
def dcubic(y):
    u,v,w=y
    return [3*u*u-v*v-w*w,-2*u*v+3*aa*v*v+cc*w*w,-2*u*w+2*cc*v*w]
def ddcubic(y):
    u,v,w=y
    return [[6*u,-2*v,-2*w],[-2*v,-2*u+6*aa*v,2*cc*w],[-2*w,2*cc*w,-2*u+2*cc*v]]

def inverse_metric(g):
    # Recurrence B_k=-g_0^{-1} sum_{j=1}^k g_j B_{k-j}.
    coeff=[[[g[i][j].a[k] for j in range(3)] for i in range(3)] for k in range(N+1)]
    inv0=[fld(s.Rational(4,3)),fld(2),fld(2)]
    out=[[[inv0[i] if i==j else zero for j in range(3)] for i in range(3)]]
    for k in range(1,N+1):
        out.append([[-inv0[i]*sum((coeff[l][i][m]*out[k-l][m][j] for l in range(1,k+1) for m in range(3)),zero) for j in range(3)]for i in range(3)])
    return [[J([out[k][i][j] for k in range(N+1)]) for j in range(3)]for i in range(3)]

cache={}
def evaluate(direction):
    key=tuple(direction)
    if key in cache:return cache[key]
    xx=[J([0,direction[j]]) for j in range(3)]
    yy=[J([1 if j==0 else 0,direction[j+3]]) for j in range(3)]
    dd=cubic(yy); da=dcubic(yy); dab=ddcubic(yy)
    gg=[[(da[i]*da[j]/dd**2-dab[i][j]/dd)/4 for j in range(3)]for i in range(3)]
    gi=inverse_metric(gg)
    tt=[C(xx[j],yy[j]) for j in range(3)]
    ww=q1*tt[0]+tt[1]-p0*cubic(tt)
    wa=[(q1 if j==0 else one if j==1 else zero)-p0*dcubic(tt)[j] for j in range(3)]
    ff=[wa[j]+C(0,da[j]/(2*dd))*ww for j in range(3)]
    pot=ww*ww.conj()
    for i in range(3):
        for j in range(3):pot=pot+ff[i]*ff[j].conj()*C(gi[i][j])
    assert all(z==zero for z in pot.im.a)
    pot=pot.re/(8*dd)
    cache[key]=(pot,gg,ww)
    return cache[key]

axes=[[int(i==j) for j in range(6)] for i in range(6)]
single=[evaluate(v) for v in axes]
value=single[0][0].a[0]
gradient=[row[0].a[1] for row in single]
assert gradient==[zero]*6
hh=[[zero]*6 for _ in range(6)]
for i in range(6):hh[i][i]=2*single[i][0].a[2]
for i in range(6):
    for j in range(i):
        direc=[axes[i][k]+axes[j][k]for k in range(6)]
        hh[i][j]=hh[j][i]=evaluate(direc)[0].a[2]-(hh[i][i]+hh[j][j])/2
gdiag=[fld(s.Rational(3,4)),fld(s.Rational(1,2)),fld(s.Rational(1,2))]*2
hmat=s.Matrix([[expr(hh[i][j]/(2*value*gdiag[i])) for j in range(6)]for i in range(6)])
dg=[[[zero]*6 for _ in range(6)]for _ in range(6)]
for k in range(6):
    gj=single[k][1]
    for i in range(3):
        for j in range(3):
            dg[i][j][k]=dg[i+3][j+3][k]=gj[i][j].a[1]
lc=[[[zero]*6 for _ in range(6)]for _ in range(6)]
for l in range(6):
    for j in range(6):
        for k in range(6):lc[l][j][k]=(dg[l][k][j]+dg[l][j][k]-dg[j][k][l])/(2*gdiag[l])
def third_repeated(i,j):
    plus=[axes[i][k]+axes[j][k]for k in range(6)]
    minus=[axes[i][k]-axes[j][k]for k in range(6)]
    ordinary=evaluate(plus)[0].a[3]+evaluate(minus)[0].a[3]-2*single[i][0].a[3]
    correction=sum((lc[l][j][j]*hh[i][l]+2*lc[l][i][j]*hh[l][j]for l in range(6)),zero)
    return ordinary,ordinary-correction,correction
ord533,cov533,cor533=third_repeated(4,2)
ord544,cov544,cor544=third_repeated(4,3)
gamma=expr(2*fld(s.sqrt(2))*cov533/(20*value))
assert s.simplify(gamma-(9-s.sqrt(33))/15)==0
assert cov544==zero
slow=s.Matrix.hstack(s.Matrix([0,0,0,2/s.sqrt(3),0,0]),s.Matrix([0,0,s.sqrt(2),0,0,0]))
fast=s.Matrix([0,0,0,0,s.sqrt(2),0])
assert s.simplify(hmat*slow-2*slow)==s.zeros(6,2)
assert s.simplify(hmat*fast-6*fast)==s.zeros(6,1)
ev=[2,2,6,(7-s.sqrt(33))/3,(15+s.sqrt(33)-s.sqrt(282+22*s.sqrt(33)))/6,(15+s.sqrt(33)+s.sqrt(282+22*s.sqrt(33)))/6]
lam=s.Symbol('lam')
char=s.factor(hmat.charpoly(lam).as_expr(),extension=s.sqrt(33))
assert s.simplify(char-s.prod(lam-t for t in ev))==0
assert all(t>0 for t in ev)
z2=s.simplify(expr((single[0][2].re.a[0]**2+single[0][2].im.a[0]**2)/8))
result={
    'method':'Exact QQ(sqrt(2),sqrt(33)) truncated Taylor algebra; direct K,W,V; independent of Wolfram formulas',
    'D':'y1^3-y1*(y2^2+y3^2)-sqrt(66)*y2^3/9+(sqrt(66)-9*sqrt(2))*y2*y3^2/12',
    'point':['0','0','0','1','0','0'],
    'q':['0','sqrt(66)/8','1','0'],'p':['3*sqrt(2)/8','0','0','0'],
    'G_diagonal':[str(expr(z))for z in gdiag],
    'gradient':[str(expr(z))for z in gradient],
    'Q2':str(expr(value)),'absZ_squared':str(z2),
    'H':[[str(z)for z in row]for row in hmat.tolist()],
    'characteristic_polynomial':str(char),
    'h_exact':[str(z)for z in ev],
    'h_80_digit':[str(s.N(z,80))for z in ev],
    'c_80_digit':[str(s.N((s.sqrt(1+4*z)-1)/2,80))for z in ev],
    'slow_unit_basis':[[str(z)for z in row]for row in slow.tolist()],
    'fast_unit_vector':[str(z)for z in fast],
    'ordinary_T_y2_x3_x3':str(expr(ord533)),
    'connection_subtraction_T_y2_x3_x3':str(expr(cor533)),
    'covariant_T_y2_x3_x3':str(expr(cov533)),
    'covariant_T_y2_y1_y1':str(expr(cov544)),
    'mixed_gamma_zero_reason':'One axionic argument; fixed-charge V and G invariant under x -> -x.',
    'Gamma_matrix':[['0','0'],['0',str(gamma)]],
    'Gamma_nonzero_80_digit':str(s.N(gamma,80)),
    'strict_minimum':True,'assertions_passed':True,
}
out=json.dumps(result,indent=2)
(ROOT/'beyond_counterexample.json').write_text(out+'\n',encoding='utf-8')
print(out)
