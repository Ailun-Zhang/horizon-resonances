"""Exact canonical cubic jets; all writes are to this script's directory."""
import sympy as s
import json, time
from pathlib import Path
OUT=Path(__file__).resolve().parent

def rational_jet(num,den,t,order):
    nn=s.Poly(s.expand(num),t); dd=s.Poly(s.expand(den),t)
    a=[nn.nth(i) for i in range(order+1)]
    b=[dd.nth(i) for i in range(order+1)]
    c=[]
    for i in range(order+1):
        c.append(s.factor((a[i]-sum(b[j]*c[i-j] for j in range(1,i+1)))/b[0]))
    return c

def potential_jet(C,ys,xs,charges,direction,order=4):
    t=s.Symbol('zz',real=True)
    D=ys[0]**3-ys[0]*sum(z*z for z in ys[1:])+C
    Da=s.Matrix([s.diff(D,z) for z in ys]); A=s.hessian(D,ys)
    p0,ps,q0,qs=charges
    subx=dict(zip(ys,xs)); Dx=D.subs(subx, simultaneous=True)
    dxa=s.Matrix([s.diff(Dx,z) for z in xs]); Axa=s.hessian(Dx,xs)
    xx=s.Matrix(xs); yy=s.Matrix(ys)
    pp=s.Matrix(ps); qq=s.Matrix(qs)
    ee0=q0+qq.dot(xx)+pp.dot(dxa)-p0*Dx
    ee=qq+Axa*pp-p0*dxa
    mm=pp-p0*xx
    M=mm.dot(Da)
    numerator=2*ee0**2+2*M**2-2*D*(mm.dot(A*mm))+ee.dot(yy)**2+2*D**2*p0**2
    denom=4*D
    numerator2=-ee.dot(A.adjugate()*ee)
    denom2=2*A.det()
    point=[0]*len(xs)+[1]+[0]*(len(ys)-1)
    sub=dict(zip(xs+ys,[u+t*w for u,w in zip(point,direction)]))
    j1=rational_jet(numerator.subs(sub, simultaneous=True),denom.subs(sub, simultaneous=True),t,order)
    j2=rational_jet(numerator2.subs(sub, simultaneous=True),denom2.subs(sub, simultaneous=True),t,order)
    return [s.factor(a+b) for a,b in zip(j1,j2)]

if __name__=='__main__':
    v,k=s.symbols('v k', real=True)
    x,a,r,b=s.symbols('x a r b', real=True)
    X,U,Y,B=s.symbols('X U Y B', real=True)
    ch=(v*(v*v+3),[1-v*v,0],1+3*v*v,[3*v*(1-v*v),0])
    print('Computing exact n=2 quartic jets...',flush=True)
    jets=potential_jet(k*b**3,[r,b],[x,a],ch,[X,U,Y,B],4)
    record={str(i):str(z) for i,z in enumerate(jets)}
    (OUT/'zero_n2_jets.json').write_text(json.dumps(record,indent=2))
    for i in range(4): print(i,s.factor(jets[i]),flush=True)
    print('quartic saved; terms',len(s.Poly(jets[4],X,U,Y,B).terms()),flush=True)
