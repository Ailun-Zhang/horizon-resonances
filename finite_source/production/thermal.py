"""Arbitrary precision horizon collocation; all artifacts remain beside this file.

Map s=log((u+k)/(2k))/L, L=log((1+k)/(2k)), 0<=s<=1.
The scalar operator is a*d_s^2+L*d_s, a=(u-k)/(u+k).
Newton uses analytic local Jacobians and FLINT midpoint linear solves.
No interval enclosure of the BVP is claimed; validation is by convergence.
"""
import sys, json, time, argparse
from pathlib import Path
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'vendor'))
from flint import arb, arb_mat, ctx
import sympy as sp

def astr(x,n=None):
    return x.mid().str(n or ctx.dps-5,radius=False,more=True)

def powi(x,n):
    # arb.__pow__ in python-flint 0.9 uses log on balls straddling zero.
    # Integer powers must use multiplication instead.
    if n<0:return 1/powi(x,-n)
    ans=arb(1)
    while n:
        if n&1:ans=ans*x
        x=x*x;n//=2
    return ans

def model_functions(name):
    if name=='delayed':
        x1,x2,y=sp.symbols('x1 x2 y'); phi=[x1,x2,y]
        w=1+(x1*x1+x2*x2)/2+y*y+sp.Rational(3,5)*y*(x1*x1-x2*x2)+sp.Rational(1,5)*x1**3
        v=w*w+sum(sp.diff(w,q)**2 for q in phi)
        metric=[sp.Integer(1)]*3; conn=[0]*3
    else:
        x,y=sp.symbols('x y'); phi=[x,y]
        if name=='exp':
            v=(sp.exp(2*sp.sqrt(3)*y)*sp.cosh(2*sp.sqrt(2)*x)+sp.exp(-2*sp.sqrt(3)*y))/2
            metric=[sp.Integer(1)]*2; conn=[0]*2
        elif name=='t3':
            v=(y**3+3*x*x*y+(1-x**3)**2/y**3+3*x**4/y)/2
            metric=[sp.Rational(3,4)/y**2]*2; conn=None
        else: raise ValueError(name)
    d=len(phi); g,L,a=sp.symbols('g L a'); q=phi+[g]
    p=list(sp.symbols('p:'+str(d+1)))
    if conn is None: conn=[-2*p[0]*p[1]/y,(p[0]**2-p[1]**2)/y]
    norm=sum(metric[j]*p[j]**2 for j in range(d))
    grad=[sp.diff(v,x)/metric[j] for j,x in enumerate(phi)]
    rr=[L*p[j]+a*conn[j]-L**2*grad[j]/(2*g*g) for j in range(d)]
    rr.append(-L*p[d]+g*norm)
    rh=p[d]-L*(g*g-v)/g
    mods=[{'sqrt':lambda z:arb(z).sqrt(),'exp':lambda z:z.exp(),'sinh':lambda z:z.sinh(),'cosh':lambda z:z.cosh()},'math']
    expr=rr+[sp.diff(r,z) for r in rr for z in q]+[sp.diff(r,z) for r in rr for z in p]+[sp.diff(r,z) for r in rr for z in [L,a]]
    f=sp.lambdify(q+p+[L,a],expr,modules=mods,cse=True)
    # Rational constants must enter arbitrary precision arithmetic, not Python float.
    # sympy printer emits divisions of ints; wrap all literal integer ratios in arb.
    import inspect, re
    def exact_lambdify(args,expr):
        fn=sp.lambdify(args,expr,modules=mods,cse=True)
        src=inspect.getsource(fn)
        src=re.sub(r'(?<![\w.])(\d+)/(\d+)(?![\w.])',r'(arb(\1)/\2)',src)
        import ast
        class IntPower(ast.NodeTransformer):
            def visit_BinOp(self,node):
                self.generic_visit(node)
                if isinstance(node.op,ast.Pow):
                    return ast.copy_location(ast.Call(func=ast.Name(id='powi',ctx=ast.Load()),args=[node.left,node.right],keywords=[]),node)
                return node
        tree=ast.fix_missing_locations(IntPower().visit(ast.parse(src)))
        ns=dict(fn.__globals__); ns['arb']=arb;ns['powi']=powi
        exec(compile(tree,'<exact_sympy>','exec'),ns)
        ns[fn.__name__].generated_source=src
        return ns[fn.__name__]
    f=exact_lambdify(q+p+[L,a],expr)
    fh=exact_lambdify(q+p+[L], [rh]+[sp.diff(rh,z) for z in q]+[sp.diff(rh,z) for z in p])
    fv=exact_lambdify(phi,[v]+metric)
    return d,f,fh,fv

MODELS={}
GRIDS={}
def grid(n):
    key=(n,ctx.prec)
    if key in GRIDS:return GRIDS[key]
    s=[(1-(arb.pi()*j/n).cos())/2 for j in range(n+1)]
    s[0]=arb(0);s[-1]=arb(1)
    c=[arb(2) if j in [0,n] else arb(1) for j in range(n+1)]
    dd=[]
    for i in range(n+1):
        row=[arb(0) if i==j else c[i]/c[j]*((-1)**(i+j))/(s[i]-s[j]) for j in range(n+1)]
        row[i]=-sum(row);dd.append(row)
    D=arb_mat(dd);D2=D*D
    GRIDS[key]=(s,D,D2)
    return s,D,D2

def solve(model,k,source,n=80,dps=70,tol='1e-48',guess=None,verbose=False,target_theta=None):
    started=time.perf_counter();ctx.dps=dps
    if model not in MODELS:MODELS[model]=model_functions(model)
    d,fun,fh,fv=MODELS[model];m=d+1;h=n+1
    k=arb(str(k));source=[arb(str(x)) for x in source];L=((1+k)/(2*k)).log()
    ss,D,D2=grid(n);uu=[k*(2*(L*s).exp()-1) for s in ss]
    aa=[(u-k)/(u+k) for u in uu];aa[0]=arb(0)
    if guess is None:
        vals=[]
        for j in range(d):
            c=2 if j==d-1 else 1
            base=arb(1) if model=='t3' and j==1 else arb(0)
            vals.append([base+(source[j]-base)*(u if c==1 else (3*u*u-k*k)/(3-k*k)) for u in uu])
        amp=sum(powi(source[j]-(1 if model=='t3' and j==1 else 0),2) for j in range(d))
        vals.append([1+amp/2*(1-u)*(u+k*k) for u in uu])
    else:
        vals=[[arb(v) for v in row] for row in guess]
    converged=False;last=arb(1)
    for it in range(16):
        L=((1+k)/(2*k)).log();Lp=-1/(k*(1+k))
        uu=[k*(2*(L*s).exp()-1) for s in ss]
        aa=[1-(-L*s).exp() for s in ss];aa[0]=arb(0)
        ap=[s*Lp*(-L*s).exp() for s in ss]
        Q=arb_mat(h,m,[vals[j][i] for i in range(h) for j in range(m)])
        P=D*Q;DD=D2*Q
        R=arb_mat(m*h,1);J=arb_mat(m*h,m*h);Rk=arb_mat(m*h,1)
        for i in range(h):
            q=[Q[i,j] for j in range(m)];p=[P[i,j] for j in range(m)]
            if i==n:
                for r in range(m):R[r*h+i,0]=q[r]-(source[r] if r<d else 1);J[r*h+i,r*h+i]=1
                continue
            z=fun(*(q+p+[L,aa[i]]));z=[arb(t) for t in z]
            for r in range(m):
                ri=r*h+i;scale=aa[i] if r<d else arb(1)
                R[ri,0]=z[r]+scale*DD[i,r]
                Rk[ri,0]=z[m+2*m*m+2*r]*Lp+z[m+2*m*m+2*r+1]*ap[i]+(ap[i]*DD[i,r] if r<d else 0)
                for c in range(m):
                    jq=z[m+r*m+c];jp=z[m+m*m+r*m+c]
                    for j in range(h):
                        val=jp*D[i,j]
                        if c==r:val+=scale*D2[i,j]
                        if j==i:val+=jq
                        J[ri,c*h+j]=val
            if i==0:
                z=[arb(t) for t in fh(*(q+p+[L]))];ri=d*h
                R[ri,0]=z[0]
                Rk[ri,0]=-(p[d]-z[0])/L*Lp
                for c in range(m):
                    for j in range(h):J[ri,c*h+j]=z[1+m+c]*D[i,j]+(z[1+c] if j==0 else 0)
        res=max(abs(R[i,0]).mid() for i in range(m*h))
        try:
            rhs=arb_mat(m*h,2,[-(R[i,0] if c==0 else Rk[i,0]) for i in range(m*h) for c in range(2)])
            delta=J.solve(rhs,algorithm='approx')
        except ZeroDivisionError:
            import numpy as np
            ja=np.array([[float(J[i,j].mid()) for j in range(m*h)] for i in range(m*h)])
            print('matrix debug',model,'finite',np.isfinite(ja).all(),'nan indices',np.argwhere(~np.isfinite(ja))[:20].tolist(),flush=True)
            if np.isfinite(ja).all():print('singular values',np.linalg.svd(ja,compute_uv=False)[-8:],flush=True)
            raise
        dk=arb(0)
        if target_theta is not None:
            th=k*(1-k*k).sqrt()/(1+k)**2/vals[d][0]**2
            thg=-2*th/vals[d][0]
            thk=th*(1/k-k/(1-k*k)-2/(1+k))
            dk=(arb(str(target_theta))-th-thg*delta[d*h,0])/(thk+thg*delta[d*h,1])
            for j in range(m*h):delta[j,0]+=dk*delta[j,1]
        last=max([abs(delta[i,0]).mid() for i in range(m*h)]+[abs(dk).mid()])
        for j in range(m):
            for i in range(h):vals[j][i]=(vals[j][i]+delta[j*h+i,0]).mid()
        k=(k+dk).mid()
        if verbose:print('newton',it,'res',astr(res,7),'step',astr(last,7),flush=True)
        if last < arb(tol):converged=True;break
    if not converged:raise RuntimeError(('Newton failed',model,astr(k),astr(last)))
    L=((1+k)/(2*k)).log();Lp=-1/(k*(1+k))
    uu=[k*(2*(L*s).exp()-1) for s in ss];aa=[1-(-L*s).exp() for s in ss]
    Q=arb_mat(h,m,[vals[j][i] for i in range(h) for j in range(m)]);P=D*Q
    gh=vals[-1][0]; gp=P[n,d]/(L*(1+k));b0=(1-k*k).sqrt();m0=1/b0
    F=m0-b0*gp-k*m0/2;S=arb.pi()*m0*m0*(1+k)**2*gh**2
    theta=k*b0/(1+k)**2/gh**2
    tangent=arb_mat(h,m,[delta[j*h+i,1] for i in range(h) for j in range(m)])
    tangent_p=D*tangent;ghk=tangent[0,d]
    gp1k=tangent_p[n,d]/(L*(1+k))-gp*(Lp/L+1/(1+k))
    thetak=theta*(1/k-k/(1-k*k)-2/(1+k)-2*ghk/gh)
    m0k=k*m0**3
    Fk=m0k+k/b0*gp-b0*gp1k-(m0+k*m0k)/2
    firstlaw=Fk+S*thetak/(2*arb.pi())
    constraints=[]
    for i in range(h):
        vmet=fv(*[Q[i,j] for j in range(d)]);v=arb(vmet[0]);norm=sum(arb(vmet[1+j])*powi(P[i,j],2) for j in range(d))
        g=Q[i,d];gpS=P[i,d]
        constraints.append(abs(g*g-2*uu[i]*g*gpS/(L*(uu[i]+k))+aa[i]*(gpS*gpS+g*g*norm)/(L*L)-v).mid())
    result={'model':model,'k':astr(k),'source':[astr(z) for z in source],'theta':astr(theta),'F':astr(F),'S':astr(S),'gh':astr(gh),'gp1':astr(gp),'horizon':[astr(vals[j][0]) for j in range(d)],'constraint_max':astr(max(constraints)),'firstlaw_residual':astr(firstlaw),'dFdk':astr(Fk),'dthetadk':astr(thetak),'newton_step':astr(last),'n':n,'dps':dps,'iterations':it+1,'seconds':time.perf_counter()-started}
    return result,[[astr(v) for v in row] for row in vals]

def append_jsonl(path,item):
    with open(path,'a',encoding='utf-8') as f:
        f.write(json.dumps(item,ensure_ascii=False)+'\n');f.flush()
        import os;os.fsync(f.fileno())

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--model',default='exp');p.add_argument('--k',default='0.05');p.add_argument('--source',default='0.1,0');p.add_argument('--theta');p.add_argument('--n',type=int,default=80);p.add_argument('--dps',type=int,default=70);p.add_argument('--out',default='data/thermal_validation.jsonl');args=p.parse_args()
    r,_=solve(args.model,args.k,args.source.split(','),args.n,args.dps,verbose=True,target_theta=args.theta)
    append_jsonl(ROOT/args.out,r);print(json.dumps(r,indent=2))
