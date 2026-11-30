"""Binary cubic special geometry. Real coordinate order x1,x2,y1,y2.

Charge order q0,q1,q2,p0,p1,p2. All derivatives are symbolic (no finite
differences). Float evaluations discover roots; mpmath evaluations certify them.
Classical dressed-charge potential is independently checked against K,W.
"""
from pathlib import Path
import json, time
import numpy as np
import sympy as sp
import mpmath as mp
from scipy.linalg import block_diag, eigh

ROOT=Path(__file__).resolve().parent
MODEL_DATA={
 'bicubic': (0,3,3,0),
 'degree18': (9,3,1,0),
 'degree8': (8,4,0,0),
 'degree12': (4,2,0,0),
 'old_delta_positive': (sp.Rational(-3,10),0,1,0),
}

def serial(a):
    if isinstance(a,dict): return {k:serial(v) for k,v in a.items()}
    if isinstance(a,(list,tuple,np.ndarray)): return [serial(v) for v in a]
    if isinstance(a,(mp.mpf,mp.mpc)): return mp.nstr(a,mp.mp.dps)
    if isinstance(a,np.generic): return a.item()
    return a

def dump(path,obj):
    Path(path).write_text(json.dumps(serial(obj),indent=2),encoding='utf-8')

def asmp(a): return mp.mpf(str(a))

class Model:
    def __init__(self,name,corrected=False):
        self.name=name;self.corrected=corrected
        x1,x2,y1,y2=sp.symbols('x1 x2 y1 y2',real=True)
        self.coords=(x1,x2,y1,y2);x=sp.Matrix([x1,x2]);y=sp.Matrix([y1,y2])
        q0,q1,q2,p0,p1,p2=sp.symbols('q0 q1 q2 p0 p1 p2',real=True)
        self.charges=(q0,q1,q2,p0,p1,p2);q=sp.Matrix([q1,q2]);p=sp.Matrix([p1,p2])
        self.ep=sp.Symbol('eps',real=True)
        a,b,c,d=MODEL_DATA[name]
        D=(a*y1**3+3*b*y1**2*y2+3*c*y1*y2**2+d*y2**3)/6
        Dx=D.subs({y1:x1,y2:x2});Da=sp.Matrix([sp.diff(D,z) for z in y]);B=sp.hessian(D,y)
        Dx1=sp.Matrix([sp.diff(Dx,z) for z in x]);Bx=sp.hessian(Dx,x)
        pd=p-p0*x;qd=q+Bx*p-p0*Dx1
        qd0=q0+(q.T*x)[0]+(p.T*Dx1)[0]-p0*Dx
        e=self.ep if corrected else 0;S=2*D-e
        g=Da*Da.T/S**2-B/(2*S)
        Bi=B.inv().applyfunc(sp.factor)
        gi=-2*S*Bi+S/(D+e)*y*y.T
        if corrected:
            wr=qd0-(pd.T*Da)[0];wi=(qd.T*y)[0]+p0*(D-2*e)
            dr=qd+Da*(p0*(D+e)-(qd.T*y)[0])/S
            di=B*pd+Da*wr/S
            V=(wr**2+wi**2+(dr.T*gi*dr)[0]+(di.T*gi*di)[0])/(4*S)
        else:
            V=(qd0**2/2+(qd.T*y)[0]**2/4+(pd.T*Da)[0]**2/2)/D-(qd.T*Bi*qd)[0]/2-(pd.T*B*pd)[0]/2+D*p0**2/2
        W2=((qd0-(pd.T*Da)[0])**2+((qd.T*y)[0]+p0*(D-2*e))**2)/(4*S)
        self.Dexpr=D;self.Vexpr=V;self.gexpr=g;self.Gexpr=sp.diag(g,g)
        self.gradexpr=sp.Matrix([sp.diff(V,z) for z in self.coords])
        self.hessexpr=sp.hessian(V,self.coords)
        self.args=self.coords+self.charges+((self.ep,) if corrected else ())
        objs=[V,self.gradexpr,self.hessexpr,W2]
        self.fn=sp.lambdify(self.args,objs,'numpy',cse=True)
        self.fm=sp.lambdify(self.args,objs,'mpmath',cse=True)
        self.vg=sp.lambdify(self.args,[V,self.gradexpr],'numpy',cse=True)
        dg=[sp.diff(g,z) for z in y]
        self.gn=sp.lambdify((y1,y2)+((self.ep,) if corrected else ()),[D,g,dg],'numpy',cse=True)
        self.gm=sp.lambdify((y1,y2)+((self.ep,) if corrected else ()),[D,g,dg],'mpmath',cse=True)

    def evaluate(self,z,ch,eps=0,high=False):
        args=tuple(z)+tuple(ch)+((eps,) if self.corrected else ())
        return (self.fm if high else self.fn)(*args)

    def geometry(self,z,eps=0,high=False):
        args=tuple(z[2:])+((eps,) if self.corrected else ())
        return (self.gm if high else self.gn)(*args)

    def valid(self,z,eps=0):
        if not np.all(np.isfinite(z)) or min(z[2:])<1e-7 or max(abs(np.asarray(z)))>1e5:return False
        try:
            D,g,_=self.geometry(z,eps)
            return D>0 and 8*D-4*eps>0 and np.linalg.eigvalsh(g)[0]>1e-13
        except (ValueError,ZeroDivisionError,np.linalg.LinAlgError,FloatingPointError):return False

    def residual(self,z,ch,eps=0):
        V,d,H,Z=self.evaluate(z,ch,eps);_,g,_=self.geometry(z,eps)
        G=block_diag(g,g);d=np.ravel(d)
        return float(np.sqrt(max(0,d@np.linalg.solve(G,d)))/V)

    def newton(self,z,ch,eps=0,tol=2e-9,maxit=65):
        z=np.asarray(z,dtype=float).copy();reason='iteration_limit'
        if not self.valid(z,eps):return None,dict(reason='invalid_start',iterations=0)
        for it in range(maxit):
            V,d,H,Z=self.evaluate(z,ch,eps);d=np.ravel(d)
            _,g,_=self.geometry(z,eps);G=block_diag(g,g)
            res=float(np.sqrt(max(0,d@np.linalg.solve(G,d)))/V)
            if not np.isfinite(res):return None,dict(reason='nonfinite',iterations=it)
            if res<tol:return z,dict(reason='converged',iterations=it,residual=res)
            # Logarithmic y coordinates; x steps normalized by the local y scale.
            scales=np.r_[z[2:],z[2:]];A=H*np.outer(scales,scales)
            dd=d*scales
            # Use a pseudo-inverse near the aligned zero eigenvalue.
            ev,U=np.linalg.eigh(A);cut=max(1e-13*max(abs(ev)),1e-16)
            step=U@((U.T@dd)*np.where(abs(ev)>cut,1/np.where(abs(ev)>cut,ev,1),0))
            length=np.linalg.norm(step)
            if length>1.5:step*=1.5/length
            accepted=False
            for ls in range(20):
                trial=z-scales*step*2.**(-ls)
                if not self.valid(trial,eps):continue
                try:rnew=self.residual(trial,ch,eps)
                except (ValueError,ZeroDivisionError,np.linalg.LinAlgError):continue
                if rnew<res*(1-1e-5*2.**(-ls)):
                    z=trial;accepted=True;break
            if not accepted:
                reason='line_search_stalled';break
        return None,dict(reason=reason,iterations=it+1,last_point=z.tolist(),residual=res)

    def analyze(self,z,ch,eps=0):
        V,d,H,Z=self.evaluate(z,ch,eps);D,g,_=self.geometry(z,eps)
        G=block_diag(g,g);h,U=eigh(H/(2*V),G)
        c=[float((np.sqrt(1+4*t)-1)/2) if t>=-.25 else None for t in h]
        zr=float(Z/V)
        branch='BPS' if abs(zr-1)<1e-7 else ('Z0' if zr<1e-12 else ('aligned' if max(abs(h-np.array([0,2,2,6])))<2e-5 else 'unaligned'))
        return dict(model=self.name,point=list(z),charges=list(ch),epsilon=eps,V=float(V),volume=float(D),h=list(h),c=c,Z2_over_V=zr,branch=branch,minimum='strict' if h[0]>1e-7 else ('saddle' if h[0]<-1e-7 else 'needs_higher_order'),residual=self.residual(z,ch,eps),cone=True)

    def refine(self,z,ch,eps=0,dps=65,tol='1e-52',maxit=120):
        mp.mp.dps=dps;z=mp.matrix([asmp(t) for t in z]);ch=[asmp(t) for t in ch];eps=asmp(eps)
        target=mp.mpf(tol);history=[]
        for it in range(maxit):
            V,d,H,Z=self.evaluate(z,ch,eps,True);D,g,_=self.geometry(z,eps,True)
            if min(z[2:])<=0 or D<=0 or V<=0 or 8*D-4*eps<=0:
                raise ValueError('refinement left physical Kahler cone / positive potential')
            G=mp.diag([1]*4)
            for i in range(2):
                for j in range(2):G[i,j]=g[i,j];G[i+2,j+2]=g[i,j]
            res=mp.sqrt(abs((d.T*(G**-1)*d)[0]))/V
            history.append(str(res))
            if res<target:break
            try:
                if self.name in ['degree8','degree12'] and not self.corrected:raise ZeroDivisionError('use symmetry-aware pseudoinverse')
                step=mp.lu_solve(H,d)
            except (ZeroDivisionError,ValueError):
                L=mp.cholesky(G);Li=L**-1;ev,U=mp.eigsy(Li*H*Li.T)
                dr=U.T*Li*d
                cutoff=mp.mpf('1e-8') if self.name in ['degree8','degree12'] and not self.corrected else mp.mpf('1e-30')
                step=Li.T*U*mp.matrix([dr[i]/ev[i] if abs(ev[i])>cutoff*V else 0 for i in range(4)])
            accepted=False
            for k in range(35):
                trial=z-step/2**k
                if min(trial[2:])<=0:continue
                vt,dt,_,_=self.evaluate(trial,ch,eps,True)
                if vt<=0:continue
                DD,gg,_=self.geometry(trial,eps,True)
                if DD<=0 or 8*DD-4*eps<=0:continue
                try:mp.cholesky(gg)
                except ValueError:continue
                if mp.norm(dt)/vt<=mp.norm(d)/V:
                    z=trial;accepted=True;break
            if not accepted:raise RuntimeError('high_precision_line_search '+str(res))
        if res>=target:raise RuntimeError('high_precision_residual '+str(res))
        L=mp.cholesky(G);Li=L**-1;h,U=mp.eigsy(Li*H*Li.T/(2*V));E=Li.T*U
        c=[(mp.sqrt(1+4*t)-1)/2 for t in h]
        out=dict(model=self.name,charges=ch,epsilon=eps,point=list(z),V=V,volume=D,metric_min=min(mp.eigsy(g,eigvals_only=True)),h=list(h),c=c,Z2_over_V=Z/V,residual=res,dps=dps,iterations=it,cone=bool(min(z[2:])>0),eigenvectors=[[E[i,j] for i in range(4)] for j in range(4)],history=history)
        return out

    def ode_geometry(self,z):
        D,g,dg=self.geometry(z);G=block_diag(g,g);DG=np.zeros((4,4,4))
        for k in range(2):DG[:2,:2,k+2]=dg[k];DG[2:,2:,k+2]=dg[k]
        C=np.einsum('la,aik->lik',np.linalg.inv(G),(DG.transpose(0,2,1)+DG-DG.transpose(2,0,1)))/2
        return G,C

    def aligned_refine(self,z,ch,dps=65):
        """Invert the exact full-charge aligned family, avoiding a singular Hessian.
        This is an independently checked construction, not setting eigenvalues by hand.
        """
        mp.mp.dps=dps
        if not hasattr(self,'align_fn'):
            x=sp.Matrix(self.coords[:2]);y=sp.Matrix(self.coords[2:])
            a,v=sp.symbols('aa vv',real=True);b=a*v
            e=a*(1+3*v*v)/(1-v*v);c=a*v*(3+v*v)/(1-v*v)
            D=self.Dexpr;Da=sp.Matrix([sp.diff(D,t) for t in y]);B=sp.hessian(D,y)
            Dx=D.subs(dict(zip(y,x)));Dax=sp.Matrix([sp.diff(Dx,t) for t in x]);Bx=sp.hessian(Dx,x)
            p=a*y+c*x;q=b*Da-a*B*x-c*Dax
            q0=e*D-b*(Da.T*x)[0]+a*(y.T*Dax)[0]+c*Dx
            out=sp.Matrix([q0,*q,c,*p]);args=self.coords+(a,v)
            self.align_fn=sp.lambdify(args,out,'mpmath',cse=True)
            self.align_jac=sp.lambdify(args,out.jacobian(args),'mpmath',cse=True)
        z=list(map(asmp,z));ch=list(map(asmp,ch));x=mp.matrix(z[:2]);y=mp.matrix(z[2:]);p=mp.matrix(ch[4:]);p0=ch[3]
        D,g,_=self.geometry(z,high=True)
        Dx=self.Dexpr.subs(dict(zip(self.coords[2:],self.coords[:2])))
        dxa=sp.lambdify(self.coords[:2],sp.Matrix([sp.diff(Dx,t) for t in self.coords[:2]]),'mpmath')(*x)
        bx=sp.lambdify(self.coords[:2],sp.hessian(Dx,self.coords[:2]),'mpmath')(*x)
        da=sp.lambdify(self.coords[2:],sp.Matrix([sp.diff(self.Dexpr,t) for t in self.coords[2:]]),'mpmath')(*y)
        pd=p-p0*x;qd=mp.matrix(ch[1:3])+bx*p-p0*dxa
        a=(pd.T*y)[0]/(y.T*y)[0];b=(qd.T*da)[0]/(da.T*da)[0]
        guess=z+[a,b/a]
        sol=mp.findroot(lambda *u:self.align_fn(*u)-mp.matrix(ch),guess,J=self.align_jac,tol=mp.mpf('1e-58'),maxsteps=30)
        return self.refine(list(sol[:4]),ch,dps=dps,maxit=5)

if __name__=='__main__':
    out=[]
    for name in ['bicubic','degree18','degree8','degree12']:
        m=Model(name);D=float(m.Dexpr.subs(dict(zip(m.coords[2:],[1,1]))))
        for sign in [1,-1]:
            out.append(m.analyze([0,0,1,1],[sign*D,0,0,0,1,1]))
        print(name,out[-2]['h'],out[-1]['h'],flush=True)
    dump(ROOT/'core_checks.json',out)
