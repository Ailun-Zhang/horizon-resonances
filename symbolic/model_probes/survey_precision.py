"""70 decimal digit verification; derivatives are algebraic jets, no finite differences."""
from survey_core import *
from fractions import Fraction
mp.mp.dps=70

def mat(a):return mp.matrix(a.tolist() if isinstance(a,np.ndarray) else a)
def mq(a):return mp.mpf(str(a))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def exact_construct(d,n):
    x=list(map(Fraction,['1/5','-1/7','1/11'][:n]));y=list(map(Fraction,['1','6/5','4/5'][:n]));a=Fraction(1);b=Fraction(1,4);e=Fraction(19,15);c=Fraction(49,60)
    dd=np.array([Fraction(str(z)) for z in d.flat],dtype=object).reshape(d.shape)
    D=sum(dd[i,j,k]*y[i]*y[j]*y[k] for i,j,k in itertools.product(range(n),repeat=3))/6
    Da=[sum(dd[i,j,k]*y[j]*y[k] for j,k in itertools.product(range(n),repeat=2))/2 for i in range(n)]
    p=[a*y[i]+c*x[i] for i in range(n)]
    q=[b*Da[i]-a*sum(dd[i,j,k]*y[j]*x[k] for j,k in itertools.product(range(n),repeat=2))-c*sum(dd[i,j,k]*x[j]*x[k] for j,k in itertools.product(range(n),repeat=2))/2 for i in range(n)]
    q0=e*D-b*dot(Da,x)+a*sum(dd[i,j,k]*y[i]*x[j]*x[k] for i,j,k in itertools.product(range(n),repeat=3))/2+c*sum(dd[i,j,k]*x[i]*x[j]*x[k] for i,j,k in itertools.product(range(n),repeat=3))/6
    def conv(v):return mp.mpf(v.numerator)/v.denominator
    return [conv(v) for v in x+y],[conv(v) for v in [q0]+q+[c]+p],list(map(str,x+y)),list(map(str,[q0]+q+[c]+p))

def analyze_mp(m,pt,ch,quartic=False):
    n=m.n;N=2*n;j=m.jet(pt,ch,3,True);V=j.v;D,g,dg=m.geometry(pt[n:],True);G=mp.zeros(N);DG=np.zeros((N,N,N),dtype=object)
    for a,b in itertools.product(range(n),repeat=2):G[a,b]=g[a,b];G[n+a,n+b]=g[a,b]
    DG[:n,:n,n:]=dg;DG[n:,n:,n:]=dg
    L=mp.cholesky(G);Li=L**-1;h,E=mp.eigsy(Li*mat(j.h)*Li.T/(2*V));U=Li.T*E
    Gi=G**-1;C=np.zeros((N,N,N),dtype=object)
    for l,i,k in itertools.product(range(N),repeat=3):C[l,i,k]=sum(Gi[l,a]*(DG[a,k,i]+DG[a,i,k]-DG[i,k,a]) for a in range(N))/2
    T=j.t.copy()
    for i,k,l in itertools.product(range(N),repeat=3):T[i,k,l]-=sum(C[a,k,l]*j.h[i,a]+C[a,i,k]*j.h[a,l]+C[a,i,l]*j.h[k,a] for a in range(N))
    si=[i for i in range(N) if abs(h[i]-2)<mp.mpf('1e-45')];fa=[i for i in range(N) if abs(h[i]-6)<mp.mpf('1e-45')]
    def project(A,a,b,c):return sum(A[i,k,l]*a[i]*b[k]*c[l] for i,k,l in itertools.product(range(N),repeat=3))
    norms=[]
    for A in [T,j.t]:norms.append(mp.sqrt(sum((project(A,U[:,k],U[:,i],U[:,l])/(20*V))**2 for k in fa for i in si for l in si)))
    out=dict(V=str(V),gradient_residual=str(mp.norm(mat(j.g))/V),h=list(map(str,h)),c=[str((mp.sqrt(1+4*t)-1)/2) for t in h],Gamma_cov=str(norms[0]),Gamma_ord=str(norms[1]),E1dim=len(si),E2dim=len(fa))
    if quartic:
        flat=[i for i in range(N) if abs(h[i])<mp.mpf('1e-45')];heavy=[i for i in range(N) if i not in flat];coeffs=[]
        angles=[0] if len(flat)==1 else [mp.pi*k/8 for k in range(8)]
        for theta in angles:
            f=U[:,flat[0]] if len(flat)==1 else mp.cos(theta)*U[:,flat[0]]+mp.sin(theta)*U[:,flat[1]]
            direct=mp.diff(lambda s:m.jet([pt[i]+s*f[i] for i in range(N)],ch,2,True).v,mp.mpf(0),4)/24
            corrected=direct-sum(project(j.t,U[:,a],f,f)**2/(16*V*h[a]) for a in heavy)
            coeffs.append(str(corrected/V))
        out['effective_quartic_over_V_samples']=coeffs;out['quartic_angles']=[str(x) for x in angles]
        out['flat_cubic_max']=str(max(abs(project(j.t,U[:,a],U[:,b],U[:,c]))/V for a,b,c in itertools.product(flat,repeat=3)))
        if len(flat)==2:
            fitangles=angles[:5]
            fit=mp.matrix([[mp.cos(t)**(4-k)*mp.sin(t)**k for k in range(5)] for t in fitangles])
            co=mp.lu_solve(fit,mp.matrix(list(map(mp.mpf,coeffs[:5]))))
            # P(t)/(1+t^2)^2 on unit circle; polynomial stationary equation.
            from numpy.polynomial import Polynomial
            P=Polynomial([float(z) for z in co]); stat=(Polynomial([1,0,1])*P.deriv()-Polynomial([0,4])*P).trim(1e-14)
            vals=[float(co[4])]+[P(r.real)/(1+r.real*r.real)**2 for r in stat.roots() if abs(r.imag)<1e-8]
            out['effective_quartic_coefficients']=list(map(str,co));out['effective_quartic_unitcircle_min']=min(vals)
    return out

def main():
    out=[]
    for name,d in MODELS.items():
        m=Cubic(name,d);pt,ch,ps,qs=exact_construct(d,m.n);r=analyze_mp(m,pt,ch,True);r.update(model=name,point_exact=ps,charges_exact=qs);out.append(r);print(json.dumps(r),flush=True)
        with open('survey_precision.json','w') as f:json.dump(out,f,indent=2)
if __name__=='__main__':main()
