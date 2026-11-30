"""Exact-point constructions and high precision verification for cubic families."""
from survey_core import *
import fractions

def aligned_charges(model,x,y,a=1,b=.25):
    # b/a is v in the nonBPS t3 criticality parametrization.
    n=model.n;d=model.d;v=b/a; e=a*(1+3*v*v)/(1-v*v);c=a*v*(3+v*v)/(1-v*v)
    D=model.geometry(y)[0]
    Da=np.einsum('ijk,j,k->i',d,y,y)/2
    p=a*y+c*x
    q=b*Da-a*np.einsum('ijk,j,k->i',d,y,x)-c*np.einsum('ijk,j,k->i',d,x,x)/2
    q0=e*D-b*np.dot(Da,x)+a*np.einsum('ijk,i,j,k',d,y,x,x)/2+c*np.einsum('ijk,i,j,k',d,x,x,x)/6
    return np.r_[q0,q,c,p]

def Z0_charges(model,point,v):
    n=model.n;d=model.d;z=np.array(point);t=z[:n]+1j*z[n:];D,g,_=model.geometry(z[n:])
    Da=np.einsum('ijk,j,k->i',d,z[n:],z[n:])/2
    def fun(ch):
        q0=ch[0];q=ch[1:n+1];p0=ch[n+1];p=ch[n+2:]
        W=q0+q@t+np.einsum('ijk,i,j,k',d,p,t,t)/2-p0*np.einsum('ijk,i,j,k',d,t,t,t)/6
        dw=q+np.einsum('ijk,j,k->i',d,p,t)-p0*np.einsum('ijk,j,k->i',d,t,t)/2+1j*Da*W/(2*D)
        return np.r_[W,dw]
    M=np.array([fun(row) for row in np.eye(2*n+2)]).T
    A=np.r_[M.real,M.imag];rhs=np.r_[0,g@np.conj(v)]
    return np.linalg.solve(A,np.r_[rhs.real,rhs.imag])

def main():
    out=[]
    for name,d in MODELS.items():
        m=Cubic(name,d);n=m.n;x=np.array([.2,-1/7,1/11][:n]);y=np.array([1,1.2,.8][:n])
        ch=aligned_charges(m,x,y);r=m.analyze(np.r_[x,y],ch);r['label']='constructed_generic';out.append(r);print(json.dumps(r),flush=True)
    for alpha in [-.1,-.05,0,.05,.1,.2]:
        d=tensor(3,{(0,1,2):1,(2,2,2):6*alpha});m=Cubic('STU_plus_U3_'+str(alpha),d)
        point=np.array([.2,-1/7,1/11,1,1.2,.8]);v=np.array([1+.4j,0,0]);ch=Z0_charges(m,point,v)
        if not m.valid(point):continue
        r=m.analyze(point,ch);r['label']='Z0_constructed';out.append(r);print(json.dumps(r),flush=True)
    with open('survey_constructed.json','w') as f:json.dump(out,f,indent=2)
if __name__=='__main__':main()
