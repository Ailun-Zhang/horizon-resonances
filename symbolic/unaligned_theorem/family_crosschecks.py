"""Map every supplied strict unaligned minimum to the canonical family."""
import sys
sys.dont_write_bytecode=True
import json, importlib.util
from pathlib import Path
import mpmath as mp
import sympy as sp
ROOT=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('core',ROOT.parents[1]/'calabi_yau'/'survey'/'cy_core.py')
core=importlib.util.module_from_spec(spec);spec.loader.exec_module(core)
mp.mp.dps=80
def canon(Z,f):
    q0=mp.sqrt(8)*(Z.real+2*f[0].imag)/4
    q1=mp.sqrt(8)*(3*Z.imag-2*f[0].real)/4
    q2=mp.sqrt(8)*f[1].real
    p0=mp.sqrt(8)*(Z.imag+2*f[0].real)/4
    p1=mp.sqrt(8)*(mp.mpf(2)/3*f[0].imag-Z.real)/4
    p2=-mp.sqrt(8)*f[1].imag/2
    return [q0,q1,q2,p0,p1,p2]
def matrix(a,theta):
    A=2+mp.mpf(16)/3*a*(1+a)
    d=mp.mpf(2)/3*(3+2*a+14*a*a)
    e=mp.mpf(4)/3*a*(1+7*a)
    beta=-12*a*(1+2*a)
    k=-8*mp.sqrt(2)/3*a*mp.sqrt((1+a)*(1-2*a))
    c=mp.cos(2*theta);s=mp.sin(2*theta)
    return mp.matrix([[A,k,0],[k,d+e+beta*c,-beta*s],[0,-beta*s,d-e-beta*c]])

results=[]
for name in ['bicubic','degree18']:
    m=core.Model(name)
    x=m.coords[:2]; y=m.coords[2:]; q0,q1,q2,p0,p1,p2=m.charges
    t=sp.Matrix([x[i]+sp.I*y[i] for i in range(2)])
    Dt=m.Dexpr.subs(dict(zip(y,t)), simultaneous=True)
    Da=sp.Matrix([sp.diff(m.Dexpr,v) for v in y]); B=sp.hessian(m.Dexpr,y)
    W=q0+q1*t[0]+q2*t[1]+sum([p1,p2][i]*Da[i].subs(dict(zip(y,t)),simultaneous=True) for i in range(2))-p0*Dt
    Z=W/sp.sqrt(8*m.Dexpr)
    fs=sp.Matrix([(sp.diff(W,x[i])+sp.I*Da[i]*W/(2*m.Dexpr))/sp.sqrt(8*m.Dexpr) for i in range(2)])
    zf=sp.lambdify(m.args,[Z,fs],'mpmath',cse=True)
    dafn=sp.lambdify(y,Da,'mpmath');dfn=sp.lambdify(y,m.Dexpr,'mpmath')
    rows=json.loads((ROOT.parents[1]/'calabi_yau'/'survey'/'data'/f'{name}_certified.json').read_text())['accepted']
    rows=[row for row in rows if row['branch']=='unaligned' and row['minimum']=='strict']
    for row in rows:
        z=list(map(mp.mpf,row['point']));charges=list(map(mp.mpf,row['charges']))
        vol,g,_=m.geometry(z,high=True);Da0=dafn(*z[2:]);v=mp.matrix([Da0[1],-Da0[0]])
        v/=mp.sqrt(2*(v.T*g*v)[0]); A=mp.matrix([[z[2],v[0]],[z[3],v[1]]])
        b=dfn(*v)/vol
        zz,ff=zf(*(z+charges));fc=A.T*ff
        ratio=fc[0]/fc[1];t0=ratio.real;theta=mp.arg(fc[1]);rho=abs(fc[1]);u=4*t0*t0/3;a=(u-1)/(2*u+1)
        predicted=sorted([mp.mpf(2),*mp.eigsy(matrix(a,theta),eigvals_only=True)])
        observed=list(map(mp.mpf,row['h']))
        entry=dict(model=name,charge_index=row.get('charge_index'),b=b,t=t0,u=u,a=a,theta=theta,
            ratio_imaginary=ratio.imag,root_residual=8*t0*t0-9*b*t0-3,
            central_charge_residual=abs(zz+mp.j*rho*((4*t0*t0-3)/(3*t0))*mp.exp(3*mp.j*theta)/2)/mp.sqrt(mp.mpf(row['V'])),
            spectrum_error=max(abs(predicted[i]-observed[i]) for i in range(4)),
            z_ratio_error=abs(a*a-mp.mpf(row['Z2_over_V'])),
            predicted_h=predicted,canonical_charges=canon(zz,fc))
        results.append(core.serial(entry))
    print(name,'mapped',len(rows),flush=True)
summary={k:mp.nstr(max(abs(mp.mpf(e[k])) for e in results),10) for k in ['ratio_imaginary','root_residual','central_charge_residual','spectrum_error','z_ratio_error']}
out={'dps':mp.mp.dps,'count':len(results),'maximum_errors':summary,'rows':results}
(ROOT/'family_crosschecks.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
print(summary)
