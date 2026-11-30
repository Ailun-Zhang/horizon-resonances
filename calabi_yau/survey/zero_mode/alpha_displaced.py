"""Seek displaced minima created by the quantum instability of degree18 v=2.
Retains every failed/returned-saddle attempt. Final roots/spectra at 70 digits.
"""
from pathlib import Path
import sys,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from cy_core import Model,mp,serial,np
ROOT=Path(__file__).resolve().parent;mp.mp.dps=70
M=Model('degree18',corrected=True);C=Model('degree18')
rows=json.loads((ROOT.parent/'data'/'degree18_alpha.json').read_text())['results']
rows=[r for r in rows if r.get('branch')=='aligned_phase_2.0' and r.get('classical_volume') in [30,100] and 'corrected' in r]
out=[]

def attempt(z,ch,eps,label):
    entry={'label':label,'start':serial(list(z)),'epsilon':str(eps)}
    try:
        root,info=M.newton(np.array(list(map(float,z))),list(map(float,ch)),float(eps),tol=1e-12,maxit=150)
        entry['float_solver']=info
        if root is None:out.append(entry);return None
        r=M.refine(root,ch,eps=eps,dps=70,tol='1e-54',maxit=100)
        entry['root']=r;entry['strict_minimum']=bool(min(r['h'])>mp.mpf('1e-35'))
        out.append(entry);return r
    except Exception as e:entry['error']=str(e);out.append(entry);return None

for row in rows:
    vol=row['classical_volume'];ch=list(map(mp.mpf,row['charges']));ep=mp.mpf(row['epsilon']);base=row['classical'];corr=row['corrected']
    zb=mp.matrix(list(map(mp.mpf,base['point'])));zc=mp.matrix(list(map(mp.mpf,corr['point'])))
    U=[mp.matrix(list(map(mp.mpf,t))) for t in base['eigenvectors']];h=list(map(mp.mpf,base['h']));V=mp.mpf(base['V']);f=U[0]
    mixed=[mp.diff(lambda t:(f.T*C.evaluate(zb+t*U[i],ch,high=True)[2]*f)[0],mp.mpf(0)) for i in range(1,4)]
    shift=sum((-mixed[i-1]/(4*V*h[i])*U[i] for i in range(1,4)),start=mp.zeros(4,1))
    k=mp.diff(lambda t:C.evaluate(zb+t*f,ch,high=True)[0],mp.mpf(0),4)/(24*V)-sum(mixed[i-1]**2/(16*V*V*h[i]) for i in range(1,4))
    hc=mp.mpf(corr['h'][0]);fc=mp.matrix(list(map(mp.mpf,corr['eigenvectors'][0])));amp=mp.sqrt(-hc/(2*k))
    gg=C.geometry(zb,high=True)[1];GG=mp.zeros(4)
    for i in range(2):
        for j in range(2):GG[i,j]=gg[i,j];GG[i+2,j+2]=gg[i,j]
    if (f.T*GG*fc)[0]<0:fc=-fc
    print('CASE',vol,'k',mp.nstr(k,20),'amp',mp.nstr(amp,20),flush=True)
    for sign in [-1,1]:
        found=None
        for factor in [1,mp.mpf('1.5'),mp.mpf('.6'),2]:
            z=zc+sign*factor*amp*fc+(factor*amp)**2*shift
            r=attempt(z,ch,ep,f'vol{vol}_direct_sign{sign}_factor{factor}')
            if r and min(r['h'])>0:
                found=r;print('MIN',vol,sign,*[mp.nstr(t,18) for t in r['c']],flush=True);break
        if not found:
            previous=None
            for frac in [mp.mpf('.01'),mp.mpf('.03'),mp.mpf('.1'),mp.mpf('.2'),mp.mpf('.4'),mp.mpf('.6'),mp.mpf('.8'),mp.mpf(1)]:
                if previous is None:
                    center=M.refine(zb,ch,eps=ep*frac,dps=70,tol='1e-55',maxit=100)
                    h0=mp.mpf(center['h'][0]);u0=mp.matrix(center['eigenvectors'][0]);amp0=mp.sqrt(abs(h0)/(2*k))
                    if (f.T*GG*u0)[0]<0:u0=-u0
                    z=mp.matrix(center['point'])+sign*amp0*u0+amp0**2*shift
                else:z=mp.matrix(previous['point'])
                r=attempt(z,ch,ep*frac,f'vol{vol}_continue_sign{sign}_frac{frac}')
                if not r or min(r['h'])<=0:print('CONT_FAIL',vol,sign,frac,flush=True);break
                previous=r
                print('CONT_MIN',vol,sign,frac,mp.nstr(min(r['h']),15),flush=True)
    (ROOT/'alpha_displaced_results.json').write_text(json.dumps(serial(out),indent=2),encoding='utf8')
print('COMPLETE_ATTEMPTS',len(out),flush=True)
