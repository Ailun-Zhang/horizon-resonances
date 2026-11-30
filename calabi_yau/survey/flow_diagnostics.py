"""Separate fit statistical error, nonlinear/window bias, and mesh effects."""
from cy_core import *
from scipy.stats import linregress
out={}
for name in ['bicubic','degree18']:
    out[name]=[]
    for endpoint in [35,50,65]:
        f=ROOT/'flows'/f'{name}_flow_{endpoint}.csv'
        if not f.exists():continue
        a=np.genfromtxt(f,delimiter=',',names=True);s=a['s'];runs=[]
        for lo,hi in [(18,27),(25,38),(35,48),(40,55)]:
            if hi>=endpoint-5:continue
            mask=(s>lo)&(s<hi)
            fit=linregress(-s[mask],np.log(abs(a['mode0'][mask])))
            ft=linregress(-s[mask],np.log(-a['Q2_bpp_over_b'][mask]))
            runs.append(dict(window=[lo,hi],c_fit=fit.slope,c_OLS_stderr=fit.stderr,tidal_power=ft.slope,tidal_OLS_stderr=ft.stderr,amplitude_range=[float(min(abs(a['mode0'][mask]))),float(max(abs(a['mode0'][mask]))) ]))
        # Fit U=-M e^s + C2 e^(2s)+C3 e^(3s) over asymptotic region.
        mask=(s>-8)&(s<-5);q=np.exp(s[mask]);u=-a['s'][mask]-a['w'][mask]
        coeff=np.linalg.lstsq(np.column_stack([-q,q*q,q**3]),u,rcond=None)[0]
        out[name].append(dict(endpoint=endpoint,fits=runs,mass_over_Q_asymptotic_fit=coeff[0],asymptotic_fit_window=[-8,-5]))
dump(ROOT/'flows'/'fit_diagnostics.json',out)
for name,runs in out.items():
    for run in runs:print(name,run)
