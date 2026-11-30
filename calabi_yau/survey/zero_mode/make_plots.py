"""Inspectible plots and logarithmic power-law fits for certified full exteriors."""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
a=np.genfromtxt(ROOT/'aligned_full4_profile_fine.csv',delimiter=',',names=True)
s=a['s'];f=(a['x1']-a['x2'])/(2*np.sqrt(2));fs=(a['x1_s']-a['x2_s'])/(2*np.sqrt(2))
fits={}
def fn(s,b,p,s0):return b-p*np.log(s+s0)
for lo,hi in [(100,400),(200,600),(400,900)]:
    mask=(s>=lo)&(s<=hi);fit,cov=curve_fit(fn,s[mask],np.log(f[mask]),p0=[-.1,.5,20],bounds=([-5,.2,-lo+.01],[5,.8,300]),ftol=1e-14,xtol=1e-14,gtol=1e-14,maxfev=30000)
    fits[f'{lo}-{hi}']={'log_f_constant':fit[0],'decay_power':fit[1],'s_shift':fit[2],'fit_standard_errors':np.sqrt(np.diag(cov)).tolist(),'expected_decay_power':.5,'max_abs_log_residual':float(max(abs(fn(s[mask],*fit)-np.log(f[mask]))))}
out={'fits':fits,'warning':'Fit errors describe regression residuals in deterministic numerical samples; changing the fitting window measures finite-s model error. They are not statistical confidence intervals.','tidal_scaled_at_s900':float(np.interp(900,s,a['r2_minus_tidal'])*900**3),'tidal_scaled_limit':3/16}
(ROOT/'logarithmic_fits.json').write_text(json.dumps(out,indent=2),encoding='utf8');print(json.dumps(out,indent=2),flush=True)
fig,ax=plt.subplots(1,3,figsize=(13.2,3.9))
for col in ['x1','x2','y1','y2']:ax[0].plot(s,a[col],label=col)
ax[0].set(xlabel='s = -log(r/Q)',ylabel='special coordinates',xlim=(-14,15));ax[0].legend(fontsize=8,ncol=2)
mask=s>=20;ax[1].loglog(s[mask],f[mask],label='full four-scalar solution');ax[1].loglog(s[mask],np.sqrt(3)/(2*np.sqrt(s[mask])),'--',label='leading s^(-1/2)');ax[1].set(xlabel='s',ylabel='G-unit zero-mode amplitude');ax[1].legend(fontsize=8)
ax[2].plot(s,a['log_minus_tidal']);ax[2].set(xlabel='s',ylabel='log(-R second derivative / R)')
fig.tight_layout();fig.savefig(ROOT/'aligned_full4.png',dpi=200)
