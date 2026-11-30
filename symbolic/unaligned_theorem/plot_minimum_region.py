"""A visualization of the exact stability inequality; not a proof by sampling."""
import os,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
os.environ['MPLCONFIGDIR']=str(ROOT/'.mplconfig')
sys.dont_write_bytecode=True
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
a=np.linspace(-.9999,.4999,1001);v=np.linspace(-1,1,651)
aa,cc=np.meshgrid(a,v);ss=np.sqrt(np.maximum(0,1-cc**2))
A=2+16*aa*(1+aa)/3;e=4*aa*(1+7*aa)/3;beta=-12*aa*(1+2*aa)
k=-8*np.sqrt(2)*aa*np.sqrt((1+aa)*(1-2*aa))/3
T=np.zeros(aa.shape+(3,3));T[...,0,0]=A;T[...,0,1]=T[...,1,0]=k
T[...,1,1]=2+2*e+beta*cc;T[...,1,2]=T[...,2,1]=-beta*ss;T[...,2,2]=2-beta*cc
h=np.linalg.eigvalsh(T);cm=(np.sqrt(1+4*np.maximum(0,h[...,0]))-1)/2
dp=-8*(1+2*aa)*(-1+4*aa+8*aa**2)*(1+6*aa+12*aa**2)
dm=-8*(1+2*aa)*(1+4*aa)*(1+4*aa+8*aa**2)*(-1+6*aa+12*aa**2)
det=(1+cc)*dp/2+(1-cc)*dm/2
cm=np.ma.masked_where(det<=0,cm)
fig,ax=plt.subplots(figsize=(10,5.6),constrained_layout=True)
im=ax.pcolormesh(aa,cc,cm,shading='auto',vmin=0,vmax=1,cmap='viridis',rasterized=True)
ax.contour(aa,cc,det,levels=[0],colors='black',linewidths=.7)
for x,label in [(-.5,'degenerate cubic'),(0,'Z = 0 limit')]:
    ax.axvline(x,color='white',lw=2);ax.axvline(x,color='black',ls='--',lw=.7)
    ax.text(x+.012,-.94,label,rotation=90,fontsize=8,va='bottom')
ax.set(xlabel=r'$a=(4t^2/3-1)/(8t^2/3+1)$',ylabel=r'$\chi=\cos(2\theta)$',xlim=(-1,.5),ylim=(-1,1),title='Binary cubic strict minima: exact determinant inequality')
fig.colorbar(im,ax=ax,label=r'$c_{\min}$')
fig.savefig(ROOT/'minimum_region.png',dpi=200)
print('Saved minimum_region.png')
