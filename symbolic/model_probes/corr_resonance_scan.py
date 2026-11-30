"""Continue the genuinely nonsymmetric branch towards a possible h=6 crossing."""
import json
from pathlib import Path
import numpy as np
import scipy.linalg as sla
from survey_core import Cubic,tensor
ROOT=Path(__file__).resolve().parent
rows=json.loads((ROOT/'survey_other.json').read_text())
seed=[r for r in rows if r['model']=='binary_Z0_deform'][-1]
point=np.array(seed['point']);ch=seed['charges']
out=[]
for a in np.linspace(1,2,101):
    mod=Cubic('binary_Z0_deform_tune',tensor(2,{(0,1,1):1,(0,0,0):-.3*a}))
    new=mod.newton(point,ch,tol=2e-13)
    if new is None:
        out.append({'deformation':a,'failed':True});break
    point=new
    z=mod.analyze(point,ch);z['deformation']=a
    out.append(z)
    print(a,z['c'],flush=True)
    if max(z['h'])>6.01:break
(ROOT/'corr_resonance_scan.json').write_text(json.dumps(out,indent=2))
