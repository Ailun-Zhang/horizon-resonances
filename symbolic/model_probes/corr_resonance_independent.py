"""Independent special-geometry validation of a nonsymmetric cubic branch."""
import json
import mpmath as mp
import sympy as s
from corr_alpha import make_model,evaluate,serial,ROOT
mp.mp.dps=80
rows=json.loads((ROOT/'survey_other.json').read_text())
seed=[r for r in rows if r['model']=='binary_Z0_deform'][-1]
cc=[s.Rational(str(x)) for x in seed['charges']]
mod=make_model('st2',(cc[0],cc[1:3],cc[3],cc[4:]),d111=s.Rational(-3,10))
res=evaluate(mod,mp.mpf(0),[mp.mpf(str(x)) for x in seed['point']])
(ROOT/'corr_resonance_independent.json').write_text(json.dumps(serial(res),indent=2))
print(json.dumps(serial(res),indent=2))
