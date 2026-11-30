"""Refine the generic t3 first-order correction coefficients independently."""
import json
import sympy as s
import mpmath as mp
from corr_alpha import make_model, evaluate, serial, ROOT

mp.mp.dps=80
mod=make_model('t3',(1,[s.Rational(7,10)],s.Rational(3,10),[1]))
base=evaluate(mod,mp.mpf(0),[mp.mpf('-.1'),mp.mpf(1)])
result={'base':base,'refinements':[]}
for ee in ['1e-8','1e-12']:
    ep=mp.mpf(ee)
    plus=evaluate(mod,ep,base['point']);minus=evaluate(mod,-ep,base['point'])
    slopes={key:[(plus[key][j]-minus[key][j])/(2*ep) for j in range(len(plus[key]))] for key in ['point','h','c']}
    slopes['V']=(plus['V']-minus['V'])/(2*ep)
    slopes['gamma_norm_abs_coefficient']=(plus['gamma_continued']+minus['gamma_continued'])/(2*ep)
    slopes['ordinary_norm']=(plus['ordinary_continued']-minus['ordinary_continued'])/(2*ep)
    result['refinements'].append({'epsilon':ee,'slopes':slopes,'plus':plus,'minus':minus})
(ROOT/'corr_generic.json').write_text(json.dumps(serial(result),indent=2),encoding='utf-8')
print(json.dumps(serial(result),indent=2))
