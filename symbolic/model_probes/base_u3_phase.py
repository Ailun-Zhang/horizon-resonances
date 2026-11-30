"""Arbitrary-phase exact checks; scaling sets Re(v)=1, Im(v)=b real."""
from base_u3_exact import *
b=s.symbols('b',real=True)
out=[analyze(a,1,b) for a in [s.Rational(1,11),s.Rational(1,5)]]
(ROOT/'base_u3_phase.json').write_text(json.dumps(out,indent=2),encoding='utf8')
print(json.dumps(out,indent=2),flush=True)
