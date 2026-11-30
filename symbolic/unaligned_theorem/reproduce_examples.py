"""Read-only import of the supplied core; independently refine the stated examples."""
import sys
sys.dont_write_bytecode = True
import importlib.util, json, hashlib
from pathlib import Path
import mpmath as mp

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT.parents[1] / 'calabi_yau' / 'survey'
spec = importlib.util.spec_from_file_location('survey_core_readonly', SOURCE/'cy_core.py')
core = importlib.util.module_from_spec(spec)
spec.loader.exec_module(core)
mp.mp.dps = 85
targets = {
    'bicubic': ([-5000,600,-400,6,30,-20], mp.mpf(10), mp.mpf('0.236765214295')),
    'degree18': ([0,-252,-288,-4,48,-42], mp.mpf(6), mp.mpf('0.187046454819')),
}
out={}
for name, (charges, scale, expected) in targets.items():
    rows=json.loads((SOURCE/'data'/f'{name}_certified.json').read_text())['accepted']
    row=min((v for v in rows if v['branch']=='unaligned' and v['minimum']=='strict'), key=lambda v:abs(mp.mpf(v['c'][0])-expected))
    seed=[scale*mp.mpf(v) for v in row['point']]
    model=core.Model(name)
    ans=model.refine(seed,charges,dps=85,tol='1e-72')
    ans['source_hash']=hashlib.sha256((SOURCE/'cy_core.py').read_bytes()).hexdigest()
    ans['source_point']=row['point']
    out[name]=core.serial(ans)
    print(name,'point',*[mp.nstr(v,22) for v in ans['point']],flush=True)
    print('c',*[mp.nstr(v,32) for v in ans['c']],'residual',mp.nstr(ans['residual'],5),flush=True)
(ROOT/'example_crosschecks.json').write_text(json.dumps(out,indent=2),encoding='utf-8')
