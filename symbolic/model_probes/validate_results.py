"""Cross-artifact scientific consistency and delivery checks (no results regenerated)."""
from pathlib import Path
import ast,json,hashlib,re,sys
import mpmath as mp
ROOT=Path(__file__).resolve().parent
mp.mp.dps=75
checks=[]
def check(name,condition,detail=None):
    checks.append(dict(name=name,passed=bool(condition),detail=detail))
def read(name):return json.loads((ROOT/name).read_text(encoding='utf8'))
for p in sorted(ROOT.glob('*.py')):
    try:ast.parse(p.read_text(encoding='utf8'));check('Python syntax: '+p.name,True)
    except Exception as e:check('Python syntax: '+p.name,False,str(e))
base=read('base_exact_results.json')
check('18 independent exact baseline records',len(base)==18,len(base))
for r in base:
    check('exact covariant zero: '+r['label'],r['covnorm']=='0',r['covnorm'])
    if r['branch']=='BPS':check('BPS h=2: '+r['label'],set(r['h'])=={'2'},r['h'])
for r in read('base_u3_resonances.json')+read('base_u3_phase.json'):
    check('U3 exact zero '+r['alpha']+' '+r['phase'],r['E1dim']==4 and r['E2dim']==1 and r['all_covariant_zero'] and all(z=='0' for z in r['ordinary_projection_unnormalized']))
for r in read('survey_precision.json'):
    check('70 digit aligned residual '+r['model'],mp.mpf(r['gradient_residual'])<mp.mpf('2e-69'))
    check('70 digit aligned Gamma '+r['model'],mp.mpf(r['Gamma_cov'])<mp.mpf('2e-69'))
    expected=mp.sqrt(len(r['point_exact'])//2)*mp.mpf(4)/(mp.mpf(5)*mp.sqrt(3)*mp.mpf('4.25'))
    check('independent aligned ordinary norm formula '+r['model'],abs(mp.mpf(r['Gamma_ord'])-expected)<mp.mpf('2e-69'))
for r in read('survey_refined.json'):
    if r.get('failed'):continue
    hh=list(map(mp.mpf,r['h']));cc=list(map(mp.mpf,r['c']))
    check('noninteger refined residual '+r['model']+' '+r['q0_factor'],mp.mpf(r['gradient_residual'])<mp.mpf('7e-69'))
    check('c(c+1)=h '+r['model']+' '+r['q0_factor'],max(abs(c*(c+1)-h) for c,h in zip(cc,hh))<mp.mpf('1e-65'))
    check('strict minimum '+r['model']+' '+r['q0_factor'],min(hh)>0)
report=(ROOT/'REPORT.md').read_text(encoding='utf8')
check('report contains no NUL',chr(0) not in report)
for target in re.findall(r'\]\(([^)\s:]+)\)',report):
    check('report local link '+Path(target).name,(ROOT/Path(target).name).exists())
summary=dict(passed=all(c['passed'] for c in checks),checks=len(checks),failures=[c for c in checks if not c['passed']],details=checks)
(ROOT/'QA.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
print(json.dumps({k:v for k,v in summary.items() if k!='details'},indent=2))
raise SystemExit(0 if summary['passed'] else 1)
