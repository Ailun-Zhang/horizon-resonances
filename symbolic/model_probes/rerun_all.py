"""Reproduce the main Python evidence. All outputs/caches confined to this folder.
Exact Wolfram scripts are rerun separately in Wolfram Language.
Use --exploratory for the additional non-exhaustive failed/tuning searches.
"""
import os,sys,subprocess,argparse
from pathlib import Path
ROOT=Path(__file__).resolve().parent
os.environ['MPLCONFIGDIR']=str(ROOT/'.mplconfig')
os.environ['PYTHONPYCACHEPREFIX']=str(ROOT/'.pycache')
os.environ['TMP']=os.environ['TEMP']=str(ROOT/'.tmp')
(ROOT/'.tmp').mkdir(exist_ok=True)
jobs=[('base_pipeline.py',[],'base_pipeline.log'),('base_numerics.py',[],'base_numerics.log'),('base_u3_exact.py',['--general'],'base_u3_general.log'),('base_u3_exact.py',[],'base_u3_resonances.log'),('base_u3_phase.py',[],'base_u3_phase.log'),('survey_run.py',[],'survey_run.log'),('survey_construct.py',[],'survey_construct.log'),('survey_other.py',[],'survey_other.log'),('survey_precision.py',[],'survey_precision.log'),('survey_refine.py',[],'survey_refine.log'),('corr_alpha.py',[],'corr_numeric.log'),('corr_generic.py',[],'corr_generic.log'),('emcs_scan.py',[],'emcs_scan.log')]
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--exploratory',action='store_true');args=ap.parse_args()
    if args.exploratory:jobs += [('survey_tune.py',[],'survey_tune.log'),('corr_resonance_scan.py',[],'corr_resonance_scan.log'),('corr_resonance_charge_scan.py',[],'corr_resonance_charge_scan.log'),('corr_resonance_independent.py',[],'corr_resonance_independent.log')]
    for script,extra,log in jobs:
        print('RUN',script,*extra,flush=True)
        with (ROOT/log).open('w',encoding='utf8') as f:
            subprocess.run([sys.executable,'-u',script,*extra],cwd=ROOT,stdout=f,stderr=subprocess.STDOUT,check=True)
    print('Python evidence complete; rerun exact .wl files in Wolfram Language. Run validate_results.py afterwards.',flush=True)
