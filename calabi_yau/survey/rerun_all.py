"""Rerun accepted numerical computations inside this directory.
Default: read-back QA. --full: rebuild numerical data/flows (several minutes).
Wolfram Language checks are rerun separately (see ARTIFACTS.md).
"""
from pathlib import Path
import sys,subprocess,json,os
ROOT=Path(__file__).resolve().parent
PYTHON=Path(sys.executable)
LOGS=ROOT/'rerun_logs'
def run(args):
    LOGS.mkdir(exist_ok=True);name='_'.join(str(v).replace('/','_').replace('\\','_') for v in args)+'.log'
    with (LOGS/name).open('w',encoding='utf8') as f:
        p=subprocess.run([str(PYTHON),'-X','utf8',*args],cwd=ROOT,stdout=f,stderr=subprocess.STDOUT)
    print('exit',p.returncode,*args,flush=True)
    if p.returncode:raise SystemExit(p.returncode)
if '--full' in sys.argv:
    run(['cy_core.py'])
    for name in ['bicubic','degree18','degree8','degree12']:
        run(['scan_branches.py',name,'300','8'])
        run(['refine_scan.py',name])
    for name in ['bicubic','degree18']:
        run(['quartic_inventory.py',name])
        run(['correction_survey.py',name])
        run(['full_exteriors.py',name])
    for script in ['structured_families.py','alpha_fold.py','flow_diagnostics.py','normalize_flow_metadata.py','summarize_data.py']:
        run([script])
    for script in ['derive_quartic.py','phase_numeric.py','full_log_flow.py','aligned_exterior.py','aligned_full4.py','full4_validation.py','make_plots.py','alpha_displaced.py']:
        run(['zero_mode/'+script])
run(['verify_delivery.py'])
if '--print' in sys.argv:run(['make_report_print.py'])
print('Official Wolfram Get commands and source-render reruns are listed in ARTIFACTS.md.')
