"""Windows-safe entry point; requires no PowerShell execution-policy change."""
import argparse,subprocess,sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('--checks-only',action='store_true');args=p.parse_args()
commands=[]
if not args.checks_only:
    commands += [('extremal.py','--model','all','--order','100','--dps','110'),('extremal.py','--validate','--order','140','--dps','150'),('run_scan.py',),('validate_thermal.py',)]
commands += [('summarize.py',),('verify_delivery.py',),('validate_fit_qr.py',),('build_report.py',)]
for command in commands:
    subprocess.run([sys.executable,'-u',*command],cwd=ROOT,check=True)
