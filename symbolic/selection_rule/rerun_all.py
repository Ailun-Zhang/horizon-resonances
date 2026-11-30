"""Rebuild the mathematical evidence in this directory.

Default: all Python calculations and validation. Add --wolfram to rerun the
installed Wolfram kernel scripts as well (kernel from $WOLFRAM_KERNEL or
`wolfram` on PATH). No prior evidence directory is imported or modified.
"""
from pathlib import Path
import argparse, subprocess, json, os, sys, time
ROOT=Path(__file__).resolve().parent
PYTHON=Path(sys.executable)
WOLFRAM=Path(os.environ.get("WOLFRAM_KERNEL","wolfram"))
ap=argparse.ArgumentParser()
ap.add_argument("--wolfram",action="store_true")
ap.add_argument("--validate-only",action="store_true")
args=ap.parse_args()
env=dict(os.environ,PYTHONUTF8="1",PYTHONDONTWRITEBYTECODE="1")
records=[]
def run(script,exe=PYTHON,flags=()):
    start=time.monotonic()
    log=ROOT/(Path(script).stem+"_rerun.log")
    with log.open("w",encoding="utf-8") as f:
        cp=subprocess.run([str(exe),*flags,str(ROOT/script)],cwd=ROOT,env=env,
                          stdout=f,stderr=subprocess.STDOUT,text=True,encoding="utf-8")
    rec={"script":script,"exit_code":cp.returncode,
         "seconds":round(time.monotonic()-start,3),"log":log.name}
    records.append(rec)
    print(json.dumps(rec),flush=True)
    (ROOT/"rerun_results.json").write_text(json.dumps(records,indent=2),encoding="utf-8")
    if cp.returncode:
        raise SystemExit(f"Failed: {script}; see {log.name}")
if not args.validate_only:
    for script in ["zero_exact.py","zero_analyze.py","zero_fourth.py",
                   "zero_n3_reduced.py","zero_n3_fourth.py",
                   "beyond_counterexample.py","beyond_alpha_and_jet.py","beyond_alpha_tuned.py"]:
        run(script)
    if args.wolfram:
        for script in ["aligned_exact.wl","zero_verify.wl","zero_invariant_verify.wl","beyond_exact.wl"]:
            run(script,WOLFRAM,("-script",))
run("document_qa.py")
run("validate_results.py")
