"""Verify and rerun the original author's reproducibility package without modifying it.

The original package (directory `Resonance_Reproducibility/`, distributed separately) is
referenced here only by the SHA-256 list AUTHOR_PACKAGE.sha256. This script

  1. checks every file of the given package against that list,
  2. copies its code/ and reproduce.py into a temporary working directory,
  3. runs reproduce.py there (about 30 s on a workstation), and
  4. compares each regenerated data/*.json with the shipped one (parsed JSON equality).

Usage:
  python -I check_author_package.py PATH/TO/Resonance_Reproducibility [--workdir DIR] [--hash-only]

Nothing is written inside the original package. Exit status 0 if all checks pass.
"""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("package", type=Path)
    ap.add_argument("--workdir", type=Path, default=None)
    ap.add_argument("--hash-only", action="store_true")
    args = ap.parse_args()
    src = args.package.resolve()

    expected = {}
    for line in (HERE / "AUTHOR_PACKAGE.sha256").read_text(encoding="utf-8").splitlines():
        digest, name = line.split(maxsplit=1)
        expected[name.lstrip("*")] = digest
    present = {p.relative_to(src).as_posix() for p in src.rglob("*") if p.is_file()}
    missing = sorted(set(expected) - present)
    changed = sorted(n for n in expected if n in present and sha256(src / n) != expected[n])
    extra = sorted(present - set(expected))
    print(json.dumps({"files_listed": len(expected), "missing": missing, "changed": changed, "extra": extra}, indent=1))
    if missing or changed:
        raise SystemExit("hash check failed")
    if args.hash_only:
        return

    if args.workdir is not None:
        args.workdir.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="author_package_", dir=args.workdir))
    shutil.copytree(src / "code", work / "code")
    shutil.copy2(src / "reproduce.py", work / "reproduce.py")
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env.update(PYTHONDONTWRITEBYTECODE="1", MPLCONFIGDIR=str(work / "mplconfig"))
    run = subprocess.run([sys.executable, "-I", str(work / "reproduce.py")], cwd=work, env=env,
                         capture_output=True, text=True)
    print(run.stdout)
    if run.returncode:
        print(run.stderr)
        raise SystemExit(f"reproduce.py failed with exit status {run.returncode}")
    comparison = {}
    for new in sorted((work / "data").glob("*.json")):
        old = src / "data" / new.name
        if old.exists():
            comparison[new.name] = json.loads(new.read_text()) == json.loads(old.read_text())
    print(json.dumps({"workdir": str(work), "json_equal": comparison}, indent=1))
    if not comparison or not all(comparison.values()):
        raise SystemExit("regenerated JSON differs from the shipped files")


if __name__ == "__main__":
    main()
