"""Write or check MANIFEST.sha256: the SHA-256 of every file of this package (paths relative to this folder).

Usage:
  python -I make_manifest.py           write MANIFEST.sha256 (format of `sha256sum`: "<hash>  <path>")
  python -I make_manifest.py --check   verify the files against MANIFEST.sha256 and report missing or extra files

The manifest excludes only itself, Git metadata (.git/) and Python bytecode caches (__pycache__/, *.pyc) that
running scripts may create.
Equivalent check with coreutils, from this folder:  sha256sum -c MANIFEST.sha256
"""
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MANIFEST = ROOT / "MANIFEST.sha256"


def files():
    for p in sorted(ROOT.rglob("*"), key=lambda q: q.relative_to(ROOT).as_posix()):
        rel = p.relative_to(ROOT).as_posix()
        if (not p.is_file() or p == MANIFEST or "__pycache__" in p.parts or p.suffix == ".pyc"
                or ".git" in p.relative_to(ROOT).parts):
            continue
        yield rel, p


def digest(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    if "--check" in sys.argv:
        listed = {}
        for line in MANIFEST.read_text(encoding="utf-8").splitlines():
            h, rel = line.split("  ", 1)
            listed[rel] = h
        present = dict(files())
        bad = [r for r, h in listed.items() if r in present and digest(present[r]) != h]
        missing = sorted(set(listed) - set(present))
        extra = sorted(set(present) - set(listed))
        print(f"{len(listed)} listed, {len(bad)} changed, {len(missing)} missing, {len(extra)} extra")
        for label, items in (("changed", bad), ("missing", missing), ("extra", extra)):
            for r in items:
                print(f"  {label}: {r}")
        sys.exit(0 if not (bad or missing or extra) else 1)
    lines = [f"{digest(p)}  {rel}" for rel, p in files()]
    MANIFEST.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    print(f"wrote {MANIFEST.name}: {len(lines)} files")


if __name__ == "__main__":
    main()
