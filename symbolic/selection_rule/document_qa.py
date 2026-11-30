"""Structural checks for mathematical Markdown; repair intake escaping once."""
from pathlib import Path
import argparse, json

root = Path(__file__).resolve().parent
parser = argparse.ArgumentParser()
parser.add_argument("--repair-proof", action="store_true")
args = parser.parse_args()
if args.repair_proof:
    p = root / "PROOF.md"
    src = p.read_text(encoding="utf-8")
    stack, insert = [], []
    for i, ch in enumerate(src):
        if ch == "(":
            stack.append(i)
        elif ch == ")" and stack:
            j = stack.pop()
            if i and src[i-1] == "\\" and (not j or src[j-1] != "\\"):
                insert.append(j)
    for j in sorted(insert, reverse=True):
        src = src[:j] + "\\" + src[j:]
    p.write_text(src, encoding="utf-8")
    print(f"Repaired {len(insert)} inline opening delimiters.")

out = {}
for name in ["PROOF.md", "REPORT.md", "ZERO_MODES.md", "BEYOND.md"]:
    p = root/name
    if not p.exists():
        continue
    src = p.read_text(encoding="utf-8")
    out[name] = {"inline_open": src.count(r"\("), "inline_close": src.count(r"\)"),
                 "display_open": src.count(r"\["), "display_close": src.count(r"\]"),
                 "words_whitespace": len(src.split())}
    assert out[name]["inline_open"] == out[name]["inline_close"], (name, "inline delimiters")
    assert out[name]["display_open"] == out[name]["display_close"], (name, "display delimiters")
(root/"document_qa.json").write_text(json.dumps(out, indent=2),encoding="utf-8")
print(json.dumps(out, indent=2))
