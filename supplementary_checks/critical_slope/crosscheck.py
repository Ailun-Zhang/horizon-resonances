"""Optional independent comparator using the log-area solver of ../marginal_heat/exterior.py."""
import csv
import sys
from pathlib import Path
from math import log

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "marginal_heat"))
from exterior import BoundaryProblem, Potential

thermal = list(csv.DictReader((HERE/"thermal.csv").open(encoding="utf-8")))
rows = []
previous = None
for solution in (item for item in thermal if item["grid"] == "fine"):
    decade = int(solution["decade"])
    test = BoundaryProblem(decade*log(10.), Potential(2,.75,.07),
                           order=12, width_cap=1.5, growth=1.35).solve()
    row = dict(decade=decade, cheb_entropy=test["relative_entropy"],
               cheb_fx_h=test["fx_h"], cheb_U=test["U"])
    for key in ("relative_entropy","fx_h","U"):
        row[f"relative_difference_{key}"] = test[key]/float(solution[key])-1
    row["cheb_slope"] = ""
    if previous is not None:
        row["cheb_slope"] = ((test["U"] - previous["U"]) /
                             (previous["log_theta"]-test["log_theta"]))
    rows.append(row)
    previous = test
with (HERE / "crosscheck.csv").open("w", encoding="utf-8", newline="") as out:
    writer = csv.DictWriter(out, fieldnames=rows[0].keys())
    writer.writeheader()
    writer.writerows(rows)
for key in ("relative_entropy","fx_h","U"):
    print(f"Largest relative difference in {key}: "
          f"{max(abs(r[f'relative_difference_{key}']) for r in rows):.3e}")

