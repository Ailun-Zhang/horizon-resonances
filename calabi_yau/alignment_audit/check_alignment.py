"""Check the alignment condition f_a = zeta L_a on every certified survey point labelled by spectrum.

Alignment is equivalent to d_aW being proportional to L_a = D_a(y)/(2D(y)), because
f_a = e^{K/2}(d_aW + i L_a W). With W = q0 + q_a t^a + p^a D_a(t) - p^0 D(t),
  d_aW = q_a + p^b d_abc t^c - p^0 D_a(t),   D_a(t) = (1/2) d_abc t^b t^c.
The 2x2 test is |d_1W L_2 - d_2W L_1| / (|dW| |L|).
Usage: python -I check_alignment.py   (reads ../survey/data/*_certified.json)
"""
import json
from pathlib import Path

import mpmath as mp

mp.mp.dps = 70
HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "survey" / "data"
MODELS = {"bicubic": (0, 3, 3, 0), "degree18": (9, 3, 1, 0), "degree8": (8, 4, 0, 0), "degree12": (4, 2, 0, 0)}


def tensor(a, b, c, d):
    T = {}
    for i in range(2):
        for j in range(2):
            for k in range(2):
                n2 = [i, j, k].count(1)
                T[i, j, k] = (a, b, c, d)[n2]
    return T


def alignment_defect(model, point, charges):
    T = tensor(*MODELS[model])
    x1, x2, y1, y2 = [mp.mpf(v) for v in point]
    q0, q1, q2, p0, p1, p2 = [mp.mpf(v) for v in charges]
    t = [mp.mpc(x1, y1), mp.mpc(x2, y2)]
    y = [y1, y2]
    p = [p1, p2]
    q = [q1, q2]
    Dy = sum(T[i, j, k] * y[i] * y[j] * y[k] for i in range(2) for j in range(2) for k in range(2)) / 6
    Day = [sum(T[a, j, k] * y[j] * y[k] for j in range(2) for k in range(2)) / 2 for a in range(2)]
    Dat = [sum(T[a, j, k] * t[j] * t[k] for j in range(2) for k in range(2)) / 2 for a in range(2)]
    L = [Day[a] / (2 * Dy) for a in range(2)]
    dW = [q[a] + sum(p[b] * T[a, b, c] * t[c] for b in range(2) for c in range(2)) - p0 * Dat[a] for a in range(2)]
    num = abs(dW[0] * L[1] - dW[1] * L[0])
    den = mp.sqrt(abs(dW[0]) ** 2 + abs(dW[1]) ** 2) * mp.sqrt(L[0] ** 2 + L[1] ** 2)
    return num / den


summary = {}
for model in MODELS:
    path = DATA / f"{model}_certified.json"
    if not path.exists():
        continue
    recs = json.loads(path.read_text(encoding="utf-8"))["accepted"]
    rows = []
    for r in recs:
        h = [mp.mpf(v) for v in r["h"]]
        zr = mp.mpf(r["Z2_over_V"])
        if abs(zr - 1) < mp.mpf("1e-20") or zr < mp.mpf("1e-30"):
            continue  # BPS or Z = 0
        spectrum_label = max(abs(h[i] - [0, 2, 2, 6][i]) for i in range(4)) < mp.mpf("1e-20")
        defect = alignment_defect(model, r["point"], r["charges"])
        rows.append(dict(spectrum_0226=bool(spectrum_label), defect=mp.nstr(defect, 5),
                         aligned=bool(defect < mp.mpf("1e-40")), minimum=r.get("minimum")))
    by = {}
    for row in rows:
        key = ("spectrum{0,2,2,6}" if row["spectrum_0226"] else "other spectrum") + ("/aligned" if row["aligned"] else "/not aligned")
        by[key] = by.get(key, 0) + 1
    summary[model] = by
    print(model, by, flush=True)
(HERE / "alignment_audit.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
