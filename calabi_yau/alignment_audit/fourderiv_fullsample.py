"""Four-derivative size c2.y/(6Q^2) across the 73 strict unaligned minima.

For each minimum of attractors_large_volume.csv (dilation L_lv) compute r = c2.y/(6Q^2); under a further
classical dilation r scales as L^-2, and under a uniform charge rescaling N as N^-2. Report r at the
dilations used in the alpha' full-sample continuation (smallest L with classical D >= 100 and >= 1000),
compare with h_min = c_min(c_min+1), and give the uniform rescaling N needed for r <= h_min/10.
"""
import csv, json, math
from pathlib import Path

HERE = Path(__file__).resolve().parent
CY = HERE.parent
C2 = {"bicubic": (36.0, 36.0), "degree18": (102.0, 36.0)}

rows = [r for r in csv.DictReader(open(CY / "survey" / "data" / "attractors_large_volume.csv", encoding="utf-8"))
        if r["cone"] == "True" and r["branch"] == "unaligned" and r["minimum"] == "strict"]
members = list(csv.DictReader(open(CY / "alpha_full_sample" / "member_results.csv", encoding="utf-8")))


def base_charges(ch, L):
    q0, q1, q2, p0, p1, p2 = ch
    return (q0 / L**3, q1 / L**2, q2 / L**2, p0, p1 / L, p2 / L)


out = []
for r in rows:
    L = int(r["L"])
    ch = [int(x) for x in r["charges"].split(";")]
    pt = [float(x) for x in r["point"].split(";")]
    y = pt[2:4]
    Q2 = float(r["Q2"])
    c = [float(x) for x in r["c"].split(";")]
    cmin = min(c)
    hmin = cmin * (cmin + 1)
    c2 = C2[r["model"]]
    r_lv = (c2[0] * y[0] + c2[1] * y[1]) / (6 * Q2)
    r0 = r_lv * L**2                      # value at L = 1 (base charges)
    b = base_charges(ch, L)
    rec = {"model": r["model"], "charge_index": r["charge_index"], "L_lv": L, "cmin": cmin, "r0": r0}
    for thr in ("100", "1000"):
        m = [x for x in members if x["model"] == r["model"] and x["threshold"] == thr
             and all(abs(u - v) < 1e-9 for u, v in zip(base_charges([int(t) for t in x["charges"].split(";")], int(x["L"])), b))]
        if len(m) != 1:
            rec[f"r_{thr}"] = None
            continue
        Lm = int(m[0]["L"])
        rr = r0 / Lm**2
        rec[f"L_{thr}"] = Lm
        rec[f"r_{thr}"] = rr
        rec[f"N_{thr}"] = max(1.0, math.sqrt(10 * rr / hmin))   # uniform rescaling for r <= h_min/10
    out.append(rec)

ok = [o for o in out if o.get("r_100") is not None and o.get("r_1000") is not None]
print("matched", len(ok), "of", len(out))
for thr in ("100", "1000"):
    rs = sorted(o[f"r_{thr}"] for o in ok)
    print(f"D>={thr}: c2.y/(6Q^2) min {rs[0]:.2e} median {rs[len(rs)//2]:.2e} max {rs[-1]:.2e}")
    small = [o for o in ok if o[f"r_{thr}"] > o["cmin"] * (o["cmin"] + 1) / 10]
    print(f"  members with r > h_min/10: {len(small)}; their c_min: {sorted(round(o['cmin'], 5) for o in small)}")
    Ns = sorted(o[f"N_{thr}"] for o in ok)
    print(f"  uniform rescaling N for r <= h_min/10: median {Ns[len(Ns)//2]:.3f}, max {Ns[-1]:.4f}")
json.dump(out, open(HERE / "fourderiv_fullsample.json", "w", encoding="utf-8"), indent=1)
