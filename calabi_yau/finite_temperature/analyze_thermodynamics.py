"""Separate entropy/free-energy fits, first-law residuals, and QA summaries."""

import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import csv
import json

import numpy as np
from scipy.optimize import minimize_scalar

from run_bulk import ROOT, write_json


# Fit limits are nominal log10(k). The fitted variable is always physical theta.
# S and F/theta use these same exponents after removing their RN baselines.
VARIANTS = {
    "central": (-16, -6, 5, (1., 2.), ("next",)),
    "reduced": (-15, -7, 4, (1.,), ("next",)),
    "cold": (-17, -8, 5, (1.,), ("next",)),
    "ultracold": (-18, -11, 4, (1.,), ("next",)),
    "medium": (-14, -5, 5, (1., 2.), ("next",)),
    "mixed": (-15, -6, 6, (1., 2.), ("cross", "next")),
    "wide": (-15, -4, 6, (1., 2.), ("cross", "next", "cubic")),
    "warm_stress": (-12, -3, 7, (1., 2., 3.), ("cross", "next", "cubic")),
    "omit_next_stress": (-12, -6, 5, (1., 2.), ()),
}


def rn_reference(theta):
    k = theta.copy()
    for _ in range(8):
        k = theta*(1+k)**2/np.sqrt(1-k*k)
    a = 2*k/(1-k)
    f = k*k/(np.sqrt(1-k*k)*(1+np.sqrt(1-k*k)))-theta*a/2
    return a, f


def powers(c, c2, n, analytic, mixed):
    m = {"cross": c+c2, "next": 2*c2, "cubic": 2*c+c2}
    raw = sorted([j*c for j in range(3, n+1)]+list(analytic)+[m[k] for k in mixed])
    return [p for i, p in enumerate(raw) if i == 0 or abs(p-raw[i-1]) > 1e-11]


def weighted_fit(theta, y, c, nuisance, free=False):
    x = np.log(theta)
    target = y*np.exp(-2*c*x)
    def linear(p):
        pp = np.r_[p, nuisance]
        d = np.exp(x[:, None]*(pp-2*c))
        scale = np.linalg.norm(d, axis=0)
        ds = d/scale
        amp, _, _, singular = np.linalg.lstsq(ds, target, rcond=1e-12)
        res = ds@amp-target
        return amp/scale, singular[0]/singular[-1], res
    p = 2*c
    if free:
        def loss(value):
            return np.linalg.norm(linear(value)[2])
        bounds = (max(.03, p-.25), min(p+.2, nuisance[0]-.018))
        opt = minimize_scalar(loss, bounds=bounds, method="bounded",
                              options={"xatol": 5e-13})
        p = float(opt.x)
    amp, cond, res = linear(p)
    return dict(coef=float(amp[0]), power=float(p), nuisance_coefficients=amp[1:].tolist(),
                condition_number=float(cond), rms_scaled_residual=float(np.sqrt(np.mean(res**2))),
                max_scaled_residual=float(np.max(abs(res))))


def derivative_log(theta, values, shift, stencil):
    """Centered derivative in log temperature after factoring theta**shift."""
    x = np.log(theta)
    y = values*np.exp(-shift*x)
    half = stencil//2
    centers = range(half, len(x)-half)
    dy = []
    for i in centers:
        sl = slice(i-half, i+half+1)
        xloc = x[sl]-x[i]
        mindist = np.min(abs(xloc[np.nonzero(xloc)]))
        d = np.polynomial.polynomial.polyfit(xloc/mindist, y[sl], stencil-1)
        dy.append((d[1]/mindist+shift*y[i])*np.exp(shift*x[i]))
    return np.asarray(list(centers)), np.array(dy)


def fit_run(data):
    c, c2 = data["c"][:2]
    rows = [r for r in data["thermal"] if not r["cold_probe"]]
    theta = np.array([r["theta"] for r in rows])
    ks = np.array([r["k"] for r in rows])
    s = np.array([r["s_norm"] for r in rows])
    f = np.array([r["f_sub"] for r in rows])
    mass = np.array([r["delta_mass"] for r in rows])
    srn, frn = rn_reference(theta)
    ys = {"S": s-srn, "F": (f-frn)/theta}
    pred = dict(S=data["C_Snorm_pred"], F=data["C_FoverQ_pred"])
    out = {}
    for name, (cold, warm, order, analytic, mixed) in VARIANTS.items():
        mask = (np.log10(ks) >= cold-1e-8) & (np.log10(ks) <= warm+1e-8)
        nuisance = powers(c, c2, order, analytic, mixed)
        out[name] = dict(k_limits=[cold, warm], points=int(mask.sum()), powers=nuisance)
        for label, y in ys.items():
            for free in (False, True):
                r = weighted_fit(theta[mask], y[mask], c, nuisance, free)
                r["ratio"] = r["coef"]/pred[label]
                r["rms_relative_to_pred"] = r["rms_scaled_residual"]/abs(pred[label])
                if label == "F":
                    r["observable_power"] = 1+r["power"]
                out[name][label+("_free" if free else "")] = r
    first_law = {}
    for stencil in (9, 11, 13, 15):
        ix, df = derivative_log(theta, f, 1.55, stencil)
        _, dm = derivative_log(theta, mass, 1.55, stencil)
        _, ds = derivative_log(theta, s, .6, stencil)
        rf = 1+2*df/(theta[ix]*s[ix])
        rm = 2*dm/(theta[ix]*ds)-1
        first_law[str(stencil)] = {"theta": theta[ix].tolist(),
                                   "F_rel": rf.tolist(), "M_rel": rm.tolist(),
                                   "max_abs_F_rel": float(np.max(abs(rf))),
                                   "max_abs_M_rel": float(np.max(abs(rm)))}
    envelope = {}
    for name in ("S", "F", "S_free", "F_free"):
        all_fits = [out[v][name] for v in VARIANTS if not v.endswith("_stress")]
        envelope[name] = {key: [min(r[key] for r in all_fits),
                                max(r[key] for r in all_fits)]
                          for key in ("ratio", "power", "coef")}
    return dict(model=data["model"], source=data["source"], Q=data["Q"], c=c,
                A=data["ext"]["A"], xi_c=data["xi_tangent_modes"][0],
                ext=data["ext"], variants=out, first_law=first_law, envelope=envelope)


def compare(main, fine):
    a = main["thermal"]
    b = fine["thermal"]
    if not np.array_equal([u["k"] for u in a], [v["k"] for v in b]):
        raise ValueError("Resolution comparisons need the same k values")
    records = [dict(k=u["k"], theta=u["theta"],
                    s_rel=bv["s_norm"]/u["s_norm"]-1, f_rel=bv["f_sub"]/u["f_sub"]-1,
                    h_rel=bv["horizon_ratio"]/u["horizon_ratio"]-1)
               for u, bv in zip(a, b)]
    return dict(A_rel=fine["ext"]["A"]/main["ext"]["A"]-1, records=records)


def overlap(main, independent):
    out = []
    for v in independent:
        u = min(main, key=lambda r: abs(np.log(r["k"]/float(v["k"]))))
        if abs(np.log(u["k"]/float(v["k"]))) > 1e-10:
            continue
        row = {key: v[key] for key in ("k", "theta")}
        row.update({key+"_rel": u[key]/float(v[key])-1
                    for key in ("s_norm", "f_sub", "delta_mass")})
        row.update(theta=float(v["theta"]))
        out.append(row)
    return out


def qa_summary(primary, fits, resolution, mp_comparisons, rn_path):
    rows = [r for d in primary.values() for r in d["thermal"]]
    for d in primary.values():
        t = np.array([r["theta"] for r in d["thermal"]])
        if np.any(t <= 0) or np.any(np.diff(t) >= 0):
            raise ValueError("Physical temperatures must be positive and strictly decreasing")
    for r in rows:
        if min(r["s_norm"], r["delta_mass"], r["min_y"], r["min_metric_eigenvalue"]) <= 0:
            raise ValueError("Nonpositive physical or target-space observable")
        if r["f_sub"] >= 0:
            raise ValueError("The subtracted free energy should decrease on this branch")
    out = dict(primary_sources=len(primary), primary_points=len(rows),
               cold_probes=sum(r["cold_probe"] for r in rows),
               theta_min=min(r["theta"] for r in rows), theta_max=max(r["theta"] for r in rows),
               max_abs_theta_over_k_minus_one=max(abs(r["theta"]/r["k"]-1) for r in rows),
               max_constraint=max(r["max_constraint"] for r in rows),
               max_focusing=max(r["max_focusing"] for r in rows),
               max_field_defect=max(r["max_field_defect"] for r in rows),
               min_metric_eigenvalue=min(r["min_metric_eigenvalue"] for r in rows))
    out["fit"] = {
        label: dict(max_central_prediction_rel=max(abs(fits[k]["variants"]["central"][label]["ratio"]-1)
                                                    for k in primary),
                    max_envelope_prediction_rel=max(abs(v-1) for k in primary
                                                    for v in fits[k]["envelope"][label]["ratio"]),
                    max_central_free_power_error=max(abs(fits[k]["variants"]["central"]
                                                        [label+"_free"]["power"]-2*fits[k]["c"])
                                                     for k in primary))
        for label in ("S", "F")
    }
    out["first_law"] = {str(n): {tag: max(fits[k]["first_law"][str(n)][tag] for k in primary)
                                for tag in ("max_abs_F_rel", "max_abs_M_rel")}
                        for n in (9, 11, 13, 15)}
    fine = [d for name, d in resolution.items() if name.endswith("_matched")]
    if fine:
        out["resolution"] = dict(max_amplitude_rel=max(abs(d["A_rel"]) for d in fine))
        out["resolution"].update({key: max(abs(b[key]) for d in fine for b in d["records"])
                                 for key in ("s_rel", "f_rel", "h_rel")})
    if mp_comparisons:
        out["mp_comparisons"] = {
            str(n): {key: max(abs(v["matched"][key]) for v in mp_comparisons.values() if v["dps"] == n)
                     for key in ("s_norm_rel", "f_sub_rel", "delta_mass_rel")}
            for n in sorted({v["dps"] for v in mp_comparisons.values()})
        }
    if rn_path.is_file():
        rn = json.loads(rn_path.read_text(encoding="utf-8"))["thermal"]
        srn, frn = rn_reference(np.array([r["theta"] for r in rn]))
        out["RN"] = dict(max_s_rel=float(np.max(abs([r["s_norm"] for r in rn]/srn-1))),
                         max_f_rel=float(np.max(abs([r["f_sub"] for r in rn]/frn-1))))
    return out


def main():
    data = ROOT/"data"
    runs = {}
    for suffix in ("main", "fine", "matched", "matched_fine"):
        for p in sorted(data.glob(f"*-U_*_{suffix}.json")):
            if suffix == "fine" and p.stem.endswith("_matched_fine"):
                continue
            d = json.loads(p.read_text(encoding="utf-8"))
            if d["source"] != "RN":
                runs[p.stem] = d
    fits = {name: fit_run(d) for name, d in runs.items()}
    resolution, bulk_vs_matched = {}, {}
    for tag, d in runs.items():
        if tag.endswith(("_main", "_matched")) and tag.rsplit("_", 1)[0]+"_fine" in runs:
            if tag.endswith("_main"):
                resolution[tag[:-5]] = compare(d, runs[tag[:-5]+"_fine"])
        if tag.endswith("_matched") and tag+"_fine" in runs:
            resolution[tag] = compare(d, runs[tag+"_fine"])
        if tag.endswith("_matched") and tag[:-8]+"_main" in runs:
            bulk_vs_matched[tag] = overlap(d["thermal"], runs[tag[:-8]+"_main"]["thermal"])
    mp_comparisons = {}
    for p in sorted(data.glob("*_mp_*.json")):
        model = p.stem.split("_")[0]
        for j, row in enumerate(json.loads(p.read_text(encoding="utf-8"))):
            tag = f"{model}_{row['source']}_matched"
            if tag in runs:
                found = overlap(runs[tag]["thermal"], [row])
                if found:
                    mp_comparisons[f"{p.stem}_{j}"] = dict(row, model=model, matched=found[0])
    write_json(data/"fits.json", fits)
    write_json(data/"resolution.json", resolution)
    write_json(data/"bulk_vs_matched.json", bulk_vs_matched)
    write_json(data/"precision_comparison.json", mp_comparisons)
    primary = {k: d for k, d in runs.items() if k.endswith("_matched")}
    if primary:
        write_json(data/"qa_summary.json", qa_summary(primary, fits, resolution, mp_comparisons,
                                                      data/"18-U_RN_main.json"))
    records = []
    for name, d in fits.items():
        cent = d["variants"]["central"]
        s, f, sf, ff = [cent[tag] for tag in ("S", "F", "S_free", "F_free")]
        q = d["Q"]
        aw = d["A"]/d["xi_c"]
        row = dict(run=name, c=d["c"], A=d["A"], xi_c=d["xi_c"], A_over_xi=aw,
                   C_S=s["coef"]*np.pi*q*q, C_F=f["coef"]*q, ratio_S=s["ratio"], ratio_F=f["ratio"],
                   ratio_S_to_linear=s["ratio"]*aw*aw, ratio_F_to_linear=f["ratio"]*aw*aw,
                   p_S_free=sf["power"], p_F_free=ff["observable_power"],
                   S_envelope_min=d["envelope"]["S"]["ratio"][0],
                   S_envelope_max=d["envelope"]["S"]["ratio"][1],
                   F_envelope_min=d["envelope"]["F"]["ratio"][0],
                   F_envelope_max=d["envelope"]["F"]["ratio"][1],
                   law_F_max=d["first_law"]["11"]["max_abs_F_rel"],
                   law_M_max=d["first_law"]["11"]["max_abs_M_rel"],
                   C_ratio_law=-2*(1+2*d["c"])*f["coef"]/s["coef"]-1)
        records.append(row)
        print(name, f"A/xi={aw:.7f} S={s['ratio']:.9f} F={f['ratio']:.9f}",
              "free powers", f"{sf['power']:.9f}", f"{ff['observable_power']:.9f}",
              "S envelope", d["envelope"]["S"]["ratio"],
              "F envelope", d["envelope"]["F"]["ratio"], flush=True)
    if records:
        with (data/"fit_summary.csv").open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=records[0].keys())
            writer.writeheader()
            writer.writerows(records)


if __name__ == "__main__":
    main()
