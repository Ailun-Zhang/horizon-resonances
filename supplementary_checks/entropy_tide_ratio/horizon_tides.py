"""Evaluate the invariant horizon tide using four stored eigenmode displacements."""
import argparse
import csv
import json
import sys
from pathlib import Path

import mpmath as mp


HERE = Path(__file__).resolve().parent
sys.dont_write_bytecode = True


def archive(path):
    return json.loads(path.read_text(encoding="utf-8"), parse_float=mp.mpf)


def temperature_key(k):
    # Keys identify common nodes of the geometrically spaced source tables.
    return int(mp.nint(-1000000*mp.log10(k)))


def write_table(name, rows):
    with (HERE/name).open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        for row in rows:
            writer.writerow({k: mp.nstr(v, 18) if isinstance(v, mp.mpf) else v
                             for k, v in row.items()})


def metric_norm(geometry, phi, covector):
    # The Kähler metric has the same 2 x 2 block on axions and Kähler moduli.
    g11, g12, _, g22 = geometry.mp_metric(*phi[2:])[:4]
    det = g11*g22-g12**2
    return sum((g22*a*a-2*g12*a*b+g11*b*b)/det
               for a, b in (covector[:2], covector[2:]))


def measure(geometry, row, check_sections=False):
    k, ell = mp.mpf(row["k"]), mp.mpf(row["ell_h"])
    modes = mp.matrix(row["mode_h"])
    phi = geometry.mp_point + geometry.mp_frame*modes
    eta = mp.expm1(2*ell + 2*mp.atanh(k))
    theta = k/(mp.sqrt(1-k*k)*(1+eta))
    dv = [der/geometry.mp_Vstar for der in geometry.mp_vg(*phi)[1:]]
    grad2 = metric_norm(geometry, phi, dv)
    q_jacobian = (1-k)**2/mp.sqrt(1-k*k)
    q2_ricci = 2*q_jacobian**2*grad2/(4*k*mp.exp(2*ell))**2
    value = eta/(theta**2*q2_ricci)
    assert mp.almosteq(value, 8*eta*(1+eta)**4/grad2)
    result = dict(k=k, log_k=mp.log(k), eta=eta, grad_v_norm=mp.sqrt(grad2),
                  Q2_R_ll=q2_ricci, U=value)
    if "s_norm" in row:
        assert abs(eta/mp.mpf(row["s_norm"])-1) < mp.mpf("3e-14")
        assert abs(theta/mp.mpf(row["theta"])-1) < mp.mpf("3e-14")
    if check_sections:
        def v(*p):
            return geometry.potential_from_sections(p)/geometry.mp_Vstar
        derivatives = [mp.diff(v, tuple(phi), tuple(int(i==j) for j in range(4)))
                       for i in range(4)]
        result["sections_grad_rel"] = abs(mp.sqrt(metric_norm(geometry, phi, derivatives)/grad2)-1)
    return result


def measure_series(geometry, rows, generic):
    return {temperature_key(row["k"]): measure(geometry, row,
            check_sections=generic and temperature_key(row["k"]) in (12000000,18000000,24000000))
            for row in rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path,
                        default=next(p for p in HERE.parents if (p / "calabi_yau").is_dir() and (p / "finite_source").is_dir()))
    args = parser.parse_args()
    package = args.repo.resolve()/"calabi_yau"/"finite_temperature"
    sys.path.insert(0, str(package))
    from cy_geometry import Geometry, MODELS
    mp.mp.dps = 65
    folder = package/"data"
    all_rows, checks, summaries, headlines = [], [], [], []
    mp_checks = []
    for model in MODELS:
        geo = Geometry(model, dps=80)
        c = geo.mp_c[0]
        h = 2*(2*c+1)*mp.tan(mp.pi*c)/(mp.pi*c**2*(c+1)**2)
        for path in sorted(folder.glob(model+"_*_matched.json")):
            main = archive(path)
            source = main["source"]
            base = measure_series(geo, main["thermal"], source == "generic")
            for key, r in base.items():
                rel = r["U"]/h-1
                all_rows.append(dict(model=model, source=source, **{s:r[s] for s in
                                     ("k","log_k","eta","grad_v_norm","Q2_R_ll","U")},
                                     U_over_H_minus_1=rel))
            main_by_k = {temperature_key(row["k"]): row for row in main["thermal"]}
            variants = {}
            for suffix in ("matched_fine", "main"):
                alt = folder/(model+"_"+source+"_"+suffix+".json")
                if alt.exists():
                    m = archive(alt)
                    common = [row for row in m["thermal"] if temperature_key(row["k"]) in base]
                    variants[suffix] = measure_series(geo, common, False)
                    for key, r in variants[suffix].items():
                        a = base[key]
                        assert abs(r["k"]/a["k"]-1) < mp.mpf("1e-12")
                        checks.append(dict(model=model, source=source, variant=suffix, k=a["k"],
                                           rel_eta=abs(r["eta"]/a["eta"]-1),
                                           rel_grad=abs(r["grad_v_norm"]/a["grad_v_norm"]-1),
                                           abs_U=abs(r["U"]-a["U"])))
            for label in ("mp_direct", "mp_cold64"):
                for mr in archive(folder/(model+"_"+label+".json")):
                    if mr["source"] != source:
                        continue
                    key = temperature_key(mp.mpf(mr["k"]))
                    a, raw = base[key], main_by_k[key]
                    mp_checks.append(dict(model=model, source=source, k=a["k"],
                                    dps=mr["dps"], eta_relative=abs(mp.mpf(mr["s_norm"])/a["eta"]-1),
                                    slow_mode_relative=abs(mp.mpf(mr["mode_h"])/raw["mode_h"][0]-1)))
            cold = base[max(base)]
            summaries.append(dict(model=model, source=source, N=len(base), k_min=cold["k"],
                             c=c, H=h, U_cold=cold["U"], U_cold_over_H_minus_1=cold["U"]/h-1,
                             RN_linear_to_excess=2*cold["k"]/cold["eta"]))
            if source == "generic":
                for decade in (12,18,24):
                    key = decade*1000000
                    a, b = base[key], variants["matched_fine"][key]
                    headlines.append(dict(model=model, c=c, H=h, decade=decade,
                                     U=a["U"], U_fine=b["U"], U_over_H_minus_1=a["U"]/h-1,
                                     abs_U_mesh=abs(a["U"]-b["U"]),
                                     rel_eta_mesh=abs(b["eta"]/a["eta"]-1),
                                     rel_gradient_mesh=abs(b["grad_v_norm"]/a["grad_v_norm"]-1),
                                     rel_periods_gradient=a["sections_grad_rel"]))
    write_table("all_temperatures.csv", all_rows)
    write_table("source_limits.csv", summaries)
    write_table("generic.csv", headlines)
    write_table("grid_checks.csv", checks)
    write_table("high_precision_checks.csv", mp_checks)
    print(f"{len(all_rows)} archived points in {len(summaries)} nonzero source series")
    for r in headlines:
        print(r["model"], r["decade"], mp.nstr(r["H"],14), mp.nstr(r["U"],14),
              mp.nstr(r["abs_U_mesh"],3))


if __name__ == "__main__":
    main()
