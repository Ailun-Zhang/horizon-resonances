"""Extend the six source series with >1% cold-end discrepancies on the archived grid."""
import argparse
import os
import sys
from pathlib import Path

# Avoid oversubscribing the small dense operations inside the collocation Jacobian.
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import mpmath as mp
import numpy as np
from horizon_tides import archive, measure, write_table


CASES = {"B-U":["eps2.5e-05", "eps0.00025", "eps0.0025", "eps0.005"],
         "18-U":["eps2.5e-05", "eps0.00025"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path,
                        default=next(p for p in HERE.parents if (p / "calabi_yau").is_dir() and (p / "finite_source").is_dir()))
    args = parser.parse_args()
    package = args.repo.resolve()/"calabi_yau"/"finite_temperature"
    sys.path.insert(0, str(package))
    from cy_geometry import Geometry
    from cy_solver import RadialProblem
    mp.mp.dps = 65
    rows = []
    for model, members in CASES.items():
        geo = Geometry(model, dps=80)
        c = geo.mp_c[0]
        h = 2*(2*c+1)*mp.tan(mp.pi*c)/(mp.pi*c**2*(1+c)**2)
        for source in members:
            data = archive(package/"data"/(model+"_"+source+"_matched.json"))
            boundary = np.array(data["xi_affine_modes"], dtype=float)
            for decay in (30,38):
                k = 10.**(-decay)
                results = []
                for order, width in ((16,1.25), (22,0.8)):
                    flow = RadialProblem(geo, boundary, k, coordinate="logu",
                                         order=order, width=width).solve()
                    ell, *modes = flow.values[0]
                    horizon = dict(k=str(k), ell_h=str(ell), mode_h=[str(x) for x in modes])
                    results.append(measure(geo, horizon))
                coarse, fine = results
                rows.append(dict(model=model, source=source, k=fine["k"], log_k=fine["log_k"],
                                 eta=fine["eta"], grad_v_norm=fine["grad_v_norm"],
                                 Q2_R_ll=fine["Q2_R_ll"], U=fine["U"], H=h,
                                 U_over_H_minus_1=fine["U"]/h-1,
                                 abs_U_mesh=abs(fine["U"]-coarse["U"]),
                                 rel_eta_mesh=abs(fine["eta"]/coarse["eta"]-1),
                                 rel_grad_mesh=abs(fine["grad_v_norm"]/coarse["grad_v_norm"]-1)))
            print(model, source, mp.nstr(rows[-2]["U"],13), mp.nstr(rows[-1]["U"],13), flush=True)
    write_table("weak_continuation.csv", rows)


if __name__ == "__main__":
    main()
