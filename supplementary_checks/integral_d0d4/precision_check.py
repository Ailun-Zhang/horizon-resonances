"""High-precision direct, separately solved thermal and extremal exteriors."""
import sys
from pathlib import Path
from time import perf_counter

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from verify_n1 import CHARGES, DECADES, build_geometry, coefficients, legendre_coefficients, local_horizon, save_json

import mpmath as mp
import numpy as np
from cy_precision import PrecisionProblem
from cy_solver import RadialProblem


def subdivide(breakpoints, max_spacing):
    nodes = []
    for a, b in zip(breakpoints[:-1], breakpoints[1:]):
        nelem = int(mp.ceil((b-a)/max_spacing))
        nodes.extend(a+(b-a)*j/nelem for j in range(nelem))
    return nodes + [breakpoints[-1]]


def accurate_profile(model, source, k, knots, degree, initial=None):
    problem = RadialProblem(model, source, float(k), order=degree,
                            bounds=np.array(knots, dtype=float), coordinate="logu")
    double = problem.solve(initial)
    precise = PrecisionProblem(model, knots, double, problem, k)
    precise.source[1] = mp.sign(model.mp_frame[0,0])*mp.mpf("0.07")
    slope, horizon, defect = precise.refine()
    if defect > mp.mpf("1e-34"):
        raise RuntimeError("Multiprecision profile residual exceeded 1e-34: "+str(defect))
    return double, precise, slope, horizon, defect


def throat_fit(profile, knots, window, c):
    abscissae, projections = [], []
    for index, (lo, hi) in enumerate(zip(knots[:-1], knots[1:])):
        for j, cheb in enumerate(profile.nodes[:-1]):
            ell, scalar, *_ = profile.y[index*profile.n+j]
            x = lo + (1+cheb)*(hi-lo)/2
            if window[0] < x < window[1]:
                zc = mp.exp(c*(x-ell))
                abscissae.append(zc)
                projections.append(scalar/zc)
    mg = max(abscissae)
    design = mp.matrix([[(t/mg)**j for j in range(4)] for t in abscissae])
    fit, _ = mp.qr_solve(design, mp.matrix(projections))
    return abs(fit[0])


def as_text(v):
    return mp.nstr(v, 29)


def run():
    start = perf_counter()
    mp.mp.dps = 48
    model, source = build_geometry()
    degree, width, cutoff = 15, mp.mpf("1.09"), mp.mpf("-112")
    ks = [mp.power(10,-d) for d in DECADES]
    logks = [mp.log(k) for k in ks]
    bounds = subdivide([cutoff, *reversed(logks), mp.mpf(0)], width)
    ext, precise, slope0, _, er = accurate_profile(model, source, 0, bounds, degree)
    print("Exact-source extremal BVP defect", as_text(er), flush=True)
    windows = [[-74,-56], [-67,-48], [-82,-64]]
    amps = [throat_fit(precise, bounds, w, model.mp_c[0]) for w in windows]
    constants = coefficients(model.mp_c[0], amps[0], mp.sqrt(model.mp_Vstar))
    _, s_mp, _ = legendre_coefficients(model.mp_c[0], amps[0])
    data = dict(entropy_coefficient=as_text(s_mp), charges=CHARGES, decimal_digits=mp.mp.dps, degree=degree, max_logu_element_width=str(width),
                logu_cutoff=str(cutoff), extremal_nodes=len(precise.y), amplitude_windows=windows,
                amplitudes=list(map(as_text,amps)), limits=constants, extremal_defect=as_text(er), thermal=[])
    for k, logk in zip(ks, logks):
        edges = bounds[bounds.index(logk):]
        _, pr, slope, horizon, defect = accurate_profile(model, source, k, edges, degree, ext)
        local = local_horizon(model, k, horizon)
        root = mp.sqrt(1-k**2)
        mass_difference = (1/root-root*slope) - (1-slope0)
        ex = local["excess"]
        temp = local["theta"]
        f = mass_difference - temp*ex/2
        c = model.mp_c[0]
        denom = s_mp*temp**(2*c)
        point = dict(k=as_text(k), log_k=as_text(logk), log_theta=as_text(mp.log(temp)),
                     entropy_excess=as_text(ex), norm_dphi_du=as_text(local["grad_norm"]),
                     dphi_du=list(map(as_text,local["dphi_du"])), Q2_Rll=as_text(local["Q2_Rll"]),
                     U=as_text(local["U"]), E_S=as_text(ex/denom),
                     E_F=as_text(-2*(1+2*c)*f/(temp*denom)), F_excess_over_Q=as_text(f),
                     delta_mass_over_Q=as_text(mass_difference), defect=as_text(defect), nodes=len(pr.y))
        data["thermal"].append(point)
        print("k", as_text(k), "entropy", point["entropy_excess"], "F", point["F_excess_over_Q"], flush=True)
    data["runtime_s"] = perf_counter() - start
    save_json(HERE/"precision.json", data)
    print("seconds", data["runtime_s"], flush=True)


if __name__ == "__main__":
    run()
