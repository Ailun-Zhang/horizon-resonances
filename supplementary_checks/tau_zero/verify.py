"""Stationary points of the bicubic D0-D4 potential in manuscript Appendix D.6."""
import csv
import json
from pathlib import Path
from time import perf_counter

import mpmath as mm
import sympy as sp


mp = mm.mp
OUT = Path(__file__).resolve().parent
SHAPES = ("0.99", "0.999", "0.9999", "0.99999", "0.999999")


def make_geometry():
    x1, x2, y1, y2, r, charge = sp.symbols("x1 x2 y1 y2 r q0", real=True)
    x, y = sp.Matrix([x1, x2]), sp.Matrix([y1, y2])
    p = sp.Matrix([1, -r])
    vol = 3 * y1 * y2 * (y1 + y2) / 2
    volume_hess = sp.hessian(vol, y)
    grad_vol = sp.Matrix([vol.diff(v) for v in y])
    magnetic = volume_hess.diff(y1) - r * volume_hess.diff(y2)
    xmag = (p.dot(grad_vol))**2 - vol * p.dot(volume_hess * p)
    g = -sp.hessian(sp.log(vol), y).applyfunc(sp.factor) / 4
    inv = (2 * y * y.T - 4 * vol * volume_hess.inv()).applyfunc(sp.factor)
    qhat = magnetic * x
    pot = ((charge + x.dot(qhat) / 2)**2 + xmag + qhat.dot(inv*qhat) / 4) / (2*vol)
    fields = (x1, x2, y1, y2)
    variables = (*fields, r, charge)
    symbolic_grad = sp.Matrix([pot.diff(v) for v in fields])
    hess = symbolic_grad.jacobian(fields)
    angular = sp.factor((3*vol*xmag.diff(y2) - 4*vol.diff(y2)*xmag).subs(y1, 1))
    # The aligned angular root is r=-t. The other factor is linear in r.
    unaligned = sp.cancel(angular / (r+y2))
    charge_ratio = sp.cancel(-unaligned.subs(r,0)/unaligned.diff(r))
    compile_mp = lambda args, expr: sp.lambdify(args, expr, "mpmath", cse=True)
    return (
        compile_mp(y2, charge_ratio),
        compile_mp((y2, r), xmag.subs(y1, 1)),
        compile_mp((y1, y2), g),
        compile_mp(variables, pot),
        compile_mp(variables, symbolic_grad),
        compile_mp(variables, hess),
    )


def generalized_hessian(hess, weight):
    """Eigenvalues and weight-orthonormal column eigenvectors, in ascending order."""
    inv_chol = mp.cholesky(weight)**-1
    vals, vecs = mp.eigsy(inv_chol * hess * inv_chol.T)
    return vals, inv_chol.T * vecs


def solve_pair(geometry, shape, dps):
    mp.dps = dps
    charge_ratio, xmag, metric, potential, gradient, curvature = geometry
    t = mp.mpf(shape)
    r = charge_ratio(t)
    charge = mp.sqrt(xmag(t, r) / 3)
    zero = mp.mpf(0)
    axis = (zero, zero, mp.mpf(1), t)
    coeffs = (r, charge)
    v_ax = potential(*axis, *coeffs)
    h_ax = curvature(*axis, *coeffs)
    g_ax = metric(*axis[2:])
    values, vectors = generalized_hessian(h_ax[:2, :2] / (2*v_ax), g_ax)
    h = values[0]
    e = vectors[:, 0] * mp.sign(vectors[0, 0])

    def along_soft(f, a, b):
        return potential(f*e[0], f*e[1], a, b, *coeffs)

    # Independent numerical Taylor expansion provides the starting points for Newton.
    # Hold the soft vector fixed while differentiating w.r.t. the two saxions.
    derivatives_at = (zero, axis[2], axis[3])
    b = mp.matrix([mp.diff(along_soft, derivatives_at, k) / 2
                   for k in [(2, 1, 0), (2, 0, 1)]])
    saxion_response = -mp.lu_solve(h_ax[2:, 2:], b)
    frozen = mp.diff(along_soft, derivatives_at, (4, 0, 0)) / 24
    relaxed = (frozen + mp.fdot(b, saxion_response) / 2) / v_ax
    seed_f = mp.sqrt(-h/(2*relaxed))

    rows = []
    for branch in (1, -1):
        seed = (*list(branch*seed_f*e), *list(mp.matrix(axis[2:]) + saxion_response*seed_f**2))
        grad = lambda *v: gradient(*v, *coeffs)
        hessian = lambda *v: curvature(*v, *coeffs)
        point = mp.findroot(grad, seed, J=hessian, tol=mp.power(10, 12-dps), maxsteps=30)
        v_sad = potential(*point, *coeffs)
        hh = hessian(*point)
        g_sad = metric(point[2], point[3])
        full_metric = mp.zeros(4)
        full_metric[:2, :2] = g_sad
        full_metric[2:, 2:] = g_sad
        saddle_evs, _ = generalized_hessian(hh/(2*v_sad), full_metric)
        projection = mp.fdot(e, g_ax * point[:2, :])
        residual = grad(*point)
        assert mp.sign(projection) == branch and min(point[2],point[3]) > 0
        assert list(map(mp.sign, saddle_evs)) == [-1, 1, 1, 1]
        assert mp.norm(residual, mp.inf) < mp.power(10, 13-dps)
        rows.append({
            "t":shape, "dps":dps, "branch":branch, "minus_p2":r, "q0":charge,
            "x1":point[0], "x2":point[1], "y1":point[2], "y2":point[3],
            "V_ax":v_ax, "V_sad":v_sad, "h":h, "f":projection,
            "f2_over_h":projection**2/h, "barrier_over_h2":(v_sad-v_ax)/(v_ax*h**2),
            "grad_inf":mp.norm(residual,mp.inf), "grad_l2":mp.norm(residual),
            **{"saddle_eig_"+str(i+1): val for i,val in enumerate(saddle_evs)},
        })
    return rows


def main():
    start = perf_counter()
    geometry = make_geometry()
    result = [row for dps in (55, 85) for shape in SHAPES
              for row in solve_pair(geometry, shape, dps)]
    with (OUT/"stationary.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(result[0]))
        writer.writeheader()
        for row in result:
            writer.writerow({k:mp.nstr(v, row["dps"] - 4) if isinstance(v, mp.mpf) else v
                             for k,v in row.items()})

    coarse = result[:len(result)//2]
    fine = result[len(result)//2:]
    cols = ("h", "f2_over_h", "barrier_over_h2")
    diff = {k:mp.nstr(max(abs(a[k]-b[k]) for a,b in zip(coarse,fine)), 10) for k in cols}
    axial_ginf = []
    for row in fine[::2]:
        q, r = row["q0"], row["minus_p2"]
        axial_ginf.append(mp.norm(geometry[4](0, 0, 1, mp.mpf(row["t"]), r, q), mp.inf))
    i, j = fine[-4], fine[-2]  # Positive saddles of the two shapes closest to t=1.
    limits = {k:mp.nstr((i["h"]*j[k]-j["h"]*i[k])/(i["h"]-j["h"]), 20)
              for k in cols[1:]}
    summary = {
        "working_digits":[55,85],
        "max_absolute_55_vs_85_digits":diff,
        "max_axial_grad_inf_at_85_digits":mp.nstr(max(axial_ginf),8),
        "max_saddle_grad_inf_at_85_digits":mp.nstr(max(v["grad_inf"] for v in fine),8),
        "max_saddle_grad_L2_at_85_digits":mp.nstr(max(v["grad_l2"] for v in fine),8),
        "linear_extrapolation_in_h":limits,
        "extrapolation_t":[i["t"],j["t"]],
    }
    (OUT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")
    for row in fine[::2]:
        print(row["t"], *(mp.nstr(row[k], 14) for k in cols))
    print("55/85 maximum absolute changes", diff)
    print("h -> 0", limits, "elapsed seconds", round(perf_counter()-start,2))


if __name__ == "__main__":
    main()
