"""Arbitrary-precision direct ADM probes on a shared log(u) radial mesh."""

import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")

import argparse
import json
from time import perf_counter

import mpmath as mp
import numpy as np
from scipy.sparse.linalg import splu

from cy_geometry import Geometry, MODELS
from cy_solver import RadialProblem
from run_bulk import ROOT, sources, write_json


def raw_force(model, inverse, q, v, factor):
    """Independent mp metric and direct rational potential, in raw coordinates."""
    frame, point = model.mp_frame, model.mp_point
    phi = [point[i]+sum(frame[i, j]*q[j+1] for j in range(4)) for i in range(4)]
    w = [sum(frame[i, j]*v[j+1] for j in range(4)) for i in range(4)]
    vv, *grad = model.mp_vg(*phi)
    g0, g1, _, g3, *dg = model.mp_metric(*phi[2:])
    # Metric derivative along the velocity and the remaining Christoffel term.
    gv = [w[2]*dg[j]+w[3]*dg[j+4] for j in (0, 1, 3)]
    gc = [gv[0]*w[i]+gv[1]*w[i+1] if j == 0 else gv[1]*w[i]+gv[2]*w[i+1]
          for i in (0, 2) for j in (0, 1)]
    xx, xy, yy = w[0]**2+w[2]**2, 2*(w[0]*w[1]+w[2]*w[3]), w[1]**2+w[3]**2
    for j in range(2):
        gc[2+j] -= (xx*dg[4*j]+xy*dg[4*j+1]+yy*dg[4*j+3])/2
    e = mp.exp(-2*q[0])/model.mp_Vstar
    f = [e*grad[i]/2-factor*gc[i] for i in range(4)]
    det = g0*g3-g1*g1
    raw = [(g3*f[i]-g1*f[i+1])/det if j == 0 else (g0*f[i+1]-g1*f[i])/det
           for i in (0, 2) for j in (0, 1)]
    return [1-e*vv]+[sum(inverse[i, j]*raw[j] for j in range(4)) for i in range(4)]


def basis(order):
    nodes = [-mp.cos(mp.pi*j/order) for j in range(order+1)]
    bary = [mp.mpf((-1)**j)/(2 if j in (0, order) else 1) for j in range(order+1)]
    mat = mp.matrix([[bary[j]/(bary[i]*(nodes[i]-nodes[j])) if i != j else 0
                      for j in range(order+1)] for i in range(order+1)])
    for i in range(order+1):
        mat[i, i] = -sum(mat[i, j] for j in range(order+1))
    return nodes, mat.tolist(), (mat*mat).tolist()


class PrecisionProblem:
    def __init__(self, model, bounds, solution, problem, exact_k):
        self.model, self.k = model, exact_k
        self.y = [[mp.mpf(float(v)) for v in row] for row in solution.values]
        self.source = [mp.mpf(float(v)) for v in problem.source]
        self.inverse = model.mp_frame**-1
        rho, v = problem.residual(solution.values)
        self.lu = splu(problem.jacobian(solution.values, v))
        self.nodes, self.d1, self.d2 = basis(solution.mesh.order)
        self.n = len(self.nodes)
        self.scales = [2/(hi-lo) for lo, hi in zip(bounds[:-1], bounds[1:])]
        self.rates = [mp.mpf(1), *model.mp_c]
        self.a, self.b = [], []
        for low, d in zip(bounds[:-1], self.scales):
            for n in self.nodes:
                z = mp.exp(2*(mp.log(exact_k)-low-(1+n)/d)) if exact_k else mp.mpf(0)
                self.a.append(1-z)
                self.b.append(1+z)

    def dot_row(self, j, local, row, factor):
        ys = self.y[j:j+self.n]
        yi = ys[local]
        # Use derivative rows with zero row sum, including at the boundaries.
        return [factor*sum(row[h]*(ys[h][l]-yi[l]) for h in range(self.n) if h != local)
                for l in range(5)]

    def residual(self):
        last = len(self.y)-1
        residual, previous = [], None
        for e, fac in enumerate(self.scales):
            j = e*self.n
            for l in range(self.n):
                i = j+l
                q = self.y[i]
                if l == 0 and i > 0:
                    residual.append([q[h]-self.y[i-1][h] for h in range(5)])
                    v = self.dot_row(j, l, self.d1[l], fac)
                    residual[-2] = [previous[h]-v[h] for h in range(5)]
                elif i == last:
                    residual.append([a-b for a, b in zip(q, self.source)])
                else:
                    v = self.dot_row(j, l, self.d1[l], fac)
                    if l == self.n-1:
                        residual.append(None)
                        previous = v
                    elif i == 0 and self.k == 0:
                        residual.append([vv-h*qq for vv, h, qq in zip(v, self.rates, q)])
                    else:
                        a, b = self.a[i], self.b[i]
                        force = raw_force(self.model, self.inverse, q, v, a)
                        v2 = self.dot_row(j, l, self.d2[l], fac*fac) if a else [0]*5
                        residual.append([a*dv+b*vv-f for dv, vv, f in zip(v2, v, force)])
        return [v for row in residual for v in row]

    def refine(self):
        tolerance = mp.power(10, -mp.mp.dps+10)
        for _ in range(5):
            rho = self.residual()
            defect = max(abs(v) for v in rho)
            if defect < tolerance:
                break
            delta = self.lu.solve(-np.array(rho, dtype=float)).reshape(-1, 5)
            for y, dy in zip(self.y, delta):
                for i in range(5):
                    y[i] += mp.mpf(float(dy[i]))
        else:
            rho = self.residual()
            defect = max(abs(v) for v in rho)
        j = len(self.y)-self.n
        slope = self.dot_row(j, self.n-1, self.d1[-1], self.scales[-1])[0]
        return slope, self.y[0], defect


def solve_probe(model, src, k, degree, width, extension):
    logk = mp.log(k)
    right = [logk*(1-mp.mpf(j)/np.ceil(-float(logk)/width).item())
             for j in range(int(np.ceil(-float(logk)/width))+1)]
    left = [logk-extension*(1-mp.mpf(j)/np.ceil(extension/width).item())
            for j in range(int(np.ceil(extension/width)))]
    ext_problem = RadialProblem(model, src, 0, order=degree, bounds=np.array(left+right, float),
                                coordinate="logu")
    ext = ext_problem.solve()
    ep = PrecisionProblem(model, left+right, ext, ext_problem, mp.mpf(0))
    e_slope, eh, edef = ep.refine()
    th_problem = RadialProblem(model, src, float(k), order=degree, bounds=np.array(right, float),
                               coordinate="logu")
    th = th_problem.solve(ext)
    tp = PrecisionProblem(model, right, th, th_problem, k)
    h_slope, hh, hdef = tp.refine()
    if max(edef, hdef) > mp.power(10, -mp.mp.dps+15):
        raise RuntimeError("High-precision collocation defect exceeds tolerance")
    s = mp.expm1(2*(hh[0]+mp.atanh(k)))
    b = k/mp.sqrt(1-k*k)
    theta = b/(1+s)
    mass0 = 1-e_slope
    mass = 1/mp.sqrt(1-k*k)-mp.sqrt(1-k*k)*h_slope
    dm = mass-mass0
    f = dm-theta*s/2
    return dict(k=mp.nstr(k, 25), s_norm=mp.nstr(s, 36), theta=mp.nstr(theta, 36),
                ell_h=mp.nstr(hh[0], 30), mode_h=mp.nstr(hh[1], 30),
                delta_mass=mp.nstr(dm, 36), f_sub=mp.nstr(f, 36),
                m_ext_over_Q=mp.nstr(mass0, mp.mp.dps-3), m_adm=mp.nstr(mass, mp.mp.dps-3),
                residual_ext=mp.nstr(edef, 6), residual_thermal=mp.nstr(hdef, 6))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", choices=MODELS)
    parser.add_argument("--source", action="append", default=[])
    parser.add_argument("--decade", action="append", type=int, default=[])
    parser.add_argument("--dps", type=int, default=48)
    parser.add_argument("--order", type=int, default=20)
    parser.add_argument("--width", type=float, default=1.15)
    parser.add_argument("--extension", type=int, default=36)
    parser.add_argument("--tag", default="direct")
    args = parser.parse_args()
    model = Geometry(args.model, dps=max(65, args.dps+10))
    cases, _, _ = sources(model)
    pathname = ROOT/"data"/f"{args.model}_mp_{args.tag}.json"
    result = json.loads(pathname.read_text(encoding="utf-8")) if pathname.is_file() else []
    for name in args.source or ["generic", "eps0.05"]:
        source, _, _ = cases[name]
        data = json.loads((ROOT/"data"/f"{args.model}_{name}_main.json").read_text(encoding="utf-8"))
        for dec in args.decade or [12]:
            ref = min(data["thermal"], key=lambda row: abs(np.log10(row["k"])+dec))
            target = 10.**(-dec)
            tstar = perf_counter()
            print("mp start", args.model, name, dec, flush=True)
            with mp.workdps(args.dps):
                row = solve_probe(model, source, mp.mpf(target), args.order, args.width,
                                  args.extension)
            row.update(source=name, decade=dec, order=args.order, width=args.width,
                       dps=args.dps, ir_extension=args.extension)
            if abs(np.log10(ref["k"]/target)) < 1e-9:
                row["delta_S64_rel"] = float(ref["s_norm"]/float(row["s_norm"])-1)
                row["delta_F64_rel"] = float(ref["f_sub"]/float(row["f_sub"])-1)
            result = [r for r in result if (r["source"], r["decade"], r["dps"], r["order"])
                      != (name, dec, args.dps, args.order)]+[row]
            write_json(pathname, result)
            print(args.model, name, dec, row, "seconds", perf_counter()-tstar, flush=True)


if __name__ == "__main__":
    main()
