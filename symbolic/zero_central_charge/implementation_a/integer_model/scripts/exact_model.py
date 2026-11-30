"""Derive the fixed-charge Taylor jet and complete covariant cubic over Q(l,e)."""

import csv
from itertools import combinations_with_replacement
from math import factorial, prod
from pathlib import Path
import random

import sympy as sp
from sympy.polys.rings import ring


ROOT = Path(__file__).resolve().parents[1]
NAMES = ("s", "l", "u", "v", "b1", "b2", "m1", "m2")
LABELS = tuple(f"{prefix}_{name}" for prefix in ("x", "y") for name in NAMES)
ELL = sp.Symbol("ell", positive=True)
E = sp.symbols("e1:7", real=True)
Y = sp.symbols("s l u v b1 b2 m1 m2", real=True)
N = len(Y)
BASE = dict(zip(Y, (1, ELL, 0, 0, 0, 0, 0, 0)))


def cubic(y, e):
    s, ell, u, v, b1, b2, m1, m2 = y
    return (s*(ell**2-u**2-v**2) - ell*(b1**2+6*b2**2+m1**2+2*m2**2)
            + 12*u*b1*b2 + 4*u*m1*m2
            + b1*(e[0]*m1**2+e[1]*m1*m2+e[2]*m2**2)
            + b2*(e[3]*m1**2+e[4]*m1*m2+e[5]*m2**2))


D = cubic(Y, E)
B = sp.hessian(D, Y)
D3 = [B.diff(q) for q in Y]
CUBIC_VALUES = tuple(
    (i, j, k, D3[k][i, j])
    for i, j, k in combinations_with_replacement(range(N), 3) if D3[k][i, j]
)


def potential_jet():
    """Expand the exact inverse-B formula using homogeneous Taylor polynomials.

    This is the multivariate version of the inverse-matrix jet in the branch checks.
    Axion variables are the actual x_s, x_u, x_v, zero at every endpoint.
    """
    domain = sp.QQ.frac_field(ELL, *E)
    R, *q = ring(LABELS, domain)
    x = q[:N]
    y = [delta + R(base) for delta, base in zip(q[N:], BASE.values())]
    volume = cubic(y, [R(v) for v in E])

    def trunc(poly, order=3):
        return R.from_dict({key: val for key, val in poly.items() if sum(key) <= order})

    inv = [[R(v) for v in row] for row in B.subs(BASE).inv().tolist()]
    B1 = [[sum((R(D3[k][i, j])*q[N+k] for k in range(N)), R.zero)
           for j in range(N)] for i in range(N)]
    a = [2*x[3], R.zero, R(2), 2*x[0], *([R.zero]*4)]
    a0 = 2*x[2]+2*x[0]*x[3]

    def mv(matrix, vector):
        return [sum((entry*value for entry, value in zip(row, vector)), R.zero)
                for row in matrix]

    inverse_times_rhs = mv(inv, a)
    term = inverse_times_rhs[:]
    for _ in range(3):
        term = [-trunc(t) for t in mv(inv, mv(B1, term))]
        inverse_times_rhs = [r+t for r, t in zip(inverse_times_rhs, term)]
    quad = sum((ai*ri for ai, ri in zip(a, inverse_times_rhs)), R.zero)
    ay = sum((ai*yi for ai, yi in zip(a, y)), R.zero)
    d0 = R(ELL**2)
    dv = (volume-d0)*R(ELL**-2)
    dv2 = trunc(dv**2)
    di = R(ELL**-2)*trunc(1-dv+dv2-dv2*dv)
    numerator = a0**2/2 + ay**2/4 + 2*y[0]**2*y[3]**2
    return trunc(y[0]-quad/2+di*numerator)


def derivative(poly, indices):
    key = tuple(indices.count(i) for i in range(2*N))
    return poly.ring.domain.to_sympy(poly.get(key, poly.ring.domain.zero))*prod(
        factorial(i) for i in key)


def geometry():
    """g at p and its first saxion derivative, from the log-volume Hessian."""
    d0 = D.subs(BASE)
    d1 = sp.Matrix([D.diff(q).subs(BASE) for q in Y])
    d2 = B.subs(BASE)
    g = (d1*d1.T/d0**2-d2/d0)/4
    dg = [
        sp.Matrix(N, N, lambda i, j: sp.factor(-(
            D3[k][i, j]/d0
            - (d2[i, j]*d1[k]+d2[i, k]*d1[j]+d2[j, k]*d1[i])/d0**2
            + 2*d1[i]*d1[j]*d1[k]/d0**3)/4))
        for k in range(N)
    ]
    return sp.diag(g, g), [sp.zeros(2*N) for _ in range(N)]+[sp.diag(d, d) for d in dg]


def calculate():
    jet = potential_jet()
    assert derivative(jet, []) == 2
    assert all(derivative(jet, [i]) == 0 for i in range(2*N))
    G, dG = geometry()
    hess = sp.Matrix(2*N, 2*N, lambda i, j: derivative(jet, [i, j]))
    H = G.inv()*hess/4
    assert H == sp.diag(*H.diagonal())
    eigenvalues = list(H.diagonal())

    def lower(i, j, k):
        return (dG[j][i, k]+dG[k][i, j]-dG[i][j, k])/2

    frame = [1/sp.sqrt(g) for g in G.diagonal()]
    tensor = []
    for i, j, k in combinations_with_replacement(range(2*N), 3):
        ordinary = derivative(jet, [i, j, k])
        connection = 4*(eigenvalues[i]*lower(i, j, k) +
                        eigenvalues[j]*lower(j, i, k) + eigenvalues[k]*lower(k, i, j))
        value = sp.factor((ordinary-connection)*frame[i]*frame[j]*frame[k])
        if value:
            tensor.append((i, j, k, value))
    return jet, G, hess, H, tensor


def random_point_checks(hess, G):
    """Check all second derivatives directly at random rational points."""
    from exact_point import check

    rng = random.Random(20261124)
    records = []
    for index in range(5):
        ell = sp.Rational(rng.randint(1, 11), rng.randint(2, 9))
        e = tuple(rng.randint(-4, 4) for _ in E)
        axions = tuple(sp.Rational(rng.randint(-9, 9), rng.randint(1, 7)) for _ in range(5))
        check(ell, e, axions, hess.subs(ELL, ell), G.subs(ELL, ell))
        h = sp.Symbol("h")
        polynomial = sp.factor((G.subs(ELL, ell).inv()*hess.subs(ELL, ell)/4).charpoly(h).as_expr())
        records.append((index, ell, *e, *axions, polynomial))
        print(f"Direct original-potential Hessian at point {index}: {polynomial}", flush=True)
    return records


def run():
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--points", action="store_true", help="also verify five exact points")
    args = parser.parse_args()
    jet, G, hess, H, tensor = calculate()
    print("d:", [tuple(NAMES[a] for a in (i, j, k))+(v,) for i, j, k, v in CUBIC_VALUES])
    print("G:", list(G.diagonal()))
    print("Hessian:", list(hess.diagonal()))
    print("H:", list(H.diagonal()))
    print("Cubic entries:", len(tensor), flush=True)
    out = ROOT/"data"
    out.mkdir(exist_ok=True)
    with (out/"covariant_cubic.csv").open("w", newline="", encoding="utf8") as stream:
        write = csv.writer(stream)
        write.writerow(("slot_1", "slot_2", "slot_3", "masses_sorted", "nabla3V", "Gamma_if_2_1_1"))
        for i, j, k, v in tensor:
            masses = sorted(H[a, a] for a in (i, j, k))
            resonance = masses == [2, 2, 6]
            write.writerow((*[LABELS[a] for a in (i, j, k)], "/".join(map(str, masses)),
                            v, sp.factor(v/40) if resonance else ""))
    if args.points:
        rows = random_point_checks(hess, G)
        with (out/"exact_points.csv").open("w", newline="", encoding="utf8") as stream:
            write = csv.writer(stream)
            write.writerow(("point", "ell", *map(str, E), "x_l", "x_b1", "x_b2", "x_m1",
                            "x_m2", "characteristic_polynomial"))
            write.writerows(rows)


if __name__ == "__main__":
    run()
