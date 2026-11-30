"""Check the published tensor polynomial and the coverage and accuracy of CSVs."""

import csv
from collections import Counter, defaultdict
from itertools import product
from math import factorial, prod
from pathlib import Path

import numpy as np
import sympy as sp

from exact_model import D3, E, ELL, LABELS, calculate
from flow_model import FAST, FLAT
from flow_runs import AMPLITUDES, CHOICES, GRID, directions


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/"data"


def raw_rows(path):
    with path.open(newline="",encoding="utf8") as file:
        return list(csv.DictReader(file))


def tensor_checks():
    _,G,_,H,tensor = calculate()
    dims = tuple(list(H.diagonal()).count(h) for h in (0,2,6))
    assert dims == (6,8,2)
    xx = sp.symbols("X_s X_l X_u X_v X_b1 X_b2 X_m1 X_m2")
    yy = sp.symbols("Y_s Y_l Y_u Y_v Y_b1 Y_b2 Y_m1 Y_m2")
    x_s,x_l,x_u,x_v,x_b1,x_b2,x_m1,x_m2 = xx
    y_s,_,y_u,y_v,y_b1,y_b2,y_m1,y_m2 = yy
    q = xx+yy
    masses_to_c = {0:0,2:1,6:2}
    c = [masses_to_c[h] for h in H.diagonal()]
    blocks = defaultdict(lambda: sp.S.Zero)
    counts = Counter()
    for i,j,k,v in tensor:
        ids = (i,j,k)
        block = tuple(sorted(c[a] for a in ids))
        multiplicity = prod(factorial(n) for n in Counter(ids).values())
        blocks[block] += v*q[i]*q[j]*q[k]/multiplicity
        counts[block] += 1
    assert counts == {(0,0,1):16,(0,0,2):8,(0,1,2):4,(1,1,1):10,(1,1,2):6,(1,2,2):4}

    frame = [1/sp.sqrt(g) for g in G.diagonal()]
    exc = {
        (i,j,k): D3[k][i,j]*frame[i]*frame[j]*frame[k]/(2*ELL**2)
        for i,j,k in product((4,5),(6,7),(6,7))
    }
    def el_sum(fn):
        return sum(value*fn(i,j,k) for (i,j,k),value in exc.items())
    rt2,rt3,rt6 = map(sp.sqrt,(2,3,6))
    e1,e2,e3,e4,e5,e6 = E
    gamma1 = ((5*e1+e3+e5)*y_m1**2/(5*rt2) + (7*e2+4*e4+2*e6)*y_m1*y_m2/10
              +(4*e1+5*e3+2*e5)*y_m2**2/(10*rt2))/sp.sqrt(ELL)
    gamma2 = ((6*e2+5*e4+e6)*y_m1**2/(10*rt3)
              +(24*e1+12*e3+7*e5)*y_m1*y_m2/(10*rt6)
              +(12*e2+4*e4+5*e6)*y_m2**2/(20*rt3))/sp.sqrt(ELL)
    formulas = {
        (0,0,1): -4*rt2*x_l*(x_m1*y_m1+x_m2*y_m2)
                  -4*y_s*(x_b1**2+x_b2**2+x_m1**2+x_m2**2)
                  -8*y_u*(rt3*x_b1*x_b2+x_m1*x_m2)
                  -2*el_sum(lambda i,j,k: xx[i]*xx[j]*yy[k]),
        (0,0,2): -12*rt2*x_l*(x_b1*y_b1+x_b2*y_b2)
                  -3*el_sum(lambda i,j,k: yy[i]*xx[j]*xx[k]),
        (0,1,2): -16*x_s*(x_b1*y_b1+x_b2*y_b2)
                  -16*rt3*x_u*(x_b1*y_b2+x_b2*y_b1),
        (1,1,1): 16*x_s*(x_u*x_v+y_u*y_v)
                  +8*y_s*(x_v**2+y_v**2-x_u**2-y_u**2)-4*y_s*(y_m1**2+y_m2**2)
                  +(16*x_v+24*y_u)*y_m1*y_m2,
        (1,1,2): 20*(y_b1*gamma1+y_b2*gamma2),
        (1,2,2): -20*y_s*(y_b1**2+y_b2**2)+rt3*(16*x_v+88*y_u)*y_b1*y_b2,
    }
    assert all(sp.expand(blocks[k]-v) == 0 for k,v in formulas.items())
    assert len(raw_rows(DATA/"covariant_cubic.csv")) == len(tensor)
    print("SymPy tensor polynomial, all six occupied blocks and zero blocks:",dict(counts))


def flow_checks():
    fast = raw_rows(DATA/"flow_log_coefficients.csv")
    flat = raw_rows(DATA/"flow_flat_checks.csv")
    curves = raw_rows(DATA/"flow_curves.csv")
    flat_curves = raw_rows(DATA/"flow_flat_curves.csv")
    shifted = raw_rows(DATA/"flow_intercept_check.csv")
    extra = raw_rows(ROOT/"qa"/"independent_flow_checks.csv")
    total_cases = 4*26*len(AMPLITUDES)
    assert len(fast) == 2*total_cases and len(flat) == 6*total_cases
    assert len(curves) == 4*2*len(AMPLITUDES)*2*len(GRID)
    assert len(flat_curves) == 4*2*len(AMPLITUDES)*6*len(GRID)
    assert len(shifted) == 8 and len(extra) == 24
    names = [name for name,_ in directions()]
    tags = {(e,l,d,a) for e,l,d,a in product(CHOICES,(1,2),names,AMPLITUDES)}

    def key(row):
        return (tuple(int(row[f"e{i}"]) for i in range(1,7)), int(row["ell"]),
                row["direction"], float(row["amplitude"]))

    for records,coords in [(fast,FAST),(flat,FLAT)]:
        expected = {(tag,LABELS[i]) for tag,i in product(tags,coords)}
        assert {(key(row),row["component"]) for row in records} == expected
        for row in records:
            values = [float(row[k]) for k in row if k not in {"direction","component"}]
            assert np.isfinite(values).all()

    suffix = "_per_amplitude_squared"
    diff = lambda row: abs(float(row["measured"+suffix])-float(row["predicted"+suffix]))
    maxima = lambda rows,key: max(abs(float(r[key])) for r in rows)
    random_rows = [r for r in fast if r["direction"].startswith("random")]
    control_rows = [r for r in fast if r["direction"]=="x_s_control"]
    assert len(random_rows) == 576 and len(control_rows) == 24
    assert maxima(control_rows,"measured"+suffix) == 0
    assert max(diff(r) for r in fast) < 1.e-8
    assert maxima(flat,"measured"+suffix) < 1.e-8
    assert all(diff(r) <= float(r["uncertainty"+suffix]) for r in fast)
    assert all(diff(r) <= float(r["uncertainty"+suffix]) for r in flat)
    flat_err = max(abs(float(r["measured_z2_coefficient_normalized"])
                       -float(r["predicted_z2_coefficient_normalized"])) for r in flat)
    print("Flow cases",total_cases,"random coefficients",len(random_rows),
          "curve rows",len(curves),"flat curve rows",len(flat_curves))
    for rows,name in [(random_rows,"Random fast"),(fast,"All fast"),(flat,"All flat")]:
        delta_col = ("solver_and_start_delta_log_normalized" if name=="All flat"
                     else "solver_and_start_delta_normalized")
        print(name,"max abs (measured-predicted)",max(diff(r) for r in rows),
              "max uncertainty",maxima(rows,"uncertainty"+suffix),
              "max solver/start delta",maxima(rows,delta_col))
    print("Flat z2 intercept maximum absolute error",flat_err,
          "maximum scaled displacement",maxima(flat,"max_abs_flat_over_amplitude_z_squared"))
    print("Unseeded diagnostic maximum abs slope difference",maxima(extra,"abs_slope_difference"),
          "Direct V error",maxima(extra,"direct_V_error"),
          "Direct gradient error",maxima(extra,"direct_gradient_abs_error"))
    print("Shifted-B maximum slope change",maxima(shifted,"measured_slope_shift"),
          "maximum intercept error",
          max(abs(float(r["measured_intercept_shift"])-float(r["imposed_intercept_shift"]))
              for r in shifted))
    print("Largest absolute unscaled coefficient error",
          max(abs(float(r["measured"])-float(r["predicted"])) for r in fast))
    print("Pure-ray plot-ratio maximum normalized slope error",
          max(abs(float(r["plot_ratio_measured_slope_normalized"])-float(r["predicted"+suffix]))
              for r in curves))
    for r in flat_curves:
        if (r["amplitude"],r["direction"],r["log_z"],r["component"]) == ("0.06","y_m1","-18.0","y_l"):
            print("y_m1 ray flat y_l",r["model"],r["ell"],r["flat_over_amplitude_z_squared"],
                  r["predicted_z2_coefficient_normalized"])


if __name__ == "__main__":
    tensor_checks()
    flow_checks()
