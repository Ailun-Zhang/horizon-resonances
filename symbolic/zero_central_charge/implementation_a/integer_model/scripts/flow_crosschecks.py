"""Independent potential checks and outward runs with unseeded fast profiles."""

import csv
from itertools import product
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp

from exact_model import LABELS, N, calculate, cubic
from flow_model import FAST, WEIGHT, Flow
from flow_runs import CHOICES, GRID, WINDOWS, directions, fit, resonant_matrices

ROOT = Path(__file__).resolve().parents[1]


def direct_original(model, q):
    """Evaluate the complex central-charge formula and its full 60-dps gradient."""
    with mp.workdps(60):
        displacement = tuple(mp.mpf(float(v)) for v in model.frame*q)
        endpoint = tuple(mp.mpf(float(v)) for v in model.y0)
        tensor = model.t.reshape((N,N,N)).astype(int).tolist()

        def potential(*a):
            x = a[:N]
            y = tuple(p+v for p,v in zip(endpoint,a[N:]))
            terms = [x[i]+mp.j*y[i] for i in range(N)]
            value = cubic(y, model.e)
            b = mp.matrix(N)
            for i,j in product(range(N), repeat=2):
                b[i,j] = sum(coefficient*y[k] for k,coefficient in enumerate(tensor[i][j])
                             if coefficient)
            dv = b*mp.matrix(y)/2
            g = (dv*dv.T/value**2-b/value)/4
            w = 2*(terms[2]+terms[0]*terms[3])
            dw = mp.matrix([2*terms[3],0,2,2*terms[0],0,0,0,0])
            f = dw+mp.j*w*dv/(2*value)
            norm = sum(mp.conj(x)*v for x,v in zip(f,mp.lu_solve(g,f))).real
            return (abs(w)**2+norm)/(8*value)

        val = potential(*displacement)
        grad = [mp.diff(lambda t: potential(*displacement[:i], t, *displacement[i+1:]),
                        displacement[i]) for i in range(2*N)]
        return float(val), np.array(grad,dtype=float)


def integrate_extra(model, a, amp, *, seed_fast):
    start = -23.
    force, _ = model.quadratic_force(a)
    params = model.initial(start,amp,a,force,np.zeros(len(FAST)))
    if not seed_fast:
        # This diagnostic starts with precisely zero fast field and velocity.
        # A finite-cutoff transient decays as (z_start/z)^5 in the scaled fast field.
        # The main CSVs use the stable-leaf jet, not this transient diagnostic.
        params[FAST] = 0
        params[FAST+len(LABELS)] = 0
    stop = 0. if seed_fast else GRID[-1]
    times = np.append(GRID,np.linspace(GRID[-1],0.,65)[1:]) if seed_fast else GRID
    out = solve_ivp(model.scaled_rhs,(start,stop),params,args=(amp,),method="DOP853",
                    atol=3.e-14,rtol=3.e-13,max_step=.18,t_eval=times)
    if not out.success:
        raise RuntimeError(out.message)
    return out.t, out.y[:len(LABELS)].T


def main():
    _, _, _, H, tensor = calculate()
    amp = .12
    rng = np.random.default_rng(20261125)
    with (ROOT/"qa"/"independent_flow_checks.csv").open("w",newline="",encoding="utf8") as file:
        writer = csv.writer(file)
        writer.writerow(("model","ell","direction","amplitude","component",
                         "unseeded_slope_normalized","predicted_slope_normalized",
                         "abs_slope_difference","direct_V_error","direct_gradient_abs_error",
                         "boundary_displacement_norm","boundary_D","min_sampled_D","min_sampled_g_inv_eigenvalue"))
        for (case,e),ell in product(enumerate(CHOICES,1),(1,2)):
            model = Flow(ell,e)
            gamma = resonant_matrices(H,tensor,ell,e)
            test = .032*rng.normal(size=len(LABELS))
            value, grad = direct_original(model,test)
            _, _, _, _, _, v, dx, dy = model.fields(test)
            ev = abs(value-v)
            eg = max(abs(grad-np.concatenate((dx,dy))))
            assert ev < 2.e-14 and eg < 2.e-14
            for label,a in list(directions())[:3]:
                _, b = integrate_extra(model,a,amp,seed_fast=False)
                times, sm = integrate_extra(model,a,amp,seed_fast=True)
                measured = fit(b[:,FAST],WINDOWS[0],2)[1]
                predicted = gamma @ a @ a
                assert np.max(abs(measured-predicted)) < 1.e-8
                q_samples = sm*(amp*np.exp(times[:,None]))**WEIGHT
                boundary = np.linalg.norm(q_samples[-1])
                fields = [model.fields(q) for q in q_samples]
                bd = fields[-1][2]
                min_d = min(f[2] for f in fields)
                min_eig = min(np.linalg.eigvalsh(f[4])[0] for f in fields)
                assert min_d > 0 and min_eig > 0
                for i,k in enumerate(FAST):
                    writer.writerow((case,ell,label,amp,LABELS[k],measured[i],predicted[i],
                                     abs(measured[i]-predicted[i]),ev,eg,boundary,bd,min_d,min_eig))
            print(f"Independent direct V/gradient and unseeded-fast tests: case {case}, ell={ell}",
                  flush=True)


if __name__ == "__main__":
    main()
