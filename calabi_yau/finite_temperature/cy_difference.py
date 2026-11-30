"""Thermal-minus-extremal collocation and a cancellation-free direct ADM mass."""

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from scipy.special import roots_legendre

from cy_solver import RadialProblem, Solution
from cy_thermo import area_temperature


def master_mesh(ks, width, depth):
    knots = np.sort(np.r_[-depth, np.log(ks), 0.])
    elements = [np.linspace(l, r, int(np.ceil((r-l)/width))+1)[:-1]
                for l, r in zip(knots[:-1], knots[1:])]
    return np.r_[np.concatenate(elements), 0.]


def solve_difference(model, source, k, ext, path_order=4):
    """Solve for the field differences directly, sharing all outer nodes."""
    logk = np.log(k)
    i = np.searchsorted(ext.mesh.bounds, logk)
    if ext.mesh.bounds[i] != logk:
        raise ValueError("Thermal horizon is not an extremal element boundary")
    mesh_order = ext.mesh.order
    p = RadialProblem(model, source, k, order=mesh_order,
                      bounds=ext.mesh.bounds[i:], coordinate="logu")
    q0 = ext.values[i*(mesh_order+1):]
    v0 = p.mesh.d1@q0
    idx = p.nonlin
    scale = np.exp(logk-p.mesh.x)
    # L_k(q_0) - RHS_k(q_0) is removed analytically using the extremal EOM.
    # z=(k/u)^2 and RHS(q,v,0) contains no target-connection term.
    z = scale[idx]**2
    known = z[:, None]*(model.source_rhs(q0[idx], v0[idx], np.zeros_like(z))-2*v0[idx])
    points, weights = roots_legendre(path_order)
    complex_points = (points+1)/2+1e-25j
    weights = weights/2
    delta = np.zeros_like(q0)
    scaled_inv = diags(np.repeat(1/scale, 5), format="csc")
    scaled = diags(np.repeat(scale, 5), format="csc")

    def defect(d):
        ds = p.mesh.d1@d
        diff = np.zeros_like(known)
        for t, w in zip(complex_points, weights):
            diff += (w/1e-25)*model.source_rhs(q0[idx]+t*d[idx], v0[idx]+t*ds[idx],
                                               p.a[idx]).imag
        r = p.linear@d
        r[idx] -= diff+known
        return r, ds

    for step in range(12):
        r, ds = defect(delta)
        jac = p.jacobian(q0+delta, v0+ds)
        lu = splu(scaled_inv@jac@scaled)
        update = lu.solve((-r/scale[:, None]).ravel()).reshape(delta.shape)
        delta += scale[:, None]*update
        magnitude = np.max(abs(delta/scale[:, None]))
        if step >= 3 and np.max(abs(update)) < 3e-12*max(magnitude, 1e-14):
            break
    else:
        raise RuntimeError(f"Difference equation failed to converge at {k=}")
    r, _ = defect(delta)
    norm = np.max(abs(r/scale[:, None]))
    total = q0+delta
    sol = Solution(p.mesh, total, k, step+1, float(norm), "logu")
    return sol, delta, v0


def observables(solution, delta, v0):
    k = solution.k
    sqrt = np.sqrt(1-k*k)
    ell_h, *phi_h = solution.values[0]
    su, theta, b = area_temperature(k, ell_h)
    d_slope = (solution.mesh.d1[-1]@delta[:, 0])[0]
    dm = k*k/(1+sqrt)*(1/sqrt+v0[-1, 0])-sqrt*d_slope
    f = dm-theta*su/2
    return dict(k=k, theta=float(theta), b_over_Q=float(b), ell_h=float(ell_h),
                mode_h=list(map(float, phi_h)), s_norm=float(su), f_sub=float(f),
                delta_mass=float(dm), d_ell_du_at_infinity=float(d_slope),
                m_ext_over_Q=float(1-v0[-1, 0]))
