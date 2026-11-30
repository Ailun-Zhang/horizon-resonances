"""Stable, independently evaluated area, ADM mass and free energy."""

import numpy as np
from scipy.special import roots_legendre

from cy_solver import metric_dot, kinetic


def expm1_minus_x(x):
    small = abs(x) < .02
    # The Taylor remainder of this branch is below 2e-20 times x^2.
    return np.where(small, x*x*(.5+x*(1/6+x*(1/24+x*(1/120
                    +x*(1/720+x*(1/5040+x*(1/40320+x/362880))))))),
                    np.expm1(x)-x)


def log_quadrature(bounds, order):
    nodes, weights = roots_legendre(order)
    mid = (bounds[:-1]+bounds[1:])/2
    half = np.diff(bounds)/2
    x = (mid[:, None]+half[:, None]*nodes).ravel()
    return x, (half[:, None]*weights*np.exp(x.reshape(-1, order))).ravel()


def extremal_action_density(model, q, qx):
    ell = q[:, 0]
    v, _ = model.potential(q[:, 1:]@model.frame.T)
    return kinetic(model, q, qx)+np.exp(-2*ell)*v+expm1_minus_x(-2*ell)


def taylor_remainder(model, q0, v0, dq, dv, order):
    """Second-order Taylor remainders of the kinetic and potential densities.

    The velocities are u*dq/du for both exteriors. No differences of
    large densities are ever formed. Integrate their exact directional Hessians.
    """
    h, weights = roots_legendre(order)
    raw = q0[:, 1:]@model.frame.T
    raw_d = dq[:, 1:]@model.frame.T
    raw_v = v0[:, 1:]@model.frame.T
    raw_dv = dv[:, 1:]@model.frame.T
    ell, de = q0[:, 0], dq[:, 0]
    out = np.zeros(len(q0))
    for t, weight in zip((h+1)/2, weights/2):
        phi, p, le = raw+t*raw_d, raw_v+t*raw_dv, ell+t*de
        _, g, dg, d2g = model.metric_direction(phi, raw_d, second=True)
        v, vg, vh = model.potential(phi, hessian=True)
        d2k = (2*dv[:, 0]**2+2*metric_dot(g, raw_dv, raw_dv)
               +4*metric_dot(dg, p, raw_dv)+metric_dot(d2g, p, p))
        d2h = np.exp(-2*le)*(np.einsum("nij,ni,nj->n", vh, raw_d, raw_d)
                -4*de*np.einsum("ni,ni->n", vg, raw_d)+4*de**2*(1+v))
        out += weight*(1-t)*(d2k+d2h)
    return out


def area_temperature(k, ell_h):
    s = np.expm1(2*ell_h+2*np.arctanh(k))
    b = k/np.sqrt(1-k*k)
    return s, b/(1+s), b


def thermal_observables(model, ext, thermal, m0, quad_order=14, path_order=3):
    k = thermal.k
    logk = np.log(k)
    ell_h, *mode_h = thermal.values[0]
    sn, theta, b = area_temperature(k, ell_h)
    sqrt = np.sqrt(1-k*k)

    # J_0 on [0,k]. The left cutoff is at least 65 logarithmic units below
    # the coldest horizon in these runs. The omitted weight is O(u^(1+2c)).
    ext_edges = ext.mesh.bounds
    left = np.r_[ext_edges[ext_edges < logk], logk]
    x, w = log_quadrature(left, quad_order)
    q, qx = ext.sample(x)
    missing = w@extremal_action_density(model, q, qx)

    qh_ext, vh_ext = ext.sample(logk)
    dq = thermal.values[0][None, :]-qh_ext
    _, gh = model.metric(qh_ext[:, 1:]@model.frame.T)
    boundary = -2*k*(vh_ext[0, 0]*dq[0, 0]+metric_dot(
                     gh, vh_ext[:, 1:]@model.frame.T, dq[:, 1:]@model.frame.T)[0])

    therm_edges = thermal.mesh.bounds
    therm_logu = logk+therm_edges+np.log(2-np.exp(-therm_edges))
    bounds = np.unique(np.r_[logk, ext_edges[(ext_edges > logk) & (ext_edges < 0)],
                            therm_logu[1:-1], 0.])
    x, w = log_quadrature(bounds, quad_order)
    q0, v0 = ext.sample(x)
    q1, v1s = thermal.from_logu(x)
    fraction_k = 1/(1+np.exp(x-logk))
    dq, dv = q1-q0, (1-fraction_k[:, None])*v1s-v0
    remainder = taylor_remainder(model, q0, v0, dq, dv, path_order)
    term_k2 = fraction_k**2*kinetic(model, q1, v1s)
    dj = -missing+boundary+w@(remainder-term_k2)
    dm = m0*k*k/(sqrt*(1+sqrt))+(k*ell_h+dj/2)/sqrt
    f_sub = dm-theta*sn/2
    adm_m = 1/sqrt-sqrt/(1+k)*thermal.polys[:, -1, 5].sum()
    return dict(k=k, theta=float(theta), b_over_Q=float(b), ell_h=float(ell_h),
                mode_h=list(map(float, mode_h)), s_norm=float(sn),
                f_sub=float(f_sub), delta_mass=float(dm), m_ext_over_Q=m0,
                m_adm=float(adm_m), delta_mass_direct_64=float(adm_m-m0),
                J_cut=float(missing), J_boundary=float(boundary), J_delta=float(dj))
