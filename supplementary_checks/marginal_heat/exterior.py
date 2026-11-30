"""Nonlinear one-field black-hole exteriors in the compact radial gauge of Appendix A.

The ODE is collocated using independent Chebyshev polynomials on adjoining
intervals. The endpoint is handled by regularity at x=0 and continuity of
each field and its first derivative at every internal interface.
"""
from dataclasses import dataclass
from math import exp, expm1, log, log1p

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu


@dataclass(frozen=True)
class Potential:
    power: int
    coefficient: float
    source: float

    def terms(self, f):
        """Return v-1, v_f and v_ff. The first quantity stays small at the horizon."""
        n, h = self.power, self.coefficient
        return h * f**n, h * n * f**(n - 1), h * n * (n - 1) * f**(n - 2)


def panels(endpoint, width_cap, growth):
    """Gradually lengthen panels away from the two short-scale boundaries."""
    half_edges = [0.]
    width = min(0.7, width_cap)
    while half_edges[-1] + 1.4 * width < endpoint / 2:
        half_edges.append(half_edges[-1] + width)
        width = min(growth * width, width_cap)
    half_edges.append(endpoint / 2)
    return np.r_[half_edges, endpoint - np.array(half_edges[-2::-1])]


def lobatto(nodes_per_panel):
    n = nodes_per_panel - 1
    i = np.arange(n + 1)
    x = -np.cos(np.pi * i/n)
    bary = (-1.)**i
    bary[[0, -1]] *= 0.5
    dist = x[:, None] - x[None, :]
    d = bary[None, :]/bary[:, None] / (dist + np.eye(n + 1))
    np.fill_diagonal(d, 0.)
    np.fill_diagonal(d, -d.sum(axis=1))
    return x, d, d @ d


def operators(edges, order):
    ref, d1, d2 = lobatto(order + 1)
    node_count = order * (len(edges) - 1) + 1
    x = np.zeros(node_count)
    d = sparse.lil_matrix((node_count, node_count))
    dd = sparse.lil_matrix(d.shape)
    jump = sparse.lil_matrix(d.shape)
    for panel, (left, right) in enumerate(zip(edges[:-1], edges[1:])):
        start = panel * order
        cols = np.arange(start, start + order + 1)
        scale = 2. / (right - left)
        x[cols] = left + (ref + 1)/scale
        interior = np.arange(0 if panel == 0 else 1,
                             order + int(panel == len(edges)-2))
        d[np.ix_(cols[interior], cols)] = scale * d1[interior]
        dd[np.ix_(cols[interior], cols)] = scale**2 * d2[interior]
        if panel:
            jump[start, cols] = jump[start, cols] - scale*d1[0:1]
        if panel < len(edges)-2:
            jump[cols[-1], cols] = scale*d1[-1:]
    return x, d.tocsr(), dd.tocsr(), jump.tocsr()


class BoundaryProblem:
    def __init__(self, L, potential, order, width_cap, growth):
        self.L, self.model = L, potential
        self.k = exp(-L)
        self.endpoint = L - log(2.) + log1p(self.k)
        edges = panels(self.endpoint, width_cap, growth)
        self.x, self.d, self.dd, self.jump = operators(edges, order)
        self.n = len(self.x)
        self.a = -np.expm1(-self.x)
        self.outer = np.arange(self.n) == self.n-1
        self.horizon = np.arange(self.n) == 0
        self.seams = np.zeros(self.n, dtype=bool)
        self.seams[order:-1:order] = True
        self.bulk = ~(self.seams | self.outer | self.horizon)
        self.scalar_nodes = self.bulk | self.horizon

    def residual_jacobian(self, state):
        n = self.n
        f, w = state[:n], state[n:]
        fx, wx = self.d @ f, self.d @ w
        vf0, vf1, vf2 = self.model.terms(f)
        e = np.exp(-2*w)
        rf = self.a * (self.dd @ f) + fx - 0.5*vf1*e
        rw = self.dd @ w - wx + wx**2 + fx**2
        rw[0] = wx[0] + np.expm1(-2*w[0]) + vf0[0]*e[0]
        rf[self.seams] = (self.jump @ f)[self.seams]
        rw[self.seams] = (self.jump @ w)[self.seams]
        rf[-1], rw[-1] = f[-1]-self.model.source, w[-1]

        diag = sparse.diags
        scalar, bulk, hor = self.scalar_nodes, self.bulk, self.horizon
        interface_outer = self.jump + diag(self.outer.astype(float))
        jff = (diag(self.a*scalar) @ self.dd
               + diag(scalar.astype(float)) @ self.d
               - diag(.5*vf2*e*scalar) + interface_outer)
        jfw = diag(vf1*e*scalar)
        jwf = diag(2*fx*bulk) @ self.d + diag(vf1*e*hor)
        jww = (diag(bulk.astype(float)) @ self.dd
               + diag((2*wx-1)*bulk + hor) @ self.d
               - diag(2*(1+vf0)*e*hor) + interface_outer)
        jacobian = sparse.bmat([[jff, jfw], [jwf, jww]], format="csc")
        return np.r_[rf, rw], jacobian

    def solve(self):
        x, n, source = self.x, self.n, self.model.source
        if self.model.power == 4:
            f = source / np.sqrt(1 + 4*self.model.coefficient*source**2*(self.endpoint-x))
        else:
            c = (np.sqrt(1+4*self.model.coefficient)-1)/2
            f = source*np.exp(c*(x-self.endpoint))
        w = np.zeros(n)
        y = np.r_[f, w]
        # A relative update criterion at every interior point also checks the
        # tiny threshold fields. The two exact Dirichlet values need no test.
        check = np.ones(2*n, dtype=bool)
        check[[n-1, 2*n-1]] = False
        for iteration in range(1, 13):
            residual, jacobian = self.residual_jacobian(y)
            correction = splu(jacobian).solve(-residual)
            y += correction
            relative = np.max(abs(correction[check])/np.maximum(abs(y[check]), 1.e-150))
            if relative < 1.e-10:
                break
        else:
            raise RuntimeError(f"Unconverged Newton correction {relative:.3g}, L={self.L}")
        # Vary the position of the outer boundary at fixed x. Interior equations
        # and the horizon conditions have no explicit X. Differentiating the
        # two outer Dirichlet conditions produces the entire tangent source.
        _, jacobian = self.residual_jacobian(y)
        rhs = np.zeros(2*n)
        rhs[n-1] = -(self.d @ y[:n])[-1]
        rhs[-1] = -(self.d @ y[n:])[-1]
        tangent = splu(jacobian).solve(rhs)
        w_l = tangent[n]/(1+self.k)
        f_h, w_h, k = y[0], y[n], self.k
        log_area = 2*w_h + log1p(k) - log1p(-k)
        entropy = expm1(log_area)
        log_theta = -self.L - .5*log1p(-k**2) - log_area
        fx_h = self.model.terms(f_h)[1] * exp(-2*w_h)/2
        tide = .5*fx_h**2*exp(-4*w_h + 4*(log1p(-k)-log1p(k)))
        d_log_area = 2*w_l - 2*k/(1-k**2)
        d_log_theta = -1/(1-k**2) - d_log_area
        heat = (1+entropy)*d_log_area/d_log_theta
        return dict(log_k=-self.L, log_theta=log_theta, nodes=n,
                    newton_steps=iteration, f_h=f_h, log_g_h=w_h, fx_h=fx_h,
                    relative_entropy=entropy, scaled_ricci=tide,
                    heat_over_S0=heat, heat_tide=heat/tide, U=entropy/tide)

