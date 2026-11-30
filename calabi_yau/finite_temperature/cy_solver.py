"""Piecewise Chebyshev solutions of the exact extremal and thermal equations."""

from dataclasses import dataclass

import numpy as np
from numpy.polynomial.chebyshev import chebval, chebvander
from scipy.linalg import solve
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.sparse import csr_matrix, diags, eye, kron
from scipy.sparse.linalg import splu


def row_scale(weights, matrix):
    return diags(weights) @ matrix


class Mesh:
    def __init__(self, bounds, order):
        self.bounds, self.order = np.asarray(bounds), order
        self.nel = len(bounds)-1
        self.local = -np.cos(np.pi*np.arange(order+1)/order)
        self.local[0], self.local[-1] = -1, 1
        bary = (-1.)**np.arange(order+1)
        bary[[0, -1]] *= .5
        diff = self.local[:, None]-self.local
        np.fill_diagonal(diff, 1)
        base = (bary/bary[:, None])/diff
        np.fill_diagonal(base, 0)
        np.fill_diagonal(base, -base.sum(axis=1))
        self.bary = bary
        self.vander = chebvander(self.local, order)
        x, rows, cols, first, second = [], [], [], [], []
        for i, (lo, hi) in enumerate(zip(bounds[:-1], bounds[1:])):
            x.append(lo+(hi-lo)*(1+self.local)/2)
            x[-1][[0, -1]] = lo, hi
            ind = i*(order+1)+np.arange(order+1)
            rows.extend(np.repeat(ind, order+1))
            cols.extend(np.tile(ind, order+1))
            d1 = 2*base/(hi-lo)
            first.extend(d1.ravel())
            second.extend((d1@d1).ravel())
        self.x = np.concatenate(x)
        n = len(self.x)
        self.d1 = csr_matrix((first, (rows, cols)), shape=(n, n))
        self.d2 = csr_matrix((second, (rows, cols)), shape=(n, n))
        self.starts = np.arange(0, n, order+1)
        self.ends = self.starts+order
        self.active = np.ones(n, dtype=bool)
        self.active[self.starts[1:]] = False
        self.active[self.ends] = False
        self.active_idx = np.flatnonzero(self.active)


@dataclass
class Solution:
    mesh: Mesh
    values: np.ndarray
    k: float
    newton_steps: int
    newton_residual: float
    coordinate: str = "log_plus"

    def __post_init__(self):
        m = self.mesh
        n = m.order+1
        # Polynomial coefficients of the collocation fields and their two derivatives.
        vectors = np.concatenate((self.values, m.d1@self.values, m.d2@self.values), axis=1)
        vectors = vectors.reshape(m.nel, n, 15).transpose(1, 0, 2).reshape(n, -1)
        self.polys = solve(m.vander, vectors, check_finite=False).reshape(n, m.nel, 15)

    def sample(self, xs, second=False):
        xs = np.atleast_1d(xs)
        m = self.mesh
        ind = np.clip(np.searchsorted(m.bounds, xs, side="right")-1, 0, m.nel-1)
        loc = 2*(xs-m.bounds[ind])/(m.bounds[ind+1]-m.bounds[ind])-1
        data = np.empty((len(xs), 15))
        for j in np.unique(ind):
            mask = ind == j
            data[mask] = chebval(loc[mask], self.polys[:, j]).T
        if second:
            return data[:, :5], data[:, 5:10], data[:, 10:]
        return data[:, :5], data[:, 5:10]

    def from_logu(self, logu):
        if self.k == 0 or self.coordinate == "logu":
            return self.sample(logu)
        return self.sample(np.logaddexp(np.asarray(logu)-np.log(self.k), 0)-np.log(2))


def coefficients(x, k, coordinate="log_plus"):
    """Coefficients a*q_xx+b*q_x and d=u/(du/dx) in the constraint."""
    if k == 0:
        return np.ones_like(x), np.ones_like(x), np.ones_like(x)
    if coordinate == "logu":
        factor = 2*(np.log(k)-x)
        return -np.expm1(factor), 1+np.exp(factor), np.ones_like(x)
    a = -np.expm1(-x)
    return a, np.ones_like(x), (a+1)/2


class RadialProblem:
    def __init__(self, geometry, source, k, order=12, width=1.5, depth=105,
                 bounds=None, coordinate="log_plus"):
        self.model, self.source, self.k = geometry, np.r_[0., source], k
        self.coordinate = coordinate
        if bounds is None:
            lo, end = -depth, 0
            if k > 0:
                lo, end = ((np.log(k), 0) if coordinate == "logu"
                           else (0, np.log1p(k)-np.log(2*k)))
            bounds = np.linspace(lo, end, int(np.ceil((end-lo)/width))+1)
        m = self.mesh = Mesh(bounds, order)
        self.a, self.b, self.d = coefficients(m.x, k, coordinate)
        a = self.a
        n = len(m.x)
        e = m.active.astype(float)
        if k == 0:
            e[0] = 0
        linear = row_scale(e*a, m.d2)+row_scale(np.r_[self.b[0], e[1:]*self.b[1:]], m.d1)
        linear = linear.tolil()
        for i, j in zip(m.starts[1:], m.ends[:-1]):
            linear[i, i], linear[i, j] = 1, -1
            linear[j] = m.d1[j]-m.d1[i]
        linear[-1, -1] = 1
        self.linear = linear.tocsr()
        self.lin_blocks = kron(self.linear, eye(5, format="csr"), format="csc")
        self.rates = np.r_[1., geometry.c]
        self.nonlin = m.active_idx if k else m.active_idx[1:]
        idx = self.nonlin*5
        self.j_rows = (idx[:, None, None]+np.arange(5)[None, :, None]
                       +np.zeros((1, 1, 5), dtype=int)).ravel()
        self.j_cols = (idx[:, None, None]+np.arange(5)[None, None, :]
                       +np.zeros((1, 5, 1), dtype=int)).ravel()
        self.shape = (5*n, 5*n)

    def residual(self, y):
        velocity = self.mesh.d1@y
        idx = self.nonlin
        inner = self.model.source_rhs(y[idx], velocity[idx], self.a[idx])
        defect = self.linear@y
        defect[idx] -= inner
        if self.k == 0:
            defect[0] -= self.rates*y[0]
        defect[-1] -= self.source
        return defect, velocity

    def jacobian(self, y, velocity):
        idx = self.nonlin
        q, v = y[idx].astype(complex), velocity[idx].astype(complex)
        jy = np.zeros((len(idx), 5, 5))
        jv = np.zeros_like(jy)
        h = 1e-26
        for i in range(5):
            q[:, i] += 1j*h
            jy[:, :, i] = self.model.source_rhs(q, v, self.a[idx]).imag/h
            q[:, i] -= 1j*h
        for i in range(1, 5):
            v[:, i] += 1j*h
            jv[:, :, i] = self.model.source_rhs(q, v, self.a[idx]).imag/h
            v[:, i] -= 1j*h
        s = self.shape
        j1 = csr_matrix((jy.ravel(), (self.j_rows, self.j_cols)), shape=s)
        j2 = csr_matrix((jv.ravel(), (self.j_rows, self.j_cols)), shape=s)
        if self.k == 0:
            j1 += csr_matrix((self.rates, (np.arange(5), np.arange(5))), shape=s)
        velocity_operator = kron(self.mesh.d1, eye(5, format="csr"), format="csr")
        return (self.lin_blocks-j1-j2@velocity_operator).tocsc()

    def solve(self, ext=None):
        x, k = self.mesh.x, self.k
        if ext is None:
            y = self.source[None, :]*np.exp(x[:, None]*self.rates)
        else:
            logu = x if self.coordinate == "logu" else np.log(k)+x+np.log(2-np.exp(-x))
            y, _ = ext.sample(logu)
        for step in range(16):
            residual, velocity = self.residual(y)
            factor = splu(self.jacobian(y, velocity))
            dy = factor.solve(-residual.ravel()).reshape(y.shape)
            y += dy
            if step >= 2 and np.max(abs(dy)) < 8e-14:
                break
        else:
            raise RuntimeError(f"Newton failed at k={k}: correction {np.max(abs(dy)):.2e}")
        rho = np.max(abs(self.residual(y)[0]))
        if rho > 1e-9 or not np.isfinite(rho):
            raise RuntimeError(f"Collocation residual {rho:.2e} at k={k}")
        return Solution(self.mesh, y, k, step+1, float(rho), self.coordinate)


def metric_dot(g, one, two):
    return np.einsum("nij,nai,naj->n", g, one.reshape(-1, 2, 2), two.reshape(-1, 2, 2))


def kinetic(model, delta, vel):
    _, g = model.metric(delta[:, 1:]@model.frame.T)
    vel_phi = vel[:, 1:]@model.frame.T
    return vel[:, 0]**2+metric_dot(g, vel_phi, vel_phi)


def diagnostics(model, sol):
    lo, hi = sol.mesh.bounds[:-1, None], sol.mesh.bounds[1:, None]
    x = (lo+(hi-lo)*np.array([0., .09, .31, .61, .82, 1.])).ravel()
    q, qs, qss = sol.sample(x, second=True)
    a, b, d = coefficients(x, sol.k, sol.coordinate)
    delta = q[:, 1:]@model.frame.T
    vol, g = model.metric(delta)
    ki = kinetic(model, q, qs)
    rhs = model.source_rhs(q, qs, a)
    constraint = rhs[:, 0]-2*d*qs[:, 0]+a*ki
    focusing = qss[:, 0]-qs[:, 0]+ki
    defect = a[:, None]*qss+b[:, None]*qs-rhs
    return dict(max_constraint=float(np.max(abs(constraint))),
                max_focusing=float(np.max(abs(focusing))),
                max_field_defect=float(np.max(abs(defect))),
                min_volume=float(np.min(vol)),
                min_metric_eigenvalue=float(np.min(np.linalg.eigvalsh(g))),
                min_y=float(np.min(delta[:, 2:]+model.point[2:])))


def extremal_observables(model, solution):
    c = model.c[0]
    x = np.linspace(-78., -32., 461)
    q, qs = solution.sample(x)
    zlog = x-q[:, 0]
    log_r = x-np.log1p(-np.exp(x))
    kinetic_s = kinetic(model, q, qs)-qs[:, 0]**2
    log_tidal = np.log(kinetic_s)+4*np.log1p(-np.exp(x))-2*x
    raw_a = q[:, 1]*np.exp(-c*zlog)
    estimates, slopes = [], []
    for left, right in [(36, 48), (44, 58), (50, 64), (53, 65), (62, 75)]:
        sel = (-log_r >= left) & (-log_r <= right)
        t = np.exp(c*zlog[sel])
        mat = np.column_stack((np.ones(len(t)), t, t**2, t**3))
        a = np.linalg.lstsq(mat/np.linalg.norm(mat, axis=0), raw_a[sel], rcond=None)[0][0]
        estimates.append(float(a/np.linalg.norm(mat[:, 0])))
        slope = np.polyfit(log_r[sel], log_tidal[sel], 1)[0]
        slopes.append(dict(window_s=[left, right], slope=float(slope), c=float(1+slope/2)))
    _, outer = solution.sample(0)
    return dict(A=estimates[-2], amplitude_estimates=estimates, tidal=slopes,
                mass_over_Q=float(1-outer[0, 0])), np.column_stack((x, log_r, zlog, q,
                qs, log_tidal, raw_a))


def family_direction(model):
    # Quadratic extremal matching contaminates the slow projection even for
    # two fast sources. Use the largest-magnitude fast-subspace eigenvector.
    c = model.c
    def response(e):
        h = 1e-4
        q = np.column_stack((np.zeros(2), np.stack((h*e, -h*e))))
        vel = q*np.r_[1., c]
        return model.source_rhs(q, vel, np.ones(2))[:, 1].sum()/(2*h*h)

    b = np.empty((4, 4))
    eye4 = np.eye(4)
    for i in range(4):
        b[i, i] = response(eye4[i])
        for j in range(i):
            b[i, j] = b[j, i] = response(eye4[i]+eye4[j])/2-(b[i, i]+b[j, j])/2
    power = c[:, None]+c
    quad = -b/((power-c[0])*(power+c[0]+1))
    # Convert the quadratic boundary map to the exponential-map source chart.
    def conn(e):
        g = model.connection(np.zeros((1, 4)), (model.frame@e)[None, :])[0]
        return -.5*(model.inverse@g)[0]
    for i in range(4):
        quad[i, i] += conn(eye4[i])
        for j in range(i):
            delta = (conn(eye4[i]+eye4[j])-conn(eye4[i])-conn(eye4[j]))/2
            quad[i, j] += delta
            quad[j, i] += delta
    eig, e = np.linalg.eigh(quad[1:, 1:])
    j = int(np.argmax(abs(eig)))
    fast = e[:, j]*np.sign(max(e[:, j], key=abs))
    slow = .05
    v = np.r_[np.copysign(slow, eig[j]), np.sqrt(1-slow**2)*fast]
    return v, quad


def exp_source(model, tangent):
    def rhs(t, state):
        acc = -model.connection(state[None, :4], state[None, 4:])[0]
        return np.r_[state[4:], acc]
    sol = solve_ivp(rhs, (0., 1.), np.r_[np.zeros(4), model.frame@tangent],
                    method="DOP853", rtol=3e-14, atol=3e-16)
    if not sol.success:
        raise RuntimeError(sol.message)
    return model.inverse@sol.y[:4, -1]


def log_source(model, source):
    out = root(lambda tangent: exp_source(model, tangent)-source, source, tol=1e-11)
    if np.max(abs(out.fun)) > 3e-14:
        raise RuntimeError("Could not invert the target exponential map")
    return out.x
