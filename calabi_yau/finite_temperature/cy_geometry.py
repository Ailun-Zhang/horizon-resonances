"""Classical two-modulus special geometry in an attractor eigenframe."""

from itertools import product
from math import comb
from pathlib import Path
import json

import mpmath as mp
import numpy as np
import sympy as sp


MODELS = {
    "18-U": ((9, 3, 1, 0), (0, -252, -288, -4, 48, -42), 6, "degree18",
             (-1.779866, 6.652279, 3.594352, 4.129435)),
    "B-U": ((0, 3, 3, 0), (-5000, 600, -400, 6, 30, -20), 10, "bicubic",
            (5.007982, -5.608327, 4.911028, 3.425326)),
}
REPOSITORY = Path(__file__).resolve().parents[2]


def cubic(y, intersections):
    a, b, c, d = intersections
    y1, y2 = y
    return (a*y1**3 + 3*b*y1**2*y2 + 3*c*y1*y2**2 + d*y2**3)/6


def polynomials(intersections, charges):
    """V = numerator/denominator, in the F.1 charge ordering."""
    z = sp.symbols("x1 x2 y1 y2")
    x, y = sp.Matrix(z[:2]), sp.Matrix(z[2:])
    q0, q1, q2, p0, p1, p2 = charges
    q, p = sp.Matrix([q1, q2]), sp.Matrix([p1, p2])
    volume, vx = cubic(y, intersections), cubic(x, intersections)
    da = sp.Matrix([sp.diff(volume, j) for j in y])
    dxa = sp.Matrix([sp.diff(vx, j) for j in x])
    b = sp.hessian(volume, y)
    pd = p-p0*x
    qd = q+sp.hessian(vx, x)*p-p0*dxa
    q0d = q0+q.dot(x)+p.dot(dxa)-p0*vx
    numerator = (b.det()*(2*q0d**2+qd.dot(y)**2+2*pd.dot(da)**2
                          + 2*p0**2*volume**2-2*volume*pd.dot(b*pd))
                 - 2*volume*qd.dot(b.adjugate()*qd))
    denominator = 4*volume*b.det()
    metric = (da*da.T/volume**2-b/volume)/4
    return z, sp.Poly(numerator, z), sp.Poly(denominator, z), metric


def shift(poly, point):
    """Polynomial coefficients in increments about point, in mp arithmetic."""
    out = {}
    powers = [[p**j for j in range(poly.total_degree()+1)] for p in point]
    for exps, coefficient in poly.terms():
        coefficient = mp.mpf(int(coefficient.p))/int(coefficient.q)
        factors = [[comb(n, j)*powers[i][n-j] for j in range(n+1)]
                   for i, n in enumerate(exps)]
        for index in product(*(range(n+1) for n in exps)):
            value = coefficient*mp.fprod(f[j] for f, j in zip(factors, index))
            out[index] = out.get(index, 0) + value
    return out


def derivative(poly, index):
    out = {}
    for exp, coefficient in poly.items():
        if exp[index]:
            other = list(exp)
            other[index] -= 1
            out[tuple(other)] = coefficient*exp[index]
    return out


class Geometry:
    def __init__(self, model, dps=65):
        self.model = model
        self.intersections, self.charges, self.dilation, stem, guess = MODELS[model]
        self.stem = stem
        self.tensor = np.array([self.intersections[i+j+k]
                                for i, j, k in product(range(2), repeat=3)]).reshape(2, 2, 2)
        z, num, den, g = polynomials(self.intersections, self.charges)
        with mp.workdps(dps):
            potential = num.as_expr()/den.as_expr()
            vg = [sp.diff(potential, j) for j in z]
            grad = sp.lambdify(z, sp.Matrix(vg), "mpmath", cse=True)
            hess = sp.lambdify(z, sp.Matrix(vg).jacobian(z), "mpmath", cse=True)
            self.mp_vg = sp.lambdify(z, [potential, *vg], "mpmath", cse=True)
            dyg = [g.diff(yj) for yj in z[2:]]
            self.mp_metric = sp.lambdify(z[2:], [*list(g), *list(dyg[0]), *list(dyg[1])],
                                        "mpmath", cse=True)
            pm = mp.findroot(grad, [mp.mpf(str(t)) for t in guess],
                             J=hess, tol=mp.mpf("1e-110"), verify=False)
            vstar = sp.lambdify(z, potential, "mpmath", cse=True)(*pm)
            gm = sp.lambdify(z[2:], sp.diag(g, g), "mpmath", cse=True)(*pm[2:])
            li = mp.cholesky(gm)**-1
            hs, eig = mp.eigsy(li*hess(*pm)*li.T/(2*vstar))
            frame = li.T*eig
            # Fix signs reproducibly with the public slow eigenvector positive on
            # the generic source. The largest-coordinate rule fixes the other signs.
            repo_flow = REPOSITORY / f"calabi_yau/survey/flows/{stem}_exteriors.json"
            with repo_flow.open(encoding="utf-8") as stream:
                public = json.load(stream)
            self.generic_undilated = np.asarray(public["infinity_moduli"])
            self.generic = self.dilation*self.generic_undilated
            zinf = mp.matrix([self.dilation*mp.mpf(str(t)) for t in self.generic_undilated])
            for j in range(4):
                sign_by = ((frame[:, j].T*gm*(zinf-pm))[0] if j == 0 else
                           max(frame[:, j], key=abs))
                if sign_by < 0:
                    frame[:, j] *= -1
            self.mp_point, self.mp_frame, self.mp_Vstar = pm, frame, vstar
            self.mp_c = [(mp.sqrt(1+4*h)-1)/2 for h in hs]
            self.point = np.asarray(list(pm), dtype=float)
            self.frame = np.asarray(frame.tolist(), dtype=float)
            self.inverse = np.asarray((frame.T*gm).tolist(), dtype=float)
            self.c = np.asarray(self.mp_c, dtype=float)
            self.Q = float(mp.sqrt(vstar))
            self.volume_star = float(cubic(pm[2:], self.intersections))
            self.stationarity = float(mp.norm(grad(*pm))/vstar)
            n, d = shift(num, pm), shift(den, pm)
            nz, dz = (0, 0, 0, 0), d[(0, 0, 0, 0)]
            self.nmp = {e: (n.get(e, 0)/vstar-d.get(e, 0))/dz
                        for e in n.keys() | d.keys() if sum(e) > 1}
            self.dmp = {e: coef/dz for e, coef in d.items()}
            assert abs(n[nz]/(vstar*dz)-1) < mp.mpf("1e-48")
            coeffs = [self.nmp, self.dmp]
            coeffs += [derivative(p, i) for p in coeffs[:2] for i in range(4)]
            self.upper = [(i, j) for i in range(4) for j in range(i, 4)]
            coeffs += [derivative(derivative(p, i), j)
                       for p in coeffs[:2] for i, j in self.upper]
            self.exponents = np.array(sorted(set().union(*(p.keys() for p in coeffs))))
            self.degree = int(self.exponents.max())
            self.coeffs = np.array([[p.get(tuple(e), 0) for p in coeffs]
                                    for e in self.exponents], dtype=float)

    def potential(self, delta, hessian=False):
        """v-1, raw-coordinate gradient, optional Hessian. delta=(phi-p)."""
        powers = np.empty((len(delta), self.degree+1, 4), dtype=delta.dtype)
        powers[:, 0] = 1
        for j in range(1, self.degree+1):
            powers[:, j] = powers[:, j-1]*delta
        e = self.exponents
        monomials = (powers[:, e[:, 0], 0]*powers[:, e[:, 1], 1]
                     * powers[:, e[:, 2], 2]*powers[:, e[:, 3], 3])
        n, d, *rest = (monomials @ self.coeffs[:, :(-20 if not hessian else None)]).T
        v = n/d
        nd = np.stack(rest[:4], axis=1)
        dd = np.stack(rest[4:8], axis=1)
        vg = (nd-v[:, None]*dd)/d[:, None]
        if not hessian:
            return v, vg
        n2, d2 = np.stack(rest[8:18], axis=1), np.stack(rest[18:28], axis=1)
        ij, ji = np.array(self.upper).T
        upper = (n2-v[:, None]*d2-vg[:, ij]*dd[:, ji]-vg[:, ji]*dd[:, ij])/d[:, None]
        hess = np.empty((len(delta), 4, 4), dtype=delta.dtype)
        hess[:, ij, ji] = hess[:, ji, ij] = upper
        return v, vg, hess

    def metric(self, delta, gradient=False):
        y = self.point[2:]+delta[:, 2:]
        b = np.einsum("ijk,nk->nij", self.tensor, y)
        da = np.einsum("nij,nj->ni", b, y)/2
        volume = np.einsum("ni,ni->n", da, y)/3
        l = da/(2*volume[:, None])
        lower = b/(4*volume[:, None, None])
        g = l[:, :, None]*l[:, None, :]-lower
        if not gradient:
            return volume, g
        return volume, g, l, lower, b, da

    def metric_direction(self, delta, direction, second=False):
        volume, g, l, lower, b, da = self.metric(delta, gradient=True)
        dy = direction[:, 2:]
        db = np.einsum("ijk,nk->nij", self.tensor, dy)
        dda = np.einsum("nij,nj->ni", b, dy)
        dv = np.einsum("ni,ni->n", da, dy)/volume
        raw_dl = dda/(2*volume[:, None])
        raw_dlower = db/(4*volume[:, None, None])
        dl = raw_dl-l*dv[:, None]
        dlow = raw_dlower-lower*dv[:, None, None]
        dg = dl[:, :, None]*l[:, None, :]+l[:, :, None]*dl[:, None, :]-dlow
        if not second:
            return volume, g, dg
        d2v = np.einsum("ni,ni->n", dda, dy)/volume
        scale = 2*dv**2-d2v
        d2l = (np.einsum("nij,nj->ni", db, dy)/(2*volume[:, None])
               -2*raw_dl*dv[:, None]+l*scale[:, None])
        d2low = -2*raw_dlower*dv[:, None, None]+lower*scale[:, None, None]
        d2g = (d2l[:, :, None]*l[:, None, :]+l[:, :, None]*d2l[:, None, :]
               +2*dl[:, :, None]*dl[:, None, :]-d2low)
        return volume, g, dg, d2g

    def connection_covector(self, delta, velocity):
        vel = velocity.reshape(-1, 2, 2)
        volume, g, l, lower, b, da = self.metric(delta, gradient=True)
        dlog = da/volume[:, None]
        dl = b/(2*volume[:, None, None])-l[:, :, None]*dlog[:, None, :]
        dlow = (self.tensor[None, :, :, :]/(4*volume[:, None, None, None])
                - lower[:, :, :, None]*dlog[:, None, None, :])
        dg = l[:, :, None, None]*dl[:, None, :, :]+dl[:, :, None, :]*l[:, None, :, None]-dlow
        dvelg = np.einsum("nijk,nk->nij", dg, vel[:, 1])
        conn_cov = np.einsum("nij,naj->nai", dvelg, vel)
        conn_cov[:, 1] -= np.einsum("nijk,nai,naj->nk", dg, vel, vel)/2
        return g, conn_cov

    def connection(self, delta, velocity):
        g, cov = self.connection_covector(delta, velocity)
        return np.linalg.solve(g, cov.transpose(0, 2, 1)).transpose(0, 2, 1).reshape(-1, 4)

    def source_rhs(self, q, qs, a):
        """RHS for a*q_ss+q_s, with q=(log(g_radial), scalar modes)."""
        ell, delta = q[:, 0], q[:, 1:]@self.frame.T
        vel = qs[:, 1:]@self.frame.T
        v, vg = self.potential(delta)
        g, conn_cov = self.connection_covector(delta, vel)
        scale = np.exp(-2*ell)
        cov = scale[:, None, None]*vg.reshape(-1, 2, 2)/2-a[:, None, None]*conn_cov
        grad = np.linalg.solve(g, cov.transpose(0, 2, 1)).transpose(0, 2, 1)
        return np.column_stack((-np.expm1(-2*ell)-scale*v,
                                grad.reshape(-1, 4)@self.inverse.T))

    def potential_from_sections(self, point):
        """Independent complex periods W=qX-pF and Kähler covariant derivatives."""
        x, y = [list(point[i:i+2]) for i in (0, 2)]
        t = [a+mp.j*b for a, b in zip(x, y)]
        q0, q1, q2, p0, p1, p2 = self.charges
        tensor = self.tensor
        b = lambda v: mp.matrix([[sum(int(tensor[i, j, k])*v[k] for k in range(2))
                                  for j in range(2)] for i in range(2)])
        dt, dy = b(t)*mp.matrix(t)/2, b(y)*mp.matrix(y)/2
        vol = cubic(y, self.intersections)
        w = q0+q1*t[0]+q2*t[1]-p0*cubic(t, self.intersections)+p1*dt[0]+p2*dt[1]
        dw = mp.matrix([q1, q2])-p0*dt+b(t)*mp.matrix([p1, p2])+mp.j*dy*w/(2*vol)
        g = (dy*dy.T/vol**2-b(y)/vol)/4
        return mp.re(abs(w)**2+(dw.H*(g**-1)*dw)[0])/(8*vol)
