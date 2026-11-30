"""Full constrained outward extremal flow as a function of rho = log(r/R)."""

from itertools import permutations

import numpy as np

from exact_model import CUBIC_VALUES, E, N


SLOW = np.array([0, 2, 3, 8, 10, 11, 14, 15])
FAST = np.array([12, 13])
FLAT = np.array([1, 4, 5, 6, 7, 9])
MASS = np.zeros(2*N)
MASS[SLOW] = 2
MASS[FAST] = 6
WEIGHT = np.where(MASS == 2, 1, 2)
IDENTITY = np.eye(N)
Q_HAT = 2*IDENTITY[2]
B_SOLVE0 = -IDENTITY[2]
Q_X = np.zeros((N, N))
Q_X[0, 3] = Q_X[3, 0] = 2
SZ, LZ, UZ, VZ = range(4)


class Flow:
    def __init__(self, ell, e):
        self.ell = ell
        self.e = e
        self.y0 = np.array([1, ell, 0, 0, 0, 0, 0, 0], dtype=float)
        self.frame = 1/np.sqrt(np.tile(
            [1/4, 1/(2*ell**2), 1/(2*ell**2), 1/(2*ell**2),
             1/(2*ell), 3/ell, 1/(2*ell), 1/ell], 2))
        tensor = np.zeros((N,N,N))
        e_sub = dict(zip(E,e))
        for i, j, k, value in CUBIC_VALUES:
            for key in set(permutations((i,j,k))):
                tensor[key] = float(value.subs(e_sub))
        self.t = tensor.reshape((N*N,N))
        self.b0 = (self.t @ self.y0).reshape((N,N))
        self.b0i = np.linalg.inv(self.b0)
        self.d0 = ell**2
        self.d10 = self.b0 @ self.y0/2
        self.g0i = np.diag(self.frame[:N]**2)

    def fields(self, q):
        """Potential, exact derivatives and inverse metric on the current point.

        q is in the linear endpoint frame, and is never formed by subtracting
        two nearby O(1) floating-point coordinates. The B solve and dV use
        the algebraically exact residual about B^{-1} qhat = -e_u at p.
        """
        x, dy = np.split(self.frame*q, 2)
        y = self.y0+dy
        s, _, u, v = y[:4]
        xs, _, xu, xv = x[:4]
        db = (self.t @ dy).reshape((N,N))
        b = self.b0+db
        bi = np.linalg.inv(b)
        db_y = db @ dy
        b0_y = self.b0 @ dy
        d_delta = self.d10 @ dy+dy @ b0_y/2+dy @ db_y/6
        d = self.d0+d_delta
        d1 = self.d10+b0_y+db_y/2
        # Form g^{-1}-g(p)^{-1} directly. In particular the l,s off-diagonal
        # in -4*D*B^{-1}+2*y*y^T vanishes at p by cancellation.
        bi_delta = -bi @ db @ self.b0i
        gi = (self.g0i-4*(d_delta*self.b0i+d*bi_delta)
              + 2*(np.outer(self.y0,dy)+np.outer(dy,self.y0)+np.outer(dy,dy)))

        aq = Q_X @ x
        a = Q_HAT+aq
        a0 = 2*(xu+xs*xv)
        a0_x = 2*(IDENTITY[2]+xv*IDENTITY[0]+xs*IDENTITY[3])
        ay = 2*(xv*s+u+xs*v)
        f = a0*a0/2+ay*ay/4+2*s*s*v*v
        delta = bi @ (aq-db @ B_SOLVE0)
        value = s-a @ (B_SOLVE0+delta)/2+f/d

        dvx = -Q_X.T @ delta+(a0*a0_x+ay*(Q_X.T @ y)/2)/d
        dvy = ((self.t @ delta).reshape((N,N)) @ (B_SOLVE0+delta/2)
               + (ay*a/2 + 4*s*v*v*IDENTITY[0]+4*s*s*v*IDENTITY[3]-f*d1/d)/d)
        return y, b, d, d1, gi, value, dvx, dvy

    def acceleration(self, q, w):
        """Return d^2q/d(rho)^2 from Eq. (A.2) on the positive root."""
        _, b, d, d1, gi, value, dvx, dvy = self.fields(q)
        wx, wy = np.split(self.frame*w, 2)
        bx, by = b @ wx, b @ wy
        dx, dy = d1 @ wx, d1 @ wy
        kin = ((dx*dx+dy*dy)/d**2-(wx @ bx+wy @ by)/d)/4

        def dg(left, b_left, b_right, d_left, d_right, contraction, tensor_right):
            return -(tensor_right @ left/d
                     -(b_left*d_right+b_right*d_left+contraction*d1)/d**2
                     +2*d1*d_left*d_right/d**3)/4

        ty = (self.t @ wy).reshape((N,N))
        tx = (self.t @ wx).reshape((N,N))
        cx = dg(wx, bx, by, dx, dy, wx @ by, ty)
        cy = (dg(wy, by, by, dy, dy, wy @ by, ty)
              - dg(wx, bx, bx, dx, dx, wx @ bx, tx))/2
        prefactor = (1+kin)/(2*value)
        return (np.concatenate((gi @ (prefactor*dvx-cx), gi @ (prefactor*dvy-cy)))
                /self.frame - (1+kin)*w)

    def quadratic_force(self, a):
        """Quadratic acceleration coefficient on a slow ray, from the full RHS.

        A symmetric local derivative and two Richardson steps set the
        finite-start data independently of the covariant tensor calculation.
        """
        values = []
        for step in (2**-9, 2**-10, 2**-11):
            q = step*a
            values.append((self.acceleration(q,q)+self.acceleration(-q,-q))/(2*step**2))
        first, second = [(4*y-x)/3 for x,y in zip(values, values[1:])]
        return (16*second-first)/15, abs(second-first)/15

    def initial(self, rho, amp, a, force, b):
        """Second-order stable-leaf jet with specified affine fast intercept."""
        small = amp*np.exp(rho)
        u = np.zeros(2*N)
        v = u.copy()
        u[SLOW] = a[SLOW]+small*force[SLOW]/4
        v[SLOW] = a[SLOW]+small*force[SLOW]/2
        u[FLAT] = force[FLAT]/6
        v[FLAT] = 2*u[FLAT]
        u[FAST] = b+rho*force[FAST]/5
        v[FAST] = 2*u[FAST]+force[FAST]/5
        return np.concatenate((u,v))

    def scaled_rhs(self, rho, state, amp):
        u, v = np.split(state, 2)
        scales = (amp*np.exp(rho))**WEIGHT
        accel = self.acceleration(u*scales, v*scales)/scales
        return np.concatenate((v-WEIGHT*u, accel-WEIGHT*v))
