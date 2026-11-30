"""Exact original complex-Z potential checks at axion-shifted endpoints."""

from itertools import combinations

import sympy as sp

from exact_model import B, D, E, ELL, N, Y, potential_jet


def check(ell, e, axions, hess, G):
    y0 = sp.Matrix([1, ell, 0, 0, 0, 0, 0, 0])
    x0 = sp.Matrix([0, axions[0], 0, 0, *axions[1:]])
    t0 = x0+sp.I*y0
    B0 = B.subs(dict(zip(Y, y0)))
    D0 = D.subs(dict(zip(Y, y0)))
    assert D0 == ell**2 and G[:N, :N].inv() == -4*D0*B0.inv()+2*y0*y0.T
    d = [m.subs(dict(zip(E, e))) for m in
         [B.diff(y) for y in Y]]
    g0 = G[:N, :N]
    g0inv = g0.inv()
    w0 = 2*(t0[2]+t0[0]*t0[3])
    assert w0 == 0

    def mv_conv(a, b, k):
        return sum((a[j]*b[k-j] for j in range(k+1)), a[0]*b[0]*0)

    def direct(direction, order):
        """Original V via the inverse-metric jet, with no inverse-B V formula."""
        x, y = direction[:N, 0], direction[N:, 0]
        t1 = x+sp.I*y
        B1 = sum((y1*m for y1, m in zip(y, d)), sp.zeros(N))
        dw0 = B0*y0/2
        dv = [D0, dw0.dot(y), y.dot(B0*y)/2, y.dot(B1*y)/6]
        dD = [dw0, B0*y, B1*y/2, sp.zeros(N, 1)]
        dv_inv = [1/D0]
        for k in range(1, order+1):
            dv_inv.append(-sum(dv[j]*dv_inv[k-j] for j in range(1, k+1))/D0)
        L = [mv_conv(dD, dv_inv, k)/2 for k in range(order+1)]
        metric = [mv_conv(L, [v.T for v in L], k)
                  - (B0*dv_inv[k]+(B1*dv_inv[k-1] if k else sp.zeros(N)))/4
                  for k in range(order+1)]
        assert metric[0] == g0
        w = [w0, 2*(t1[2]+t0[0]*t1[3]+t0[3]*t1[0]), 2*t1[0]*t1[3], 0]
        a = [sp.Matrix([2*t0[3],0,2,2*t0[0],0,0,0,0]),
             sp.Matrix([2*t1[3],0,0,2*t1[0],0,0,0,0]),
             sp.zeros(N, 1), sp.zeros(N, 1)]
        a = [a[k]+sp.I*mv_conv(L, w, k) for k in range(order+1)]
        raised = []
        for k in range(order+1):
            rhs = a[k]-sum((metric[j]*raised[k-j] for j in range(1, k+1)),
                           sp.zeros(N, 1))
            raised.append((g0inv*rhs).applyfunc(sp.expand))
        vv = [sum(sp.conjugate(w[j])*w[k-j]+a[j].conjugate().dot(raised[k-j])
                  for j in range(k+1)).expand() for k in range(order+1)]
        return [sp.expand(mv_conv(vv, dv_inv, k)/8) for k in range(order+1)]

    basis = [sp.eye(2*N)[:, i] for i in range(2*N)]
    for i in range(2*N):
        assert direct(basis[i], 2) == [2, 0, hess[i, i]/2]
    for i, j in combinations(range(2*N), 2):
        assert direct(basis[i]+basis[j], 2) == [2, 0, (hess[i, i]+hess[j, j])/2+hess[i, j]]
    jet = potential_jet()
    for index in range(3):
        direction = sp.Matrix([(i*i+3*index*i+index) % 11 - 5 for i in range(2*N)])
        reference = sum(
            jet.ring.domain.to_sympy(val)*sp.prod(direction[i]**k for i, k in enumerate(key))
            for key, val in jet.items() if sum(key) == 3
        ).subs({ELL: ell, **dict(zip(E, e))})
        assert direct(direction, 3)[3] == reference
