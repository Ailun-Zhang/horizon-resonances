"""Nonlinear check: integrate the full 12-scalar extremal flow (paper eq. (A.2)) outward from the horizon,
starting on the LINEAR stable plane only, and read off the z^2 log z coefficient of y^b.
Prediction: y^b = (y^m)^2 [const + (7+4 sqrt3) eta/(10 l) * ln y^m] + ..."""
import sys, mpmath as mp
mp.mp.dps = 30
lam, mu = mp.sqrt(6), mp.sqrt(2)
eta = mp.mpf(sys.argv[1]) if len(sys.argv) > 1 else mp.mpf(1)
ell = mp.mpf(sys.argv[2]) if len(sys.argv) > 2 else mp.mpf(1)
mode = sys.argv[3] if len(sys.argv) > 3 else 'pure'
def Dfun(y):
    s, l, u, v, b, m = y
    return s*(l*l-u*u-v*v) - l*(b*b+m*m) + u*(lam*b*b+mu*m*m) + eta*b*m*m
def Dgrad(y):
    s, l, u, v, b, m = y
    return [l*l-u*u-v*v, 2*s*l-(b*b+m*m), -2*s*u+lam*b*b+mu*m*m, -2*s*v, -2*l*b+2*lam*u*b+eta*m*m, -2*l*m+2*mu*u*m+2*eta*b*m]
def Bmat(y):
    s, l, u, v, b, m = y
    return mp.matrix([[0, 2*l, -2*u, -2*v, 0, 0], [2*l, 2*s, 0, 0, -2*b, -2*m], [-2*u, 0, -2*s, 0, 2*lam*b, 2*mu*m],
                      [-2*v, 0, 0, -2*s, 0, 0], [0, -2*b, 2*lam*b, 0, -2*l+2*lam*u, 2*eta*m], [0, -2*m, 2*mu*m, 0, 2*eta*m, -2*l+2*mu*u+2*eta*b]])
def ginv(y):
    Dv = Dfun(y); Bi = mp.inverse(Bmat(y))
    return mp.matrix(6, 6, ) if False else (-4*Dv*Bi + 2*mp.matrix(y)*mp.matrix(y).T)
def V(phi):
    x, y = phi[:6], phi[6:]
    t = [mp.mpc(x[i], y[i]) for i in range(6)]
    W = 2*t[2] + 2*t[0]*t[3]
    Wa = [2*t[3], 0, 2, 2*t[0], 0, 0]
    Dv = Dfun(y); Dg = Dgrad(y)
    DW = [Wa[a] + 1j*Dg[a]/(2*Dv)*W for a in range(6)]
    gi = ginv(y)
    tot = abs(W)**2
    for a in range(6):
        for c in range(6):
            tot += gi[a, c]*(DW[a]*mp.conj(DW[c])).real
    return tot/(8*Dv)
hfd = mp.mpf(10)**(-10)
def gradV(phi):
    g = []
    for i in range(12):
        pp = list(phi); pm = list(phi); pp[i] += hfd; pm[i] -= hfd
        g.append((V(pp)-V(pm))/(2*hfd))
    return g
def rhs(state):
    phi, pi = state[:12], state[12:]
    y = phi[6:]
    gi = ginv(y)
    Gp = [sum(gi[a, c]*pi[c] for c in range(6)) for a in range(6)] + [sum(gi[a, c]*pi[6+c] for c in range(6)) for a in range(6)]
    p2 = sum(Gp[i]*pi[i] for i in range(12))
    h = mp.sqrt(V(phi) - p2)
    gV = gradV(phi)
    dpi = [h*pi[i] - gV[i]/2 for i in range(12)]
    for a in range(6):   # 1/2 d_{y^a} G^{jk} pi_j pi_k
        yp = list(y); ym = list(y); yp[a] += hfd; ym[a] -= hfd
        dgi = (ginv(yp) - ginv(ym))/(2*hfd)
        dpi[6+a] += sum(dgi[b, c]*(pi[b]*pi[c] + pi[6+b]*pi[6+c]) for b in range(6) for c in range(6))/2
    return [-z for z in Gp] + dpi
def rk4(state, dt):
    k1 = rhs(state); k2 = rhs([s + dt/2*k for s, k in zip(state, k1)])
    k3 = rhs([s + dt/2*k for s, k in zip(state, k2)]); k4 = rhs([s + dt*k for s, k in zip(state, k3)])
    return [s + dt/6*(a+2*b+2*c+d) for s, a, b, c, d in zip(state, k1, k2, k3, k4)]
# endpoint and linear stable data: pi = Q c G dphi
phi0 = [mp.mpf(0)]*6 + [mp.mpf(1), ell, 0, 0, 0, 0]
Q = mp.sqrt(2)
gdiag = [mp.mpf(1)/4, 1/(2*ell**2), 1/(2*ell**2), 1/(2*ell**2), 1/(2*ell), 1/(2*ell)]
eps = mp.mpf(10)**(-6)
dphi = [mp.mpf(0)]*12
dphi[11] = eps*mp.sqrt(2*ell)                # unit e_m amplitude eps
if mode == 'generic':                        # add other slow amplitudes (unit-frame) of the same size
    for i, a in [(0, 0.7), (2, -0.5), (3, 0.9), (6, 0.6), (8, 1.1), (9, -0.8)]:
        dphi[i] = eps*a/mp.sqrt(gdiag[i % 6])
state = [phi0[i] + dphi[i] for i in range(12)] + [Q*1*gdiag[i % 6]*dphi[i] for i in range(12)]
dt = -mp.mpf('0.01'); rows = []; sig = mp.mpf(0)
nsteps = int(float(mp.log(10**4)/Q/abs(dt)))
for n in range(nsteps+1):
    if n % 25 == 0:
        ym_, yb_ = state[11], state[10]
        rows.append((sig, ym_, yb_, state[7]-ell))
    state = rk4(state, dt); sig += dt
print(f'eta={eta} ell={ell} mode={mode}; prediction slope = {mp.nstr((7+4*mp.sqrt(3))*eta/(10*ell), 12)}')
print('   ln(y^m)      y^b/(y^m)^2      local slope d[y^b/ym^2]/d ln ym     delta ell/(ym^2)')
for i in range(1, len(rows)):
    r0, r1 = rows[i-1], rows[i]
    f0, f1 = r0[2]/r0[1]**2, r1[2]/r1[1]**2
    sl = (f1-f0)/(mp.log(r1[1])-mp.log(r0[1]))
    if i % 3 == 0: print('  ', mp.nstr(mp.log(r1[1]), 6), mp.nstr(f1, 10), mp.nstr(sl, 10), mp.nstr(r1[3]/r1[1]**2, 8))
