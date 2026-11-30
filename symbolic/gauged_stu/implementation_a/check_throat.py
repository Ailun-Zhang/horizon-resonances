"""Independent numerical fluctuation and horizon checks. Run with python -B check_throat.py.

The input is the four-dimensional mixed-frame gauge action. This file imports
no functions or mass matrices from verify_stu.py. The RN transfer problems
start with the identity fundamental matrix and use no indicial data.
"""
import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp


mp.mp.dps = 80
t = mp.mpf(1)/16


def potentials(fields, Q, P):
    """Return U and V from the undiagonalized kinetic and theta couplings."""
    phi, x = fields[:3], fields[3:]
    y1,y2,y3 = map(mp.exp,phi)
    x1,x2,x3 = x
    B = mp.matrix([[1,x3,x2,-x2*x3],[0,1,0,-x2],[0,0,1,-x3],[0,0,0,1]])
    D = mp.diag([y2*y3/y1, y2/(y1*y3), y3/(y1*y2), 1/(y1*y2*y3)])
    K = B.T*D*B
    pm = mp.matrix([P[1],-Q[2],-Q[3],P[0]])
    qm = mp.matrix([Q[1],P[2],P[3],Q[0]])
    shift = qm + x1*mp.matrix(list(reversed(list(pm))))
    V = (mp.fdot(pm,K*pm)+mp.fdot(shift,mp.lu_solve(K,shift)))/4
    U = -t*sum(2*mp.cosh(a)+b*b*mp.exp(a) for a,b in zip(phi,x))
    return U,V


def derivatives(fields, Q, P, coefficients):
    def potential(*values):
        U,V = potentials(values,Q,P)
        return coefficients[0]*U+coefficients[1]*V

    def derivative(indices):
        order = tuple(indices.count(i) for i in range(6))
        return mp.diff(potential,tuple(fields),order)

    grad = np.array([float(derivative([i])) for i in range(6)])
    frame = [1]*3+[mp.exp(-a) for a in fields[:3]]
    hessian = np.zeros((6,6))
    for i in range(6):
        for j in range(i+1):
            hessian[i,j] = hessian[j,i] = float(frame[i]*frame[j]*derivative([i,j]))
    # This routine is used only for potentials stationary at the evaluation point.
    assert max(abs(grad))<1e-65
    return hessian


def transfer(mass_and_damping):
    def rhs(s, flattened):
        phi, momentum = np.split(flattened.reshape(12,12),2)
        mass,damping = mass_and_damping(s)
        return np.vstack((momentum, mass@phi-damping*momentum)).reshape(-1)

    end = np.log(2.0)
    ivp = solve_ivp(rhs,(0.0,end),np.eye(12).ravel(),
                    method="DOP853",rtol=4e-14,atol=1e-15)
    assert ivp.success
    eig = np.linalg.eigvals(ivp.y[:,-1].reshape(12,12))
    assert max(abs(eig.imag))<1e-11 and min(eig.real)>0
    powers = np.log(eig.real)/end
    larger = np.sort(powers[powers > -0.5])
    assert len(larger)==6
    return larger


def cplus(lambdas):
    return (np.sqrt(1+4*np.asarray(lambdas))-1)/2


def rn_check():
    q = mp.sqrt(1+3*t)
    Q = [-q,q,q,q]
    P = [mp.mpf(0)]*4
    origin = [mp.mpf(0)]*6
    u2 = derivatives(origin,Q,P,(1,0))
    v2 = derivatives(origin,Q,P,(0,1))
    lam = np.array([-1,-1,18,18,18,56])/11
    expected = cplus(lam)
    numerical = np.linalg.eigvalsh((2*v2+u2)/float(1+6*t))
    assert np.max(abs(numerical-lam))<5e-14
    print("RN finite-radius transfer: rho grows from epsilon to 2 epsilon.")
    print("eps          max |c_measured-c_exact|    six measured larger roots")
    tau = float(t)
    for eps in (1e-4,1e-7,1e-10,1e-12):
        def coefficients(s):
            rho = eps*np.exp(s)
            r = 1+rho
            G = 1+6*tau+4*tau*rho+tau*rho*rho
            mass = (2*v2/(r*r)+u2*r*r)/G
            damping = 1+rho*(4*tau+2*tau*rho)/G
            return mass,damping
        measured = transfer(coefficients)
        error = np.max(abs(measured-expected))
        print(f"{eps:<11.1e}  {error:<20.5e}   "+", ".join(f"{v:.12f}" for v in measured))
    assert error<2e-11
    print("RN distance of the mass spectrum to 6 =",f"{min(abs(6-numerical)):.12f}")
    # Two independent dilaton polarizations feed the third at quadratic order.
    # The quadrature imposes regularity and zero free homogeneous amplitude.
    def electric_W(a,b,c):
        Ug,Vb = potentials((a,b,c,0,0,0),Q,P)
        return Ug+2*Vb
    Lsq = 1/(1+6*t)
    lam_d = Lsq*mp.diff(electric_W,(0,0,0),(2,0,0))
    coupling = Lsq*mp.diff(electric_W,(0,0,0),(1,1,1))
    c = (mp.sqrt(1+4*lam_d)-1)/2
    def response(z):
        forcing = lambda r: coupling*r**(2*c)
        first = mp.quad(lambda r:r**(-c-1)*forcing(r),[0,z])
        second = mp.quad(lambda r:r**c*forcing(r),[0,z])
        return (z**c*first-z**(-1-c)*second)/(2*c+1)
    probes = [mp.mpf(1)/k for k in (8,16,32,64)]
    design = mp.matrix([[z**(2*c),z*z,z*z*mp.log(z)] for z in probes])
    coeffs, residual = mp.qr_solve(design,mp.matrix([response(z) for z in probes]))
    analytic = coupling/(2*c*(2*c+1)-lam_d)
    assert abs(coeffs[0]-analytic)<mp.mpf("1e-62")
    assert max(abs(coeffs[1]),abs(coeffs[2]),residual)<mp.mpf("1e-62")
    print("RN sourced dilaton: J =",mp.nstr(coupling,18),
          ", coefficient of z^(2c) =",mp.nstr(coeffs[0],20),
          ", fitted |coefficient of z^2 log z| =",mp.nstr(abs(coeffs[2]),5))


def unequal_charge_check():
    fields = [mp.log(2)]+[mp.mpf(0)]*5
    Q = [mp.sqrt(mp.mpf(5)/8)]*2+[mp.sqrt(mp.mpf(37)/16)]*2
    P = [mp.mpf(0)]*4
    W2 = derivatives(fields,Q,P,(1,2))
    U,V = potentials(fields,Q,P)
    assert abs(V+U/2-1)<mp.mpf("1e-75")
    H = W2/float(1-U)
    measured = transfer(lambda s:(H,1))
    expected = cplus(np.repeat([14/9,8/5,76/45],2))
    error = np.max(abs(measured-expected))
    assert error<2e-13
    print("Unequal-charge throat transfer roots =",
          ", ".join(f"{v:.12f}" for v in measured),f"; max error {error:.3e}")
    rotated = [mp.log(mp.mpf(26)/25),0,0,mp.mpf(9)/13,0,0]
    swapped = Q[2:]+Q[:2]
    Qd = [12*(v-w)/25 for v,w in zip(Q,swapped)]
    Pd = [(16*v+9*w)/25 for v,w in zip(Q,swapped)]
    Hd = derivatives(rotated,Qd,Pd,(1,2))/float(1-U)
    measured_d = transfer(lambda s:(Hd,1))
    assert np.max(abs(measured_d-expected))<2e-13 and np.max(abs(Hd[:3,3:]))>1e-2
    print("Eight-charge axionic sample: max exponent error",f"{np.max(abs(measured_d-expected)):.3e}",
          "; largest absolute mixed mass entry",f"{np.max(abs(Hd[:3,3:])):.8f}")
    # Evaluate the actual harmonic-function exterior, starting from the horizon radii.
    s0 = [1/mp.sqrt(2)]*2+[mp.sqrt(2)]*2
    a = [1,1,-1,-1]
    def phi(z):
        return -sum(ai*mp.log(si+z) for ai,si in zip(a,s0))/2

    A = -1/mp.sqrt(2)
    def quadratic(z):
        return (phi(z)-phi(0)-A*z)/z**2

    print("Exact exterior sampled at 80 digits:  z,  quadratic quotient,  log slope")
    for z in map(mp.mpf,("1e-4","1e-8","1e-16","1e-22")):
        B = quadratic(z)
        slope = (B-quadratic(z/2))/mp.log(2)
        print(mp.nstr(z,4),mp.nstr(B,28),mp.nstr(slope,10))
    assert abs(B-mp.mpf(3)/4)<mp.mpf("1e-21") and abs(slope)<mp.mpf("1e-21")


if __name__ == "__main__":
    rn_check()
    unequal_charge_check()
