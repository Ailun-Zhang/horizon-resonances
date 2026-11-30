# Part A: verify the reduced static equations on the Duff-Liu 4-charge AdS4 black hole,
# and test the linear "radius-mode forcing" formula at the extremal horizon.
# Conventions: L = R - 2 G_ij dphi dphi - f_AB F F - 2 P,  G=1/4 delta, P=-(1/l^2) sum cosh(phi_i),
# V_BH = sum_I Q_I^2 exp(-a_I.phi);  ds^2=-a^2 dt^2+dr^2/a^2+b^2 dOmega.
import mpmath as mp
mp.mp.dps = 40
aI = [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
l = mp.mpf(1)
def sol(q, mu):
    H  = lambda r: [1+qi/r for qi in q]
    Hp = lambda r: mp.fprod(H(r))
    f  = lambda r: 1 - mu/r + r**2*Hp(r)/l**2
    a2 = lambda r: f(r)/mp.sqrt(Hp(r))
    b  = lambda r: mp.sqrt(mp.sqrt(Hp(r)))*r
    phi= lambda r: [mp.mpf(1)/2*sum(aI[I][i]*mp.log(H(r)[I]) for I in range(4)) for i in range(3)]
    return a2,b,phi
def P(ph):  return -(1/l**2)*sum(mp.cosh(x) for x in ph)
def dP(ph): return [-(1/l**2)*mp.sinh(x) for x in ph]
def VBH(ph,Q2):  return sum(Q2[I]*mp.exp(-sum(aI[I][i]*ph[i] for i in range(3))) for I in range(4))
def dVBH(ph,Q2): return [sum(-aI[I][i]*Q2[I]*mp.exp(-sum(aI[I][j]*ph[j] for j in range(3))) for I in range(4)) for i in range(3)]
def residuals(q, mu, r, Q2):
    a2,b,phi = sol(q,mu)
    d = lambda F,n=1: mp.diff(F, r, n)
    ph = phi(r); php=[d(lambda x,i=i: phi(x)[i]) for i in range(3)]
    E1 = d(lambda x:a2(x)*b(x)**2,2) - (2-4*b(r)**2*P(ph))
    E2 = d(b,2)/b(r) + sum(x**2 for x in php)/4
    E3 = [d(lambda x,i=i: a2(x)*b(x)**2*mp.diff(lambda y:phi(y)[i],x)) - 2*(dVBH(ph,Q2)[i]/b(r)**2+b(r)**2*dP(ph)[i]) for i in range(3)]
    E4 = -1 + a2(r)*d(b)**2 + d(a2)*b(r)*d(b) - (a2(r)*b(r)**2*sum(x**2 for x in php)/4 - VBH(ph,Q2)/b(r)**2 - b(r)**2*P(ph))
    return E1,E2,E3,E4
# generic non-extremal test
q=[mp.mpf(x) for x in ('0.7','1.3','0.4','2.1')]; mu=mp.mpf('1.9')
for norm in [mp.mpf(1)/4, mp.mpf(1)/2, 1]:
    Q2=[norm*qi*(mu+qi) for qi in q]
    E=residuals(q,mu,mp.mpf('1.7'),Q2)
    print('norm',norm,'E1',mp.nstr(E[0],5),'E2',mp.nstr(E[1],5),'E3',[mp.nstr(x,5) for x in E[2]],'E4',mp.nstr(E[3],5))
# extremal: solve for (mu, q4) given r0,q1..q3
def extremal(q3, r0):
    def eqs(mu,q4):
        qq=q3+[q4]
        p  = lambda r: r**2-mu*r+mp.fprod([r+x for x in qq])/l**2
        return p(r0), mp.diff(p,r0)
    mu,q4 = mp.findroot(eqs,(mp.mpf(3),mp.mpf(3)))
    return q3+[q4], mu
q,mu = extremal([mp.mpf('0.5'),mp.mpf('1.5'),mp.mpf('3.0')], mp.mpf('0.6'))
print('extremal q',[mp.nstr(x,12) for x in q],'mu',mp.nstr(mu,12))
a2,b,phi = sol(q,mu); r0=mp.mpf('0.6')
Q2=[qi*(mu+qi)/4 for qi in q]
print('a2(r0), a2\'(r0):',mp.nstr(a2(r0),5),mp.nstr(mp.diff(a2,r0),5))
Rh=b(r0); ph0=phi(r0); beta=mp.diff(b,r0)
Linv2 = mp.diff(a2,r0,2)/2      # a^2 ~ rho^2/L^2
L2=1/Linv2
print('Rh^2',mp.nstr(Rh**2,12),'L^2',mp.nstr(L2,12),'check Rh^2/L^2 = 1-2Rh^2P:',mp.nstr(Rh**2/L2,12),mp.nstr(1-2*Rh**2*P(ph0),12))
print('constraint Rh^4 P - Rh^2 + VBH =',mp.nstr(Rh**4*P(ph0)-Rh**2+VBH(ph0,Q2),5))
print('dPhi =',[mp.nstr(dVBH(ph0,Q2)[i]/Rh**2+Rh**2*dP(ph0)[i],5) for i in range(3)])
# Hessian of Phi=VBH/R^2+R^2 P at fixed R
eps=Rh**2/l**2
C=[mp.cosh(x) for x in ph0]; S=[mp.sinh(x) for x in ph0]
M=mp.matrix(3,3)
for i in range(3):
    for j in range(3):
        if i==j: M[i,i]=1+eps*(sum(C)-C[i])
        else:
            k=3-i-j; M[i,j]=-eps*S[k]
# numerical Hessian check
def Phi(ph): return VBH(ph,Q2)/Rh**2+Rh**2*P(ph)
Hn=mp.matrix(3,3)
for i in range(3):
    for j in range(3):
        n=[0,0,0]; n[i]+=1; n[j]+=1
        Hn[i,j]=mp.diff(lambda x,y,z: Phi([x,y,z]), tuple(ph0), tuple(n))
print('Hessian formula check (max dev):',mp.nstr(mp.norm(Hn-M,mp.inf),5))
Hs = 2*L2/Rh**2*M     # c(c+1) matrix: L^2/(2R^2) * G^{-1} Hess, G^{-1}=4
ev,EV = mp.eigsy(Hs)
cs=[(-1+mp.sqrt(1+4*e))/2 for e in ev]
print('H eigenvalues',[mp.nstr(e,12) for e in ev]); print('exponents c',[mp.nstr(c,12) for c in cs])
# forced linear response: (2 - H) (R^2/L^2) kappa = 2 R beta G^{-1} dP  => kappa = (2-H)^{-1} (2 L^2/R) beta * 4 dP
rhs = mp.matrix([2*L2/Rh*beta*4*x for x in dP(ph0)])
kappa = mp.lu_solve(2*mp.eye(3)-Hs, rhs)
php=[mp.diff(lambda x,i=i: phi(x)[i], r0) for i in range(3)]
print('predicted phi\'(r0):',[mp.nstr(x,15) for x in kappa]); print('exact     phi\'(r0):',[mp.nstr(x,15) for x in php])
