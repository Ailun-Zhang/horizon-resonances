# Part E: second-order near-horizon expansion with the radius mode, tested on the exact extremal Duff-Liu solution.
# Validates the generalised obstruction  5 (R^2/L^2) Gamma_tot = Pi_2 S  (S defined below) as a formula for phi_2.
import mpmath as mp
mp.mp.dps = 40
aI = [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]; l=mp.mpf(1)
def run(q3,r0):
    def eqs(mu,q4):
        qq=q3+[q4]; p=lambda r: r**2-mu*r+mp.fprod([r+x for x in qq])/l**2
        return p(r0), mp.diff(p,r0)
    mu,q4=mp.findroot(eqs,(mp.mpf(1),mp.mpf(1))); q=q3+[q4]
    H=lambda r:[1+qi/r for qi in q]; Hp=lambda r: mp.fprod(H(r)); f=lambda r:1-mu/r+r**2*Hp(r)/l**2
    a2=lambda r:f(r)/mp.sqrt(Hp(r)); b=lambda r: mp.sqrt(mp.sqrt(Hp(r)))*r
    phi=lambda r:[mp.mpf(1)/2*sum(aI[I][i]*mp.log(H(r)[I]) for I in range(4)) for i in range(3)]
    Q2=[qi*(mu+qi)/4 for qi in q]
    R=b(r0); beta=mp.diff(b,r0); ph0=phi(r0); L2=2/mp.diff(a2,r0,2)
    Phi=lambda x,y,z,bb: sum(Q2[I]*mp.exp(-(aI[I][0]*x+aI[I][1]*y+aI[I][2]*z)) for I in range(4))/bb**2 - bb**2/l**2*(mp.cosh(x)+mp.cosh(y)+mp.cosh(z))
    pt=tuple(ph0)+(R,)
    def D(*idx):
        n=[0,0,0,0]
        for i in idx: n[i]+=1
        return mp.diff(Phi,pt,tuple(n))
    Hc=mp.matrix(3,3)
    for i in range(3):
        for j in range(3): Hc[i,j]=D(i,j)
    Hs=2*L2/R**2*Hc
    ev,EV=mp.eigsy(Hs)
    P0=-(1/l**2)*sum(mp.cosh(x) for x in ph0); dP=[-(1/l**2)*mp.sinh(x) for x in ph0]
    # first order
    phd=mp.lu_solve(2*mp.eye(3)-Hs, mp.matrix([2*L2/R**2*beta*D(i,3) for i in range(3)]))
    b2=-R*sum(x**2 for x in phd)/8
    d3=-mp.mpf(2)/3*(2*R*beta*P0+R**2*sum(dP[i]*phd[i] for i in range(3)))
    S=mp.matrix(3,1)
    for i in range(3):
        S[i]=2*( mp.mpf(1)/2*sum(D(i,j,k)*phd[j]*phd[k] for j in range(3) for k in range(3))
                 + beta*sum(D(i,j,3)*phd[j] for j in range(3)) + beta**2/2*D(i,3,3) + b2*D(i,3) ) - 3*d3*phd[i]
    ph2=mp.lu_solve(R**2/L2*(6*mp.eye(3)-Hs), S)
    ex1=[mp.diff(lambda x,i=i:phi(x)[i],r0) for i in range(3)]; ex2=[mp.diff(lambda x,i=i:phi(x)[i],r0,2)/2 for i in range(3)]
    print('q =',[mp.nstr(x,8) for x in q],' mu =',mp.nstr(mu,8),' R_h^2/l^2 =',mp.nstr(R**2,8),' L^2/R_h^2 =',mp.nstr(L2/R**2,8))
    print(' exponents c:',[mp.nstr((-1+mp.sqrt(1+4*e))/2,10) for e in ev])
    print(' b2: pred',mp.nstr(b2,15),' exact',mp.nstr(mp.diff(b,r0,2)/2,15))
    print(' d3: pred',mp.nstr(d3,15),' exact',mp.nstr(mp.diff(lambda x:a2(x)*b(x)**2,r0,3)/6,15))
    print(' phi_1 pred ',[mp.nstr(x,15) for x in phd]);  print(' phi_1 exact',[mp.nstr(x,15) for x in ex1])
    print(' phi_2 pred ',[mp.nstr(x,15) for x in ph2]);  print(' phi_2 exact',[mp.nstr(x,15) for x in ex2])
run([mp.mpf(1),mp.mpf(2),mp.mpf(3)],mp.mpf('0.3'))
run([mp.mpf('0.2'),mp.mpf('0.05'),mp.mpf('0.6')],mp.mpf('0.02'))
