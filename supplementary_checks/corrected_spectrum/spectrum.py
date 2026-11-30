"""Derive the aligned corrected spectrum from K and W; compare the E.6 rows."""
import sympy as s
import mpmath as mp

r, z, x, w, e, d = s.symbols("r z x w e d", real=True)
# The transverse cubic is absent from the 2-jet of the potential on the axis.
S = r**3 - r*z**2 - e/2
ys = (r, z)
L = s.Matrix([S.diff(y)/(2*S) for y in ys])
g = L*L.T - s.hessian(S,ys)/(4*S)
rad_metric, trans_metric = (s.factor(g[i,i].subs(z,0)) for i in (0,1))
assert g[0,1].subs(z,0) == 0
axis_volume = S.subs(z,0)
rad_L = L[0].subs(z,0)
# General axions on the saxionic axis. DW = partial W + i L W.
W = 1+3*(x+s.I*r)**2-w**2
Urad = 6*(x+s.I*r)+s.I*rad_L*W
Utrans = -2*w
def abs2(expr):
    return expr*s.conjugate(expr)

Vax = (abs2(W)+abs2(Urad)/rad_metric + abs2(Utrans)/trans_metric)/(8*axis_volume)
at_zero = {x:0,w:0}
V0 = s.factor(Vax.subs(at_zero))
ax_rr, ax_tt = [s.factor(Vax.diff(v,2).subs(at_zero)) for v in (x,w)]
assert Vax.diff(x,w).subs(at_zero) == 0

# Axion-free transverse-saxion path. Use the Schur complement so that only
# the first derivative of the covariant transverse superpotential is needed.
Wreal = 1-3*r**2+z**2
U = s.Matrix([6*r,-2*z])+L*Wreal
Uperp = U[1] - g[1,0]*U[0]/g[0,0]
assert Uperp.subs(z,0) == 0
Vrad = (Wreal**2+U[0]**2/g[0,0])/(8*S)
sax_tt = s.factor(Vrad.diff(z,2).subs(z,0) +
                  2*Uperp.diff(z).subs(z,0)**2/(8*axis_volume*trans_metric))
sax_rr = V0.diff(r,2)  # e and the charge vector held fixed throughout
print("V on the axis:", V0)
print("fixed-e radial derivative, then e=d*r**3:", s.factor(V0.diff(r).subs(e,d*r**3)))

B = 5*d**2+4*d+8
N = 2*d**3+3*d**2+36*d+8
Lpoly = d**3+36*d**2+24*d+16
denom = (d+4)*Lpoly
branch = B/N
# Upon substitution only even powers of r survive.
def on_branch(expr):
    repl = s.factor(expr.subs(e,d*r**3))
    return s.factor(repl.subs(r, s.sqrt(branch)))

assert on_branch(V0.diff(r)) == 0
computed = [on_branch(h/(2*V0*gdir)) for h,gdir in
            [(ax_rr,rad_metric),(ax_tt,trans_metric),(sax_rr,rad_metric),(sax_tt,trans_metric)]]
expected = [6*(d**2+8)*B/denom,6*d*(d-2)*B/denom,
            -2*(5*d**4-4*d**3-384*d**2+128*d-64)/denom,-2*(d-2)*B/Lpoly]
assert all(s.factor(h-target) == 0 for h,target in zip(computed,expected))
print("h and dh/de at e=0 (dd/de=1):")
for h in computed:
    print(h, h.subs(d,0), h.diff(d).subs(d,0))
print("sign polynomial in de/dd:", s.factor(2*branch+d*3*branch.diff(d)))

mp.mp.dps = 65
def spectrum(epsilon):
    ratio = s.lambdify(d,branch,"mpmath")
    dd = mp.findroot(lambda dd: dd*ratio(dd)**mp.mpf("1.5")-epsilon, (epsilon,mp.mpf(0)))
    rr = mp.sqrt(ratio(dd))
    vals = [s.lambdify(d,h,"mpmath")(dd) for h in computed]
    cc = sorted((mp.sqrt(1+4*value)-1)/2 for value in vals)
    return dd,rr,cc

for chi,vol in [(-162,30),(-162,100),(-540,30),(-540,100),(-162,10),(-540,10)]:
    dd,rr,cc = spectrum(chi*mp.zeta(3)/(16*mp.pi**3*vol))
    print(f"chi={chi}, volume={vol}: d={mp.nstr(dd,13)}, r={mp.nstr(rr,13)},",
          "c =",", ".join(mp.nstr(q,14) for q in cc))

# Independent six-real-field check with mixed transverse cubic couplings.
a,b = s.symbols("a b",real=True)
coords = (r,a,b)
intersection = r**3-r*(a*a+b*b)+2*a**3+3*a*a*b-5*a*b*b+7*b**3
vol3 = s.lambdify(coords,intersection,"mpmath")
grad3 = s.lambdify(coords,s.Matrix([intersection.diff(var) for var in coords]),"mpmath")
dd3 = s.lambdify(coords,s.hessian(intersection,coords),"mpmath")
ratio3 = s.lambdify(d,branch,"mpmath")
def mixed_test(dd):
    rr = mp.sqrt(ratio3(dd))
    ee = dd*rr**3
    def geometry(yy):
        shifted = vol3(*yy)-ee/2
        Li = grad3(*yy)/(2*shifted)
        return shifted,Li,Li*Li.T-dd3(*yy)/(4*shifted)
    def value(*fields):
        ax = mp.matrix(fields[:3])
        yy = mp.matrix(fields[3:])
        tt = ax+1j*yy
        wh = 1+3*tt[0]**2-tt[1]**2-tt[2]**2
        shifted,Li,metric = geometry(yy)
        dw = mp.matrix([6*tt[0],-2*tt[1],-2*tt[2]])+1j*Li*wh
        return (abs(wh)**2+(dw.T.conjugate()*mp.lu_solve(metric,dw))[0].real)/(8*shifted)
    fields = (0,0,0,rr,0,0)
    vstar = value(*fields)
    metric = geometry(fields[3:])[2]
    h = [s.lambdify(d,val,"mpmath")(dd) for val in computed]
    predicted = (h[0],h[1],h[1],h[2],h[3],h[3])
    worst = mp.mpf(0)
    for i in range(6):
        for j in range(i,6):
            order = tuple(int(n==i)+int(n==j) for n in range(6))
            unit_hessian = mp.diff(value,fields,order)/(2*vstar*mp.sqrt(metric[i%3,i%3]*metric[j%3,j%3]))
            worst = max(worst,abs(unit_hessian-(predicted[i] if i==j else 0)))
    assert worst < mp.mpf("1e-60")
    print("6-field Hessian, d =",mp.nstr(dd,10),"largest absolute residual =",mp.nstr(worst,4))

for dd in (-mp.mpf(1)/30,mp.mpf(1)/19):
    mixed_test(dd)
