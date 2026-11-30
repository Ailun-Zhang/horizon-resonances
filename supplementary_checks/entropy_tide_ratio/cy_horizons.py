"""Recompute the six CY tide ratios from archived horizons and the cubic prepotential."""
import json
from pathlib import Path
import mpmath as mp

mp.mp.dps = 50
work = Path(__file__).resolve().parents[1]
data = next(p for p in Path(__file__).resolve().parents if (p / "calabi_yau").is_dir() and (p / "finite_source").is_dir())/"calabi_yau"/"finite_temperature"/"data"


def quadratic(t, metric):
    return (t.T.conjugate()*metric*t)[0].real


def geometry(t, intersection):
    a,b,c,d = intersection
    u,v = t
    DD = mp.matrix([[a*u+b*v, b*u+c*v], [b*u+c*v, c*u+d*v]])
    grad = DD*t/2
    return (t.T*grad)[0]/3, grad, DD


def run(label, intersection):
    sample = json.loads((data/f"{label}_generic_matched.json").read_text(),parse_float=mp.mpf)
    q0, qi, pi0, pi = sample["charges"][0], mp.matrix(sample["charges"][1:3]), sample["charges"][3], mp.matrix(sample["charges"][4:])
    def metric(y):
        volume,grad,dd = geometry(y,intersection)
        return (grad*grad.T/volume**2-dd/volume)/4
    def potential(*q):
        y = mp.matrix(q[2:])
        t = mp.matrix(q[:2])+1j*y
        vol,dvol,_ = geometry(y,intersection)
        D,Di,Dij = geometry(t,intersection)
        W = q0+(qi.T*t)[0]+(pi.T*Di)[0]-pi0*D
        DW = qi+Dij*pi-pi0*Di+1j*dvol*W/(2*vol)
        return (abs(W)**2+quadratic(DW,metric(y)**-1))/(8*vol)
    def gradient(*q):
        return mp.matrix([mp.diff(potential,tuple(q),tuple(int(j==i) for j in range(4)))
                          for i in range(4)])
    # Restore the stationary origin before adding the stored displacements.
    base = mp.findroot(gradient,sample["point"],tol=mp.mpf("1e-42"))
    assert max(map(abs,gradient(*base)))<mp.mpf("1e-35")
    vstar = potential(*base)
    frame = mp.matrix(sample["eigframe_columns"])
    gstar = mp.diag([1,1,1,1])
    gstar[:2,:2] = metric(base[2:,:])
    gstar[2:,2:] = gstar[:2,:2]
    assert mp.mnorm(frame.T*gstar*frame-mp.eye(4),"inf")<mp.mpf("2e-12")
    cs = min(sample["c"])
    H = 2*(2*cs+1)*mp.tan(mp.pi*cs)/(mp.pi*cs**2*(1+cs)**2)
    print(label,"H(c) =",mp.nstr(H,17))
    saved = sample["thermal"]
    for power in (12,18,24):
        row = min(saved,key=lambda row: abs(mp.log10(row["k"])+power))
        k,theta,ell = [row[key] for key in ("k","theta","ell_h")]
        assert abs(mp.log10(k)+power) < mp.mpf("1e-12")
        hfield = base + frame*mp.matrix(row["mode_h"])
        cov = gradient(*hfield)/vstar
        inv = metric(hfield[2:,:])**-1
        norm2 = quadratic(cov[:2,:],inv)+quadratic(cov[2:,:],inv)
        tide = (theta/k)**2*(1-k)**4*norm2/(8*(1-k*k)*mp.exp(4*ell))
        excess = mp.expm1(mp.log1p(k)-mp.log1p(-k)+2*ell)
        assert abs(excess/row["s_norm"]-1) < mp.mpf("1e-9")
        print("  log10 k =", -power," U =",mp.nstr(excess/tide,15))


if __name__ == "__main__":
    run("B-U",(0,3,3,0))
    run("18-U",(9,3,1,0))
