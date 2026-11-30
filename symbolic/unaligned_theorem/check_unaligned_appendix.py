"""Check the formulas transcribed into Appendix D (unaligned critical points)."""
import numpy as np

rng = np.random.default_rng(7)


def S_matrix(a, chi, sgn=1.0):
    s2 = sgn * np.sqrt(max(0.0, 1 - chi**2))
    A = 2 + 16 * a * (1 + a) / 3
    e = 4 * a * (1 + 7 * a) / 3
    beta = -12 * a * (1 + 2 * a)
    kap = -8 * np.sqrt(2) / 3 * a * np.sqrt((1 + a) * (1 - 2 * a))
    return np.array([[A, kap, 0], [kap, 2 + 2 * e + beta * chi, -beta * s2], [0, -beta * s2, 2 - beta * chi]])


def Delta(a, chi):
    return -4 * (1 + 2 * a) * ((1 + chi) * (8 * a**2 + 4 * a - 1) * (12 * a**2 + 6 * a + 1)
                               + (1 - chi) * (1 + 4 * a) * (8 * a**2 + 4 * a + 1) * (12 * a**2 + 6 * a - 1))


worst_det, worst_p2, worst_chi1 = 0, 0, 0
for _ in range(20000):
    a = rng.uniform(-0.999, 0.499)
    chi = rng.uniform(-1, 1)
    S = S_matrix(a, chi)
    worst_det = max(worst_det, abs(np.linalg.det(S) - Delta(a, chi)) / (1 + abs(Delta(a, chi))))
    p2 = 768 * a**3 * (1 + a) * (1 + 2 * a) * (1 + 2 * a * (1 - chi))
    worst_p2 = max(worst_p2, abs(np.linalg.det(2 * np.eye(3) - S) - p2) / (1 + abs(p2)))
    ev = np.linalg.eigvalsh(S_matrix(a, 1.0))
    pred = np.sort([2 + 12 * a + 24 * a**2, 2 - 2 * a + 2 * abs(a) * np.sqrt(17 + 16 * a), 2 - 2 * a - 2 * abs(a) * np.sqrt(17 + 16 * a)])
    worst_chi1 = max(worst_chi1, np.max(np.abs(ev - pred)))
print("max rel |det S - Delta|:", worst_det)
print("max rel |det(2-S) - P2|:", worst_p2)
print("max |eig at chi=1 - formula|:", worst_chi1)

# Stable region in a: exists chi in [-1,1] with all eigenvalues of S positive; and h_min<2 there.
agrid = np.linspace(-0.9999, 0.4999, 30001)
chis = np.linspace(-1, 1, 401)
exist = []
max_hmin = -1
for a in agrid:
    if abs(a) < 1e-9 or abs(a + 0.5) < 1e-9:
        exist.append(False)
        continue
    ok = False
    for chi in chis:
        ev = np.linalg.eigvalsh(S_matrix(a, chi))
        if ev[0] > 0:
            ok = True
            max_hmin = max(max_hmin, min(ev[0], 2.0) if ev[0] < 2 else ev[0])
    exist.append(ok)
exist = np.array(exist)
edges = agrid[1:][np.diff(exist.astype(int)) != 0]
print("stable-a interval edges (numerical):", np.round(edges, 5))
print("predicted edges:", np.round([-(1 + np.sqrt(3)) / 4, -(3 + np.sqrt(21)) / 12, -0.5, 0.0, (np.sqrt(3) - 1) / 4], 5))
print("max over stable points of min(eig S):", max_hmin, "(must be < 2)")
