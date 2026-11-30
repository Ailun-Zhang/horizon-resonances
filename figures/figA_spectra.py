"""Figure 1: near-horizon exponents of extremal horizons drawn as level diagrams.

Each column shows the exponents c of one class of extremal black hole (Delta = c + 1 in the AdS2 throat).
Stacked arrows add the exponents of the modes in a product; a product whose total lands on a level is resonant.
Spectra: BPS (all c = 1); aligned non-BPS with Z != 0 (0^{n-1}, 1^n, 2), where the selection rule gives Gamma = 0;
non-BPS with Z = 0 of the eight-modulus integer cubic (0^6, 1^8, 2^2), Gamma != 0; an unaligned bicubic attractor
c = (0.236765, 0.532568, 1, 1.761248); static tides of extremal Reissner-Nordstrom, towers c = l + 1 and c = l - 1,
so that level n carries l = n - 1 and l = n + 1; the level-4 resonance 1 + 1 + 2 -> 4 gives r^4 log r for tides
without a common axis, while for tides with a common axis its logarithm cancels and the horizon stays analytic.
"""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pubstyle
from figcheck import check_and_save

pubstyle.apply(8.0)
P = pubstyle.PALETTE
RED = P["vermillion"]
BLUE = P["blue"]
GREY = "#8C8C8C"
FS = 7.3          # annotation size
NCOL = 5
Y0, Y1 = -0.25, 4.5

W, H = pubstyle.WIDTH["jhep"], 2.6
fig = plt.figure(figsize=(W, H))
AX = [0.075, 0.03, 0.895, 0.785]
ax = fig.add_axes(AX)
ax.set_xlim(0, NCOL)
ax.set_ylim(Y0, Y1)
for s in ("top", "right", "bottom"):
    ax.spines[s].set_visible(False)
ax.tick_params(axis="x", bottom=False, top=False, labelbottom=False)
ax.tick_params(axis="y", right=False, which="both")
ax.set_yticks([0, 1, 2, 3, 4])
ax.set_ylabel(r"near-horizon exponent $c$", labelpad=2)

# exponents 0 < c < 1: tidal forces diverge at the horizon
ax.add_patch(Rectangle((0, 0), NCOL, 1, facecolor=RED, alpha=0.07, lw=0, zorder=0))
for xc in range(1, NCOL):
    ax.plot([xc, xc], [Y0, Y1], color="#C8C8C8", lw=0.5, zorder=0)

LW, HALF = 1.9, 0.15
DX0 = -0.03       # offset of the level centre from the column centre
XA = 0.36         # distance of the first stacked arrow from the column centre


def level(x, c, color="black", mult=None, ls="-", fs=FS):
    xc = x + DX0
    ax.plot([xc - HALF, xc + HALF], [c, c], color=color, lw=LW, ls=ls, solid_capstyle="butt", zorder=3)
    if mult:
        ax.text(xc + HALF + 0.03, c, mult, ha="left", va="center", fontsize=fs, color=color)


def up(x, c0, c1, color, lw=0.9):
    ax.add_patch(FancyArrowPatch((x, c0), (x, c1), arrowstyle="-|>", mutation_scale=6.5, lw=lw, color=color,
                                 shrinkA=0, shrinkB=0.8, zorder=4))


def stack(x, steps, color, dx=0.055):
    """Stacked arrows starting at c = 0: each arrow adds the exponent of one mode."""
    c, x0 = 0.0, x - XA
    for i, w in enumerate(steps):
        up(x0 + i * dx, c, c + w, color)
        c += w
    return x0 + (len(steps) - 1) * dx, c


def verdict(x, lines, y0=2.2, dy=0.37):
    """Labels stacked upward from y0 (the first entry is the lowest line)."""
    for i, (txt, color, f) in enumerate(lines):
        ax.text(x + DX0, y0 + i * dy, txt, ha="center", va="bottom", fontsize=f or FS + 0.4, color=color)


titles = [
    ("BPS", "any prepotential"),
    ("non-BPS, aligned", r"$Z\neq0$, any cubic"),
    (r"non-BPS, $Z=0$", "eight-modulus cubic"),
    ("non-BPS, unaligned", "Calabi–Yau (bicubic)"),
    ("extremal RN", "static tides"),
]
for i, (t1, t2) in enumerate(titles):
    xf = AX[0] + AX[2] * (i + 0.5 + DX0) / NCOL
    fig.text(xf, 0.957, t1, ha="center", va="center", fontsize=8.3, fontweight="bold")
    fig.text(xf, 0.885, t2, ha="center", va="center", fontsize=7.3)

# (1) BPS: all exponents equal to one; two slow modes land on an empty level
x = 0.5
level(x, 1, mult=r"$\times 2n$")
stack(x, [1, 1], GREY)
ax.plot([x + DX0 - HALF, x + DX0 + HALF], [2, 2], color=GREY, lw=0.8, ls=(0, (2, 1.5)), zorder=2)
verdict(x, [("no fast mode", GREY, FS)])
ax.text(x + DX0 - 0.02, 0.42, "$0<c<1$:\ntidal forces\ndiverge", ha="center", va="center", fontsize=FS - 0.2, color=RED,
        linespacing=1.05)
# key for the symbols, in the free space of the first column
kx, ky = 0.10, 3.95
up(kx, ky - 0.42, ky + 0.02, "black", lw=0.8)
ax.text(kx + 0.08, ky - 0.2, "exponent of\none mode", ha="left", va="center", fontsize=FS - 0.1, linespacing=1.0)
ax.plot([kx], [3.2], marker="o", ms=4.0, mfc=RED, mec=RED)
ax.text(kx + 0.08, 3.2, "resonance", ha="left", va="center", fontsize=FS - 0.1)
ax.plot([kx], [2.85], marker="x", ms=5.0, mew=1.2, color=BLUE)
ax.text(kx + 0.08, 2.85, "forbidden", ha="left", va="center", fontsize=FS - 0.1)

# (2) aligned non-BPS: (0^{n-1}, 1^n, 2), selection rule Gamma = 0
x = 1.5
level(x, 0, color=GREY, mult=r"$\times(n{-}1)$")
level(x, 1, mult=r"$\times n$")
level(x, 2, mult=r"$\times 1$")
xa, ca = stack(x, [1, 1], BLUE)
ax.plot([xa], [ca], marker="x", ms=6.5, mew=1.4, color=BLUE, zorder=6)
verdict(x, [(r"$\Gamma=0$", BLUE, None), ("selection rule", BLUE, FS)])

# (3) Z = 0 attractors of the integer cubic: (0^6, 1^8, 2^2), Gamma != 0
x = 2.5
level(x, 0, color=GREY, mult=r"$\times 6$")
level(x, 1, mult=r"$\times 8$")
level(x, 2, color=RED, mult=r"$\times 2$")
xa, ca = stack(x, [1, 1], RED)
ax.plot([xa], [ca], marker="o", ms=4.2, mfc=RED, mec=RED, zorder=6)
verdict(x, [(r"$F\supset\vartheta^5\log\vartheta$", RED, None), (r"$z^2\log z$", RED, None),
            (r"$\Gamma\neq0$", RED, None)])

# (4) unaligned bicubic attractor: non-integer spectrum with c < 1
x = 3.5
for c in (0.236765, 0.532568, 1.0, 1.761248):
    lab = None if c == 1.0 else f"{c:.3f}"
    level(x, c, color=RED if c < 1 else "black", mult=lab)
verdict(x, [(r"$F\supset\vartheta^{2c+1}$", RED, None), ("tidal singularity", RED, FS),
            (r"$z^{c}$ with $c<1$", RED, None)])

# (5) extremal Reissner-Nordstrom: towers c = l + 1 and c = l - 1; level-4 resonance 1 + 1 + 2 -> 4
x = 4.5
for c, lab in {1: r"$\ell=0,2$", 2: r"$\ell=1,3$", 3: r"$\ell=2,4$", 4: r"$\ell=3,5$"}.items():
    level(x, c, color=RED if c == 4 else "black", mult=lab)
xa, ca = stack(x, [1, 1, 2], RED)
ax.plot([xa], [ca], marker="o", ms=4.2, mfc=RED, mec=RED, zorder=6)
ax.text(x + DX0 + 0.08, 4.27, r"no common axis: $r^4\log r$", ha="center", va="bottom", fontsize=FS + 0.2, color=RED)
ax.text(x + DX0 + 0.04, 0.5, "common axis:\nanalytic", ha="center", va="center", fontsize=FS, color=BLUE,
        linespacing=1.05)

check_and_save(fig, "figA_spectra", HERE / "out")
