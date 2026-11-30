"""Figure B: near-horizon exponents and thermodynamics of stable non-BPS attractors in Calabi-Yau compactifications.

(a) all exponents of the sampled stable non-BPS Z!=0 attractors, by threefold and branch (horizontal strips);
(b) the exact two-modulus unaligned family (Appendix D): strict-minimum region Delta(a, cos 2theta) > 0
    coloured by the smallest exponent, with the sampled unaligned minima of the two threefolds;
(c) finite-temperature test of the T^{2c} law on the two unaligned representatives: fitted entropy coefficient
    relative to the prediction with the LINEAR source amplitude xi_c, against the source amplitude; the curves are the
    prediction with the NONLINEAR extremal amplitude A_c(eps), computed from extremal solutions only.
"""
import csv, json, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pubstyle
from figcheck import check_and_save

CY = HERE.parent / "calabi_yau"
DATA = CY / "survey" / "data" / "attractors_large_volume.csv"
FAMILY = HERE.parent / "symbolic" / "unaligned_theorem" / "family_crosschecks.json"
THERMO = CY / "finite_temperature" / "data"
rows = [r for r in csv.DictReader(open(DATA, encoding="utf-8")) if r["cone"] == "True"]
def spec(r):
    return [float(x) for x in r["c"].split(";")]

pubstyle.apply(8.0)
P = pubstyle.PALETTE
rng = np.random.default_rng(1)

cols = [
    ("st$^2$-type CYs", lambda r: r["model"] in ("degree8", "degree12") and r["branch"] == "aligned", P["grey"], "o"),
    ("bicubic aligned", lambda r: r["model"] == "bicubic" and r["branch"] == "aligned" and r["minimum"] == "quartic_minimum", P["blue"], "s"),
    ("bicubic unaligned", lambda r: r["model"] == "bicubic" and r["branch"] == "unaligned" and r["minimum"] == "strict", P["vermillion"], "D"),
    (r"$\mathbb{P}^4_{11169}[18]$ unaligned", lambda r: r["model"] == "degree18" and r["branch"] == "unaligned" and r["minimum"] == "strict", P["purple"], "^"),
]

W, H = pubstyle.WIDTH["jhep"], 3.75
fig = plt.figure(figsize=(W, H))
ax1 = fig.add_axes([0.215, 0.685, 0.77, 0.285])
ax2 = fig.add_axes([0.085, 0.105, 0.33, 0.43])
cax = fig.add_axes([0.428, 0.105, 0.013, 0.43])
ax3 = fig.add_axes([0.615, 0.105, 0.37, 0.43])

# ---------------- (a) exponents by threefold and branch (horizontal strips) ----------------
ax1.axvspan(0.0, 1.0, color=P["vermillion"], alpha=0.08, lw=0)
ax1.axvspan(0.0, 0.5, color=P["vermillion"], alpha=0.12, lw=0)  # c <= 1/2: expansion of radial null geodesics diverges
for xint in (0, 1, 2, 3, 4):
    ax1.axvline(xint, color="black", lw=0.5, ls=(0, (3, 3)), zorder=0)
counts = []
ny = len(cols)
for i, (label, sel, color, marker) in enumerate(cols):
    yrow = ny - 1 - i
    sub = [r for r in rows if sel(r)]
    counts.append(len(sub))
    cs = np.array([c for r in sub for c in spec(r)])
    y = yrow + rng.uniform(-0.24, 0.24, size=cs.size)
    # flat directions: open for exact moduli (st^2-type), filled where they are lifted only at quartic order
    lifted = (np.abs(cs) < 1e-6) & (i == 1)
    ax1.plot(cs[~lifted], y[~lifted], linestyle="none", marker=marker, ms=2.5, mfc="none", mec=color, mew=0.55, alpha=0.85)
    ax1.plot(cs[lifted], y[lifted], linestyle="none", marker=marker, ms=2.5, mfc=color, mec=color, mew=0.55, alpha=0.85)
ax1.set_yticks(range(ny))
ax1.set_yticklabels([c[0] for c in cols][::-1], fontsize=7)
ax1.set_ylim(-0.5, ny - 0.5)
ax1.set_xlim(-0.12, 4.12)  # largest plotted exponent is 3.892 (degree-18 unaligned)
ax1.set_xticks([0, 1, 2, 3, 4])
ax1.tick_params(axis="y", which="both", left=False, right=False)
allc = [c for (_, sel, _, _) in cols for r in rows if sel(r) for c in spec(r)]
assert max(allc) < ax1.get_xlim()[1] and min(allc) > ax1.get_xlim()[0], "exponents outside the plotted range"
ax1.set_xlabel(r"near-horizon exponent $c$", labelpad=1.5)
# band labels in the two upper rows, which have no points in 0 < c < 1
ax1.text(0.75, 2.5, "tidal forces\ndiverge", ha="center", va="center", fontsize=6.3, color=P["vermillion"], linespacing=0.95)
ax1.text(0.25, 2.5, "expansion\ndiverges", ha="center", va="center", fontsize=6.3, color=P["vermillion"], linespacing=0.95)
pubstyle.panel_label(ax1, "a", x=-0.235, y=0.98)

# ---------------- (b) exact two-modulus unaligned family ----------------
a = np.linspace(-0.9995, 0.4995, 1500)
chi = np.linspace(-1.0, 1.0, 801)
aa, cc = np.meshgrid(a, chi)
ss = np.sqrt(np.maximum(0.0, 1 - cc**2))
A = 2 + 16 * aa * (1 + aa) / 3
e = 4 * aa * (1 + 7 * aa) / 3
beta = -12 * aa * (1 + 2 * aa)
kap = -8 * np.sqrt(2) * aa * np.sqrt((1 + aa) * (1 - 2 * aa)) / 3
S = np.zeros(aa.shape + (3, 3))
S[..., 0, 0] = A; S[..., 0, 1] = S[..., 1, 0] = kap
S[..., 1, 1] = 2 + 2 * e + beta * cc; S[..., 1, 2] = S[..., 2, 1] = -beta * ss
S[..., 2, 2] = 2 - beta * cc
hmin = np.linalg.eigvalsh(S)[..., 0]
Delta = -4 * (1 + 2 * aa) * ((1 + cc) * (8 * aa**2 + 4 * aa - 1) * (12 * aa**2 + 6 * aa + 1)
                             + (1 - cc) * (1 + 4 * aa) * (8 * aa**2 + 4 * aa + 1) * (12 * aa**2 + 6 * aa - 1))
stable = (Delta > 0) & (hmin > 0)
assert np.all(hmin[stable] < 2), "theorem violated on grid"
cmin = np.ma.masked_where(~stable, (np.sqrt(1 + 4 * np.clip(hmin, 0, None)) - 1) / 2)

# The colour scale must not reach white or grey, because the region without strict minima (saddles) is grey
cmap = matplotlib.colormaps["cividis"]
ax2.set_facecolor("#D9D9D9")
im = ax2.pcolormesh(aa, cc, cmin, shading="auto", cmap=cmap, vmin=0, vmax=1, rasterized=True)
ax2.contour(aa, cc, Delta, levels=[0], colors="black", linewidths=0.6)
ax2.contour(aa, cc, cmin, levels=[0.5], colors="white", linewidths=0.6, linestyles="dashed")  # c_min = 1/2
for x0 in (-0.5, 0.0):
    ax2.axvline(x0, color="black", lw=0.6, ls=(0, (3, 2)))
ax2.text(-0.5, 1.035, r"$st^2$", ha="center", va="bottom", fontsize=7)
ax2.text(0.0, 1.035, r"$Z\!=\!0$", ha="center", va="bottom", fontsize=7)

fam = json.loads(FAMILY.read_text(encoding="utf-8"))["rows"]
for model, color, marker, ms, label in [("bicubic", P["vermillion"], "D", 2.8, "bicubic"),
                                         ("degree18", P["purple"], "^", 3.5, "degree 18")]:
    pts = np.array([[float(r["a"]), np.cos(2 * float(r["theta"]))] for r in fam if r["model"] == model])
    ax2.plot(pts[:, 0], pts[:, 1], linestyle="none", marker=marker, ms=ms, mfc=color, mec="white",
             mew=0.4, label=label, zorder=5, clip_on=False)  # some minima sit exactly at cos 2theta = +-1
    d = -4 * (1 + 2 * pts[:, 0]) * ((1 + pts[:, 1]) * (8 * pts[:, 0]**2 + 4 * pts[:, 0] - 1) * (12 * pts[:, 0]**2 + 6 * pts[:, 0] + 1)
                                   + (1 - pts[:, 1]) * (1 + 4 * pts[:, 0]) * (8 * pts[:, 0]**2 + 4 * pts[:, 0] + 1) * (12 * pts[:, 0]**2 + 6 * pts[:, 0] - 1))
    assert np.all(d > 0), f"{model}: sampled minimum outside the exact region"
ax2.set_xlim(-1.0, 0.5)
ax2.set_ylim(-1.0, 1.0)
ax2.set_xticks([-1.0, -0.5, 0.0, 0.5])
ax2.set_yticks([-1, -0.5, 0, 0.5, 1])
ax2.set_yticklabels(["", "−0.5", "0", "0.5", "1"])  # the -1 label would collide with the x label at the corner
ax2.set_xlabel(r"$a$  ($a^2=|Z_*|^2/Q^2$)", labelpad=1.5)
ax2.set_ylabel(r"$\cos2\theta$", labelpad=1)
pubstyle.panel_label(ax2, "b", x=-0.25, y=1.035)

cb = fig.colorbar(im, cax=cax)
cb.set_label(r"$c_{\min}$", labelpad=2)
cb.set_ticks([0, 0.25, 0.5, 0.75, 1.0])
cb.outline.set_linewidth(0.5)

# ---------------- (c) finite-temperature test of the T^{2c} law ----------------
curve = list(csv.DictReader(open(THERMO / "amplitude_curve.csv", encoding="utf-8")))
fits = {r["run"]: r for r in csv.DictReader(open(THERMO / "fit_summary.csv", encoding="utf-8"))}
EPS_FIT = ["2.5e-05", "0.00025", "0.0025", "0.005", "0.01", "0.02", "0.05", "0.1"]
max_dev = 0.0
for model, color, marker, ms, name in [("B-U", P["vermillion"], "D", 3.4, "bicubic"),
                                        ("18-U", P["purple"], "^", 4.0, "degree 18")]:
    cr = [r for r in curve if r["model"] == model]
    eps = np.array([float(r["eps"]) for r in cr])
    pred = np.array([float(r["ratio_pred_to_linear"]) for r in cr])
    ax3.plot(eps, pred - 1, color=color, lw=1.0, zorder=2)
    fe, fv = [], []
    for s in EPS_FIT:
        r = fits[f"{model}_eps{s}_matched"]
        fe.append(float(s)); fv.append(float(r["ratio_S_to_linear"]))
        # the same fit relative to the nonlinear prediction (A_c from the extremal solution)
        max_dev = max(max_dev, abs(float(r["ratio_S"]) - 1))
        # consistency of the plotted curve with the amplitudes used in the fits
        j = int(np.argmin(abs(eps - float(s))))
        assert abs(pred[j] / float(r["A_over_xi"]) ** 2 - 1) < 1e-9, (model, s)
    ax3.plot(fe, np.array(fv) - 1, linestyle="none", marker=marker, ms=ms, mfc="white", mec=color, mew=0.8, zorder=3)
ax3.set_xscale("log"); ax3.set_yscale("log")
ax3.set_xlim(1.4e-5, 0.17)
ax3.set_ylim(1.2e-4, 8.0)
ax3.set_xlabel(r"source amplitude $\epsilon$", labelpad=1.5)
ax3.set_ylabel(r"$C_S/C_S^{\rm lin}-1$", labelpad=1)
ax3.text(2.2e-3, 0.30, "bicubic", color=P["vermillion"], fontsize=7, ha="right", va="bottom")
ax3.text(9.0e-3, 0.0075, "degree 18", color=P["purple"], fontsize=7, ha="left", va="top")
from matplotlib.lines import Line2D
handles = [Line2D([], [], color="black", lw=1.0, label=r"prediction with $A_c(\epsilon)$"),
           Line2D([], [], ls="none", marker="o", ms=3.4, mfc="white", mec="black", mew=0.8,
                  label=r"fitted $T^{2c}$ coefficient")]
ax3.legend(handles=handles, loc="upper left", fontsize=6.5, handlelength=1.6, borderaxespad=0.4,
           labelspacing=0.3, handletextpad=0.5)
pubstyle.panel_label(ax3, "c", x=-0.2, y=1.035)

print("counts per column:", counts)
print(f"max |C_S/C_S,pred - 1| over the plotted fits (nonlinear amplitude): {max_dev:.2e}")
check_and_save(fig, "figB_cy_landscape", HERE / "out")
