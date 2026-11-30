"""Figure C: fixed-finite-source test of the horizon-resonance thermal logarithm.

(a) |C| extracted from complete solutions against the prediction with the nonlinear amplitude A(xi) (solid) and its
leading term in the boundary source (dotted). (b) Relative deviation |C_pred/C - 1| of the two predictions from the
extracted coefficient: filled -- with A(xi) (C/C_pred = ratio); open -- fixed order (C_lead/C = leading_over_predicted
/ ratio). Grey ticks: conservative fitting envelopes (ratio_error, relative). All numbers are read from
finite_source/production/data/coefficients.csv.
"""
import csv, sys, math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import pubstyle
from figcheck import check_and_save

DATA = HERE.parent / "finite_source" / "production" / "data" / "coefficients.csv"
WIDTH = pubstyle.WIDTH["jhep"]

rows = list(csv.DictReader(open(DATA, encoding="utf-8")))
def f(x):
    try:
        return float(x)
    except Exception:
        return float("nan")

groups = {}
for r in rows:
    key = (r["model"], r["direction"])
    groups.setdefault(key, []).append(r)
for k in groups:
    groups[k].sort(key=lambda r: f(r["epsilon"]))
print("groups:", {k: len(v) for k, v in groups.items()})

pubstyle.apply(8.0)
P = pubstyle.PALETTE
ENV = "#8A8A8A"   # grey of the fitting-envelope ticks in (b)
style = {
    ("exp", "axis"): dict(color=P["blue"], marker="o", label=r"$\xi=(\epsilon,0)$"),
    ("exp", "generic"): dict(color=P["green"], marker="s", label=r"$\xi=(0.8\epsilon,0.6\epsilon)$"),
    ("delayed", "diagonal"): dict(color=P["vermillion"], marker="D", label=r"delayed: $\xi=(\epsilon,\epsilon,0)$"),
}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(WIDTH, 2.55), gridspec_kw=dict(wspace=0.32))

for key, st in style.items():
    g = groups.get(key)
    if not g:
        continue
    eps = np.array([f(r["epsilon"]) for r in g])
    CF = np.array([f(r["C_F"]) for r in g])
    Cp = np.array([f(r["C_predicted"]) for r in g])
    CL = np.array([f(r["leading_C"]) for r in g])
    ax1.plot(eps, np.abs(Cp), "-", color=st["color"], lw=1.0, zorder=1)
    ax1.plot(eps, np.abs(CL), ":", color=st["color"], lw=1.0, zorder=1)
    ax1.plot(eps, np.abs(CF), linestyle="none", marker=st["marker"], mfc="white", mec=st["color"], mew=1.0,
             ms=4.2, label=st["label"], zorder=3)
    # (b) relative deviations from the extracted coefficient; series displaced horizontally so that symbols at a
    # common source amplitude do not overlap
    shift = {("exp", "axis"): 1.10, ("exp", "generic"): 1.0, ("delayed", "diagonal"): 0.91}[key]
    ratio = np.array([f(r["ratio"]) for r in g])                    # C / C_pred
    lop = np.array([f(r["leading_over_predicted"]) for r in g])     # C_lead / C_pred
    env = np.array([f(r["ratio_error"]) for r in g])  # conservative fitting envelope of the ratio (Appendix H)
    xs = eps * shift
    ax2.plot(xs, env, linestyle="none", marker="_", ms=5.5, mew=1.1, color=ENV, zorder=2)
    ax2.plot(xs, np.abs(1 / ratio - 1), linestyle="none", marker=st["marker"], mfc=st["color"], mec=st["color"],
             mew=1.0, ms=3.9, zorder=3)
    ax2.plot(xs, np.abs(lop / ratio - 1), linestyle="none", marker=st["marker"], mfc="white", mec=st["color"],
             mew=1.0, ms=3.9, zorder=3)

prot = groups.get(("t3", "axis"))
if prot:
    eps = np.array([f(r["epsilon"]) for r in prot])
    bound = np.array([max(abs(f(r["C_F"])), f(r["error_estimate"])) for r in prot])
    ax1.plot(eps, bound, linestyle="none", marker="v", color=P["grey"], ms=4.2,
             label="protected model: bound")

ax1.set_xscale("log"); ax1.set_yscale("log")
ax1.set_xlabel(r"source amplitude $\epsilon$")
ax1.set_ylabel(r"$|C|$, coefficient of $\vartheta^5\log\vartheta$")
ax1.legend(loc="upper left", handlelength=1.0, borderaxespad=0.2, fontsize=7, labelspacing=0.3)
pubstyle.panel_label(ax1, "a", x=-0.22)

from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter, LogLocator
ax2.set_xscale("log"); ax2.set_yscale("log")
ax2.set_ylim(1e-10, 2.0)
ax2.yaxis.set_major_locator(FixedLocator([1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1.0]))
ax2.yaxis.set_major_formatter(FuncFormatter(lambda v, _: "$1$" if v == 1 else rf"$10^{{{int(round(np.log10(v)))}}}$"))
ax2.yaxis.set_minor_locator(LogLocator(base=10, subs=(1.0,), numticks=30))
ax2.yaxis.set_minor_formatter(NullFormatter())
ax2.set_xlabel(r"source amplitude $\epsilon$")
ax2.set_ylabel(r"relative deviation $|C_{\rm pred}/C-1|$")
pubstyle.panel_label(ax2, "b", x=-0.22)
ax2.text(0.035, 0.40, "filled: nonlinear amplitude\nopen: fixed order\ngrey: fit envelope", transform=ax2.transAxes,
         fontsize=7, va="center", ha="left", linespacing=1.15)

for ax in (ax1, ax2):
    ax.xaxis.set_major_locator(FixedLocator([0.02, 0.05, 0.1, 0.2, 0.3]))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.set_xlim(0.016, 0.36)
fig.subplots_adjust(left=0.1, right=0.985, bottom=0.17, top=0.92)

out = HERE / "out"
check_and_save(fig, "figC_finite_source", out)
