"""Publication-style diagnostics drawn entirely from the archived finite-temperature data."""

import csv
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from analyze_thermodynamics import rn_reference
from run_bulk import ROOT


MODELS = ("18-U", "B-U")
SOURCES = (
    ("generic", "Generic moduli", "#2166ac", "o"),
    ("eps0.05", r"$\epsilon=0.05$", "#b44620", "s"),
    ("eps0.1", r"$\epsilon=0.10$", "#268370", "^"),
)


def load(model, name):
    f = ROOT/"data"/f"{model}_{name}_matched.json"
    return json.loads(f.read_text(encoding="utf-8"))


def convergence(directory):
    fig, axes = plt.subplots(2, 3, figsize=(12.6, 6.6), sharex=True)
    for i, model in enumerate(MODELS):
        limits = [[], [], []]
        for name, label, color, marker in SOURCES:
            run = load(model, name)
            rows = run["thermal"]
            t = np.array([r["theta"] for r in rows])
            c = run["c"][0]
            srn, frn = rn_reference(t)
            s = (np.array([r["s_norm"] for r in rows])-srn)/(run["C_Snorm_pred"]*t**(2*c))
            f = (np.array([r["f_sub"] for r in rows])-frn)/(run["C_FoverQ_pred"]*t**(1+2*c))
            h = np.array([r["horizon_ratio"] for r in rows])
            for ax, series, limit in zip(axes[i], (s, f, h), limits):
                limit.extend(series-1)
                ax.plot(t, series-1, color=color, linewidth=1.45, marker=marker,
                        markersize=3.2, markevery=5, label=label)
                cold = np.array([r["cold_probe"] for r in rows])
                ax.plot(t[cold], series[cold]-1, color=color, marker=marker,
                        markersize=3.6, markerfacecolor="white", linestyle="none")
        for ax, limit in zip(axes[i], limits):
            ax.set_xscale("log")
            ax.set_yscale("symlog", linthresh=1e-7)
            ax.set_xlim(2e-3, 5e-25)
            ax.set_ylim(min(1.6*min(limit), 0), max(1.6*max(limit), 0))
            ax.axhline(0, color="0.5", linewidth=.8)
            ax.axvline(1e-12, color="0.55", linewidth=.7, linestyle=":")
            ax.grid(True, which="major", axis="y", alpha=.2)
        axes[i, 0].set_ylabel(f"{model}\nRatio minus one")
    for ax, title in zip(axes[0], (r"$S-S_{\rm RN}$ divided by the leading law",
                                r"$\Delta F-\Delta F_{\rm RN}$ divided by the leading law",
                                r"$\alpha_c\,\Phi_{c,h}/(A_c k^c)$")):
        ax.set_title(title, fontsize=11, pad=12)
    for ax in axes[-1]:
        ax.set_xlabel(r"$\vartheta=2\pi QT$")
        ax.set_xticks([1e-3, 1e-6, 1e-9, 1e-12, 1e-15, 1e-18, 1e-21, 1e-24])
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, ncols=3, loc="upper center", frameon=False,
               bbox_to_anchor=(.5, .994))
    fig.subplots_adjust(left=.09, right=.985, top=.88, bottom=.12, wspace=.31, hspace=.20)
    fig.savefig(directory/"thermal_convergence.png", dpi=200)
    plt.close(fig)


def family(directory):
    with (ROOT/"data"/"fit_summary.csv").open(encoding="utf-8", newline="") as stream:
        fits = {row["run"]: row for row in csv.DictReader(stream)}
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.2), sharex=True)
    for i, model in enumerate(MODELS):
        ax = axes[i]
        eps = np.array([.000025, .00025, .0025, .005, .01, .02, .05, .1])
        rows = [fits[f"{model}_eps{x:g}_matched"] for x in eps]
        theory = [float(r["A_over_xi"])**2 for r in rows]
        s = [float(r["ratio_S_to_linear"]) for r in rows]
        f = [float(r["ratio_F_to_linear"]) for r in rows]
        ax.plot(np.r_[0, eps], np.r_[1, theory], color="#363636",
                label=r"Independent extremal $|A_c/\xi_c|^2$")
        ax.plot(eps, s, marker="o", mfc="white", ms=7, c="#2166ac", linestyle="none",
                label="Entropy fit")
        ax.plot(eps, f, marker="+", ms=7, c="#b44620", linestyle="none",
                label="Free-energy fit")
        ax.axhline(1, c="0.55", linestyle=":", linewidth=.9, label="Linear-source prediction")
        ax.set_title(model)
        ax.set_xlabel(r"Source magnitude $\epsilon$")
        ax.set_xlim(-.003, .104)
        ax.grid(True, axis="y", alpha=.2)
    axes[0].set_ylabel("Coefficient divided by the linear-source prediction")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", frameon=False, ncols=2,
               bbox_to_anchor=(.53, .99))
    fig.subplots_adjust(left=.10, right=.98, top=.77, bottom=.14, wspace=.25)
    fig.savefig(directory/"source_family.png", dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False})
    path = ROOT/"plots"
    path.mkdir(exist_ok=True)
    convergence(path)
    family(path)
