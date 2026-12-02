# Horizon resonances: code and data

Code and data for the paper

> **Horizon resonances, near-extremal thermodynamics and singular non-BPS black holes in Calabi–Yau compactifications**
>
> Alan Zhang (Department of Physics and Astronomy, McMaster University, and Perimeter Institute for Theoretical Physics) and Ye Zhou (Institute of Systems and Physical Biology, Shenzhen Bay Laboratory)
>
> [arXiv:2611.39093](https://arxiv.org/abs/2611.39093)

The paper shows that integer near-horizon exponents do not make an extremal horizon smooth. A resonance between modes of exponents one and two forces a logarithm at the horizon and leaves a universal T⁵ log T term in the near-extremal free energy. In 𝒩 = 2 supergravity a selection rule removes the resonance on the aligned non-BPS branch; every other non-degenerate stable non-BPS attractor with nonzero central charge has an exponent between zero and one, and in two-modulus Calabi–Yau compactifications the corresponding extremal horizons are singular for generic asymptotic moduli.

This repository holds what the computed results rest on: scripts, input parameters, final data and run logs, together with independent re-implementations of the key results. Appendix I of the paper describes it. Section, equation, table and figure numbers refer to the arXiv version of the paper.

The companion Letter, *Horizon Resonances Give Black Holes Cubic Love Numbers* (A. Zhang, [arXiv:2612.01349](https://arxiv.org/abs/2612.01349)), has its own [repository](https://github.com/Ailun-Zhang/cubic-love-numbers).

## What is here

| Folder | Contents | In the paper |
|---|---|---|
| [`finite_source/`](finite_source/) | Complete near-extremal solutions at fixed boundary source (80-digit collocation), the extracted thermal coefficients and their validation | Sec. 3, Fig. 2, App. H, Table 6 |
| [`calabi_yau/`](calabi_yau/) | Attractor survey on two Calabi–Yau threefolds, exterior solutions, α′ corrections, finite-temperature solutions and five-dimensional strings | Sec. 5, Fig. 3, Apps. D.6, E and H.4, Tables 1–5 and 7 |
| [`symbolic/`](symbolic/) | Exact and symbolic checks: the selection rule, the unaligned theorem, model families, the infrared dictionary and the matching proofs | Secs. 2–4 and 6, Apps. A–D, F and G |
| [`supplementary_checks/`](supplementary_checks/) | Independent checks of the soft minima, the D0–D4 edge and integral charges, the corrected D0–D4 spectrum, the horizon readings of the thermal coefficient and the fixed-source limit | Secs. 3–5, Apps. D.5, D.6, E.6, G.3, G.4 and H.4 |
| [`figures/`](figures/) | Plotting scripts and their outputs | Figs. 1–3 |

Every record folder has its own `README.md` or `REPORT.md`. At the top level, [`REPRODUCING.md`](REPRODUCING.md) maps each figure, table and computed number of the paper to its script, command, output and expected value; [`SMOKE_TESTS.md`](SMOKE_TESTS.md) lists the commands run from this copy and their results; [`PATCHES.md`](PATCHES.md) lists the edits made to the original computational records for this release; and `MANIFEST.sha256` holds the SHA-256 of every file.

## Requirements

* Python 3.12 with the packages pinned in [`requirements.txt`](requirements.txt): python-flint, mpmath, SymPy, NumPy, SciPy and Matplotlib. The stored results were produced with CPython 3.12.13. The scripts find their files relative to their own folder and run on any platform.
* python-flint (Arb ball arithmetic) is needed only for the finite-source solver and fits in `finite_source/production/`.
* Wolfram Language 15 (Mathematica, or wolframscript with a local kernel) runs the `.wl` and `.wlt` files.

## Quick start

```sh
git clone https://github.com/Ailun-Zhang/horizon-resonances.git
cd horizon-resonances
python -m venv .venv && . .venv/bin/activate        # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
python -I make_manifest.py --check                  # every file matches MANIFEST.sha256

cd finite_source && python -I derived_numbers.py && cd ..   # 51 numbers of Sec. 3, App. H and Table 6
cd calabi_yau    && python -I derived_numbers.py && cd ..   # 117 numbers of Sec. 5, Apps. D.5 and E, Tables 3–5
cd figures && python -I figA_spectra.py && python -I figC_finite_source.py && python -I figB_cy_landscape.py && cd ..
```

The two `derived_numbers.py` scripts compare 168 numbers quoted in the paper with the stored data in under a second, and the figure scripts redraw Figs. 1–3 in a few seconds. Run each command from the folder shown. The manifest check skips the virtual environment and the other local files that `.gitignore` lists, so it can be repeated at any time. Scripts that recompute data overwrite the stored outputs next to the code: the redrawn PDFs, for example, differ from the released ones in their creation date, and the check then lists them as changed. `git restore .` or a fresh clone brings the released files back.

## Reproducing a specific result

Look up the figure, table, equation or section in [`REPRODUCING.md`](REPRODUCING.md). Each row names the script, the command, where the output is written and the value printed in the paper. Most checks read the stored data and finish in seconds; regenerating the data from scratch takes minutes to hours (see [Run times](REPRODUCING.md#run-times)).

## Precision

The finite-source solutions and fits are stored as decimal strings at working precision: 80 digits for the thermal solutions, 110–150 for the extremal amplitudes and 160 for the fits. Double precision is used only to choose resolutions, for diagnostics and for plots. The Calabi–Yau exterior solutions use double-precision boundary-value solvers, with the attractor data refined to 65–85 digits. Agreement between independent implementations is numerical evidence, not a rigorous error bound; the paper states which results are proved.

## Earlier package

Part of the finite-order calculations comes from the reproducibility package of earlier work (`Resonance_Reproducibility/`, 35 files). It is not redistributed here, but [`symbolic/author_package/`](symbolic/author_package/) checks a copy against stored hashes and reruns it; see [Earlier package](REPRODUCING.md#earlier-package).

## License

Code (`*.py`, `*.wl`, `*.wlt`) is released under the MIT License ([`LICENSE`](LICENSE)); data, run logs, figures and documentation under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## How to cite

If you use the code or data, please cite the paper and this repository; [`CITATION.cff`](CITATION.cff) has the same information in machine-readable form. Please also cite the software that the corresponding parts rely on: SymPy (A. Meurer et al., *PeerJ Comput. Sci.* **3** (2017) e103, doi:10.7717/peerj-cs.103), SciPy (P. Virtanen et al., *Nat. Methods* **17** (2020) 261, doi:10.1038/s41592-019-0686-2), Matplotlib (J. D. Hunter, *Comput. Sci. Eng.* **9** (2007) 90, doi:10.1109/MCSE.2007.55), mpmath and python-flint.

```bibtex
@article{ZhangZhou2026HorizonResonances,
  author        = {Zhang, Alan and Zhou, Ye},
  title         = {Horizon resonances, near-extremal thermodynamics and singular non-{BPS} black holes in {Calabi--Yau} compactifications},
  year          = {2026},
  eprint        = {2611.39093},
  archivePrefix = {arXiv},
  primaryClass  = {hep-th}
}

@software{ZhangZhou2026HorizonResonancesCode,
  author    = {Zhang, Alan and Zhou, Ye},
  title     = {Horizon resonances, near-extremal thermodynamics and singular non-{BPS} black holes in {Calabi--Yau} compactifications: code and data},
  version   = {2.1.0},
  year      = {2026},
  url       = {https://github.com/Ailun-Zhang/horizon-resonances}
}
```

Questions and reports of problems are welcome as GitHub issues.
