# Integer-charge bicubic exterior

The scripts solve the four-scalar classical bicubic model with charges `(1440,0,0; 0,8,-6)`. The source adds 0.07 times the unit slow eigenvector to the attractor in the original scalar coordinates. The first axion component of that eigenvector is positive.

## Running the record

Run these commands in this directory, using Python 3.12 with NumPy, SciPy, SymPy and mpmath. The scripts locate the repository root and use the geometry and radial BVP modules of `calabi_yau/finite_temperature`. The shape equation, the integral sequence and the exact representative are checked by `python -I verify_p8.py` and `wolframscript -file check_sequence.wl`. They set `sys.dont_write_bytecode` before importing those modules.

```powershell
python -I verify_n1.py
python -I precision_check.py
python -I temperature_windows.py
```

| Script | Results written here | Approximate time on the supplied Windows machine |
|---|---|---:|
| `verify_n1.py` | `geometry_and_limits.json`, `thermal.csv` | 5 s |
| `precision_check.py` | `precision.json` | 30 s |
| `temperature_windows.py` | `temperature_windows.json` | 20 s |

## Geometry and extremal amplitude

`verify_n1.py` registers this new charge tuple with the repository's `cy_geometry.Geometry`. It solves the stationary equations at 70-digit working precision from the seed `(0,0,10,8)`, diagonalizes the metric-normalized Hessian divided by twice the critical potential, and fixes the source sign explicitly. A second potential evaluation uses complex periods. The metric is the direct sum of two copies of the Kähler metric. The output field `point` lists the two axions followed by the two saxions.

For each extremal profile an independent least-squares fit extrapolates the projected mode divided by $z^c$ with a cubic polynomial in $z^c$, using $z=u/g$. The output gives three fitting windows. The Legendre gamma-function coefficient gives $s=(1+2c)^2\mathcal R(c)|A_c|^2$. Typical results are `y* = (10.3565882722, 8.0861797738)`, `c_min = 0.142463593878686`, `|A| = 0.07017822219434` and `s = 0.001114637839296`.

## Temperature and tide

The degree-14 run solves for the thermal profiles directly in $x=\log[(u+k)/(2k)]$, with independent extremal elements in $\log u$. It evaluates the free energy by on-shell action quadrature with the repository's `cy_thermo`. The degree-18 calculation solves the thermal-minus-extremal field equations in $\log u$ with shared outer nodes, using `cy_difference`. Its endpoint derivative gives the differential ADM mass. Each calculation uses its own zero-temperature amplitude. The column `F_excess_over_Q` is $(F-M_{\rm ext}+S_0 T)/Q$.

The third calculation independently refines the extremal and each thermal profile using `cy_precision.PrecisionProblem`. It uses 48-digit residuals, 15th-degree elements and the exact decimal source. It computes the two ADM masses directly before subtracting, and records the logarithms of $k$ and temperature. All three calculations retain the horizon log area $L=2(\log g_h+\operatorname{atanh} k)$ and obtain the normalized excess with `expm1(L)`. The horizon regularity condition gives the scalar derivative from the potential evaluated at the full physical horizon fields,
\[
\phi'_h=\frac{G^{-1}d(V/V_*)}{4k g_h^2},\qquad
Q^2 R_{\ell\ell,h}=2\frac{(1-k)^4}{1-k^2}\,G(\phi'_h,\phi'_h).
\]
The prime denotes a derivative with respect to $u$. Each $U$ then uses the measured area, physical temperature and this norm. The CSV field `horizon_derivative_relative_residual` compares the regularity gradient with the one-sided spectral derivative in the target metric.

| $k$ | Expected normalized entropy excess | Expected $E_F$ | Expected $U$ |
|---|---:|---:|---:|
| `1e-4` | 0.000280601736352 | 2.58828604 | 51.68197821 |
| `1e-8` | 0.00000587679366255 | 1.00208906 | 14.87573401 |
| `1e-12` | 0.000000424624978412 | 0.99999552 | 14.82381521 |

For the percentage thresholds the third script brackets the warm crossing in half decades from `1e-12` to `1e-4`, solves for the crossing, and repeats on different direct-profile grids. The simultaneous upper $k$ endpoints for the entropy, free energy and tidal ratios are approximately `4.39826e-8` and `1.64671e-9` at 1% and 0.1%. Each has one crossing on the sampled interval. Probe-window estimates in the geometry and precision JSONs use a unit probe length and $a_1=2$ (Appendix H.4).

In a local Wolfram Language check, the following expressions each returned zero.

```wolfram
n = Sqrt[Pi] Gamma[c+1]/(2^c Gamma[c+1/2]);
r = 2^(-2 c-1) Gamma[-c-1/2] Gamma[c+1]/(Gamma[-c] Gamma[c+1/2]);
FullSimplify[FunctionExpand[r/n^2-Tan[Pi c]/(Pi (2 c+1))], 0<c<1/2]
FullSimplify[
 (D[1-Sqrt[1-k^2]/(rho+1/Sqrt[1-k^2]),rho] /. rho->k/Sqrt[1-k^2]) -
 (1-k)^2/Sqrt[1-k^2], 0<k<1]
```
