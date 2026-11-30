# D0–D4 saddles near the bicubic zero mode

Run the following command here with Python 3.12, SymPy 1.14 and mpmath 1.4. Measured computation time was 1.35 s on this machine, excluding interpreter startup.

```powershell
python -I verify.py
```

The script differentiates the D.6 four-variable potential, fixes \(p=(1,-r)\) from the angular stationarity equation at \(y=(1,t)\), and chooses \(q_0=\sqrt{X/3}>0\) from radial stationarity. It diagonalizes the axial Hessian with the scalar metric, computes a quartic approximation only to initialize the search, and solves all four components of \(\partial V=0\) on both branches. The stored \(f=e^Tg_{\rm ax}x\) uses a unit soft vector with positive first component. The generalized saddle eigenvalues are those of \((\partial^2 V,G)/(2V_{\rm sad})\), with \(G=g\oplus g\) at the saddle. Gradients in the data are the ordinary unnormalized coordinate derivatives.

[stationary.csv](stationary.csv) contains 20 solutions at five shapes and two precisions. [summary.json](summary.json) contains precision differences and a two-point extrapolation, linear in \(h\). The \(t=0.9999\) row should give \(h=0.000045937613132224\), \(f^2/h=10.493330970781\), and a scaled barrier of \(5.2483123251382\). At the two closest shapes, extrapolation gives \(10.49999999659\) and \(5.24999999947\).

[critical.wl](critical.wl) offers an independent symbolic check, from the complex prepotential at \(t=1,\ q_0=\sqrt6\). Run `wolframscript -file critical.wl` or evaluate the file with \(\mathrm{Get}\) in a fresh kernel. Real fields and positive saxions are assumed. It computes \(V_*=4\), a unit axion vector, an unrelaxed quartic of \(4\), and the relaxed normalized quartic \(-1/21\).
