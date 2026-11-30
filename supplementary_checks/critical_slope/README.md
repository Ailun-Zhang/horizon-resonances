# Threshold log slope for a nonlinear scalar exterior

Run `python -I reproduce.py` in this directory with NumPy and SciPy. On CPython 3.12, NumPy 2.5.1 and SciPy 1.17.1 it took 0.9 seconds. It overwrites `thermal.csv` and `slopes.csv`. The last two fine-grid slopes are 1.44101238957 in both windows.

The potential \(v=1+(3/4)f^2\) in a flat scalar metric has \(v''(0)/2=3/4=c(c+1)\) and hence \(c=1/2\) exactly. The charge convention is \(Q=1\), and the outer boundary values are fixed at \(f_\infty=0.07,\ g_\infty=1\). This toy example checks the logarithmic slope 128/(9π²) of Appendix G.3. The finite-temperature fields in this record are for this potential.

## Numerical method

With \(x=\log[(u+k)/(2k)],\ a=1-e^{-x},\ w=\log g\), define \(n=\log(f/f_\infty),\ p=n_x,\ z=w/f^2,\ r=w_x/f^2,\ m=3/4\). The transformed scalar and focusing equations used by the collocation solver are
\[
n'=p,\quad p'=(m e^{-2w}-p)/a-p^2,\quad z'=r-2pz,\quad r'=(1-2p)r-f^2r^2-p^2 .
\]
At the horizon \(p_h=m e^{-2w_h}\) and \(r_h=-\operatorname{expm1}(-2w_h)/f_h^2-m e^{-2w_h}\). The two free horizon parameters are \(n_h,z_h\). A ninth-order Taylor recurrence from these same equations supplies data at a small positive cutoff. Dirichlet data are \(n=z=0\) at \(X=\log[(1+k)/(2k)]\). The coarse and fine residual tolerances are \(10^{-8},10^{-10}\), the cutoffs \(0.06,0.035\), and the initial maximum mesh widths \(0.45,0.25\). The mesh is subsequently adapted by SciPy. This formulation keeps the two primary unknowns finite or logarithmic as the horizon field and the horizon area correction become small.

The relative area excess is \(\delta s=\operatorname{expm1}[2w_h+\log(1+k)-\log(1-k)]\). Calculate \(\log\vartheta=\log k-\frac12\log(1-k^2)-\log(1+\delta s)\) directly, and \(\mathcal T=Q^2\vartheta^2R_{\ell\ell,h}= f_x(0)^2 e^{-4w_h}[(1-k)/(1+k)]^4/2\) using \(f_x(0)=f_h p_h\). The observable \(U=\delta s/\mathcal T\) includes the analytic background. For a warmer point \(i\) and a colder point \(j\) the reported slope is \((U_j-U_i)/(\log\vartheta_i-\log\vartheta_j)\). None of these computations uses the predicted value of the slope.

## Independent comparison

Run `python -I crosscheck.py` after the main script to use the separate Chebyshev and log-area implementation from `../marginal_heat/exterior.py` (about 0.5 seconds). It solves the same exterior all the way to \(x=0\) with 12th-degree panels and emits `crosscheck.csv`. Maximum relative differences from the fine adaptive grid are \(3.3\times10^{-13}\) in the entropy excess and \(2.1\times10^{-12}\) in the horizon gradient. The differences in the last two slopes stay below \(5.4\times10^{-11}\). The main script is self-contained and does not need the other record.

An analytic Wolfram Language check `Limit[(1-2 c) 2 (2c+1) Tan[Pi c]/(Pi c^2 (c+1)^2), c->1/2, Direction->"FromBelow"]` yielded `128/(9 Pi^2)`.

