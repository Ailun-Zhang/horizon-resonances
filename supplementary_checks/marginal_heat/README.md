# Positive-quartic marginal exterior

Run `python -I reproduce.py` from this directory. CPython 3.12, NumPy 2.5.1 and SciPy 1.17.1 produced the two CSVs in 1.9 seconds on the verification machine. The five fine-grid heat/tide ratios, in order, are 4.0138798149, 4.0023158099, 4.0002578327, 4.0000230447 and 4.0000002289. The scripts operate entirely within this record.

## Equations and observables

The model has \(G=Q=1,\;v=1+f^4/3,\;f_\infty=0.4\). Define \(x=\log[(u+k)/(2k)]\), \(X=L-\log 2+\log(1+k)\), \(L=-\log k\), \(a=1-e^{-x}\), \(w=\log g\). The independent collocation implementation in `exterior.py` solves the scalar and focusing equations of Appendix A,
\[
a f_{xx}+f_x=\tfrac12 v_f e^{-2w},\qquad
w_{xx}-w_x+w_x^2+f_x^2=0 .
\]
Impose \(f(X)=f_\infty,\; w(X)=0\) and the smooth horizon data \(f_x(0)=v_f e^{-2w_h}/2,\; w_x(0)=1-v_h e^{-2w_h}\). The metric equation at the horizon is evaluated as \(-\mathrm{expm1}(-2w_h)-(v_h-1)e^{-2w_h}\). This avoids loss of digits in the constraint. Each Chebyshev panel shares field values with its neighbor and enforces continuity of each first derivative.

The coarse grid uses degree 12, growth factor 1.50 and maximum width 110. The fine grid uses degree 16, growth factor 1.35 and maximum width 65. Both cluster near the horizon and the outer boundary. At \(L=10^4\) they contain 1345 and 2849 nodes respectively. All arithmetic uses binary64 on logarithms or small variables. RN corrections proportional to \(k\) are negligible at \(L=1000,10000\) (each \(k<10^{-434}\)); \(-L\) is retained when computing the physical temperature there.

The logarithmic horizon area \(z\), normalized entropy excess \(\delta s\), temperature and tide are
\[
z=2w_h+\log(1+k)-\log(1-k),\quad
\delta s=\mathrm{expm1}(z),\quad
\log\vartheta=-L-\tfrac12\log(1-k^2)-z ,
\]
\[
\mathcal T=Q^2\vartheta^2R_{\ell\ell,h}
=\tfrac12 f_x(0)^2 e^{-4w_h}\big[(1-k)/(1+k)\big]^4 .
\]
The tide uses \(R_{\ell\ell}=2(\partial_\rho f)^2\) and the scalar horizon regularity condition in the normalization of Appendix A.

At fixed \(x\) there is no explicit endpoint \(X\) in the equations. Differentiating the two outer boundary conditions with respect to \(X\) gives the linearized boundary values \((-f_x(X),-w_x(X))\); all other tangent residuals vanish. The solver reuses the converged Newton matrix for this derivative, then multiplies by \(dX/dL=1/(1+k)\). The primary heat capacity is \(C_Q/S_0=d(\delta s)/dL\,/\,[d\log\vartheta/dL]\). Both the regular horizon derivative and the integrated entropy excess stay well resolved.

## Files and estimates

`thermal.csv` records the central solutions, the relative entropy, the scale-free horizon gradient \(f_x(0)=2k\partial_u f|_h\), the normalized Ricci tide, heat capacity and ratio. `difference_samples.csv` contains the 20 shifted fine-grid exteriors for a second, centered estimate directly from the excess and \(\log\vartheta\). The two-point columns use shifts \(\pm0.001L,\pm0.002L\). The five-point derivative combines all four offsets and is independent of the tangent solve. The maximum absolute two-grid difference in the tangent ratio is \(2.3\times10^{-11}\); the five-point check differs by at most \(5.3\times10^{-10}\). The grid changes in the excess and \(f_x(0)\) are below \(1.7\times10^{-12}\) relative.

A Wolfram Language algebra check gave `{True, True}` for the transformed scalar operator and the normalization of the tide, using \(x\ge0,\;0<k<1\) and real \(w\). The CSVs come from the independent numerical solves.

