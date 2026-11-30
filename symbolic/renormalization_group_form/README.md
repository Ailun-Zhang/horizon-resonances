# Hamilton–Jacobi and renormalization-group checks

These calculations support Appendix B.8, Eqs. (B.17) and (B.20)–(B.22), Appendix G.3, in particular (G.29)–(G.33), and the field-strength regularity check in Appendix A.4. Both implementations work at fixed charges and use the small positive temperature branch when comparing the near-extremal expansions.

Run each command from its implementation folder. Python uses the [repository requirements](../../requirements.txt), and each Wolfram file can be evaluated in a fresh kernel with `Get`.

## Implementation A

| Command | Check and expected output | Run time |
|---|---|---|
| `python -B verify_derivations.py` | Checks the fixed-temperature conversion, fast exchange and mixed residues, the Legendre response and a cubic radial-action coefficient at 95 decimal digits, and the electric field-strength logarithm. Prints the results retained in `verify_derivations_python.txt`, including the electric squared-log coefficient `20*p**2/3` with `p = Gamma(A,A)` for one fast mode. | About 5 s. |
| `Get["verify_derivations.wl"]` | Exact checks of the exchange coefficient, conversion, Legendre identities and field-strength logarithm. Returns 27 passes with an empty failure list, as in `verify_derivations_wolfram.txt`. | Seconds. |

## Implementation B

Run `python -B FILE.py` for each row. The corresponding `FILE.log` captures stdout.

| File | Check and expected output | Run time |
|---|---|---|
| `s1_hj_checks.py` | Hamilton–Jacobi equation for RN, polynomial linear modes, cubic forcing and the first-order Legendre transform. Residuals vanish. | About 4 s. |
| `s2_recursion_12.py` | Resonant recursion through weight 12 and the mixed and sixth-order coefficients. The exponential-model values include `-16/75`, `128*sqrt(3)/375` and `-8864/28125`. | Extended symbolic run, more than 90 s in the smoke-test environment. |
| `s3_single_field_checks.py` | Single-field `c = 2` logarithm and the first three half-integer residues. Prints 1/8, 9/128 and 225/8192 for the latter. | About 1 s. |
| `s4_direct_quartic.py` | Direct quartic calculation at fixed `k`. The `k^5 log k` coefficient is `-4*gamma**2/9`. | About 6 s. |
| `s5_nonlinear_law.py` | Legendre asymptotics and horizon normalization, the nonlinear cubic source coefficient and its fractional temperature power. Finishes with `ALL OK`. | About 6 s. |
| `s6_legendre_conversion.py` | Converts even, resonant and fractional powers to physical temperature and checks the induced entropy terms. Prints the exact RN series residual 0 and a successful fractional-power check. | About 6 s. |
