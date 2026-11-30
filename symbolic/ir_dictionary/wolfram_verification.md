# Wolfram verification

Backend: Wolfram Language 15.0 (local kernel); the test report used a fresh kernel.

Inputs: `verification.wlt` (21 exact tests); independent dictionary inputs/results in `dictionary_checks.wl` and `dictionary_checks.json`.

Assumptions: real positive Q, k, theta; standard quantization Delta > 1/2; separated real boundary insertions. Generic response formulas exclude integer and half-integer exponents until limits are taken. General integer resonance uses m >= 1 integer. Gamma denotes the bulk tensor; Euler gamma is written Gamma_E in the report.

The first test run reported two structural-expression mismatches (expanded versus factored polynomials/rationals), with mathematically identical expressions. Rewriting these as zero-residual tests fixed the harness; no scientific coefficient changed. Direct Gamma limits initially emitted reciprocal-zero messages; the reflection formula gave regular integer series and message-free final checks.

+# Test Results Summary

| Metric | Value |
| --- | --- |
| **Overall Result** | Success |
| **Total Files** | 1 |
| **Total Tests** | 21 |
| **Passed** | 21 (100%) |
| **Failed** | 0 (0%) |
| **Total Time** | 427 ms |

## verification.wlt

| Metric | Value |
| --- | --- |
| **Tests** | 21 |
| **Passed** | 21 (100%) |
| **Failed** | 0 (0%) |
| **Time** | 427 ms |

Other exact outputs: R(c)=c+(log(4)-2)c^2+O(c^3); R'(2)=4/45; resonant response/analytic residues = -2Q gamma^2/9 and +2Q gamma^2/9; half-integer residues of R at c=1/2,3/2,5/2 = -1/16,-9/512,-75/16384.
