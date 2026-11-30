A local Wolfram Language kernel was used. The executed code is saved in `thermal_wolfram_checks.wl`.

The first output was:

```text
{0,
 -2 Pi th^4 (c1 + Log[th] (5 c1 + 2 c2 + 5 c2 Log[th])),
 0, 0, -144/625, -0.2304}
```

The zero results respectively verify the logarithmic collocation operator, the differentiated entropy expression, and recovery of the leading single-log coefficient after a free leading squared-log term. Assumptions were real `0 < k < u < 1`, `ell > 0`, and real `theta > 0`; the entropy normalization here is `Q=1`. The exact delayed-model coefficient is `-16(3/5)^2(1/5)^2=-144/625=-0.2304`.

The version query returned:

```text
{"15.0.0 for Microsoft Windows (64-bit) (May 19, 2026)", 15., 0}
```

This confirms the currently used local backend. It is not a version fingerprint embedded in the historical thermal integrations.
