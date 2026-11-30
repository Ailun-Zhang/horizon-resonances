# Artifacts and reproduction

Primary report: [REPORT.md](REPORT.md). Full machine-readable inventory: [MANIFEST.json](MANIFEST.json).

**Core artifacts.** `data/thermal.csv` contains 1,056 latest accepted points. Per-source JSONL files also preserve superseded convergence records; take the last record per index. `extremal_results.jsonl` and `data/extremal.csv` contain all 22 independent amplitudes. `data/coefficients.csv` contains the two extracted channels, predictions, errors and ratios. `data/*_extraction.json` retains every fit basis, coefficient and residual; `data/fit_stability.csv` is the compact comparison. `data/delivery_checks.json` records the final structural and numerical checks. Diagnostic PNGs are in `diagnostics/`; they are not publication figures.

The report layout check in `diagnostics/report_layout/` is a two-page A4 rendering at 10.5pt body text, with formula images generated from the Markdown LaTeX. Both pages were visually inspected; embedded text and rendered content agreed. OCR was not used. This PDF is a layout diagnostic; `REPORT.md` remains the primary report. The report source hash and page count are saved in `layout_check.json`.

**Regenerate.** From this directory on the specified machine:

```powershell
python regenerate.py
python regenerate.py --checks-only
```

The first command resumes/rebuilds independent extremal amplitudes, thermal scans and convergence tests, then regenerates extraction, the report and hashes. The second reuses saved numerical data. It does not silently rerun the independent Wolfram references. All writes stay within this directory. The original runs used Python 3.12 on Windows with a vendored copy of python-flint 0.9.0 (not redistributed; install python-flint 0.9.0 from PyPI). Other verified versions: Python 3.12, mpmath 1.4.1, SymPy 1.14.0, NumPy 2.5.1, Matplotlib 3.11.0, PyMuPDF 1.27.2.2, Python-Markdown 3.11.2.

For independent Wolfram references, load `wolfram_check.wl` in a Wolfram Language kernel and evaluate `auditRunReferenceSuite[absoluteWorkingDirectory]`; completed records are skipped. `audit.wl` contains the symbolic checks. `extremal.py --wolfram-code` emits the independent extremal checks; exact executed code/results are in `extremal_validation.json`. `audit_fit.json` includes frozen input data and independent QR verification.

**Integrity.** SHA-256 of `MANIFEST.json`: `ee652aa7ea792a0039ac4d52c78afd6f2200ac06ef1dd0d9b2f88ac1d1cb014c`. The inventory excludes itself and this index to avoid circular hashes, the changing run log, and caches. Compiled vendor runtimes and package metadata are included; install caches are not scientific inputs.

| Relative path | Bytes | SHA-256 |
|---|---:|---|
| `AUDIT.md` | 11154 | `1f301c975a5587d6d7ab04b5fd4243221239e1bae958cd11399f366a7aef2c7c` |
| `EXTREMAL_NOTES.md` | 6837 | `bed0d70eb75c5907e54d953c678934113c68984ca7f7226191252bed78d02ab5` |
| `FIT_PROTOCOL.md` | 4163 | `4eb30406e2114b6e0d26db49cd1c363c39d6f46513d2143687d13aaf5d435183` |
| `REPORT.md` | 8936 | `ce529bb85ce4f67ad90fb4d8c27576b5bde79def6c24a1bf5958f4772fbf7f9a` |
| `RUN.ps1` | 1101 | `e3d45ea7d331bf0910627c725d2705be64a9fb810d9eab81bece454725edf26c` |
| `audit.wl` | 2268 | `bded3ea146231542c10d95e2bcda5666cfd440e98305200d530b6d9951ad9bf8` |
| `audit_fit.json` | 135634 | `104e04a0aae47b2e4cb1630101b671a756386b43f2aa23dd587d494b3aa90c87` |
| `audit_results.json` | 3076 | `c8277f7fdf88e575d762646941e8d60fe42c045bf2de36a3fb06121386458be8` |
| `build_report.py` | 10018 | `c0d92ae7a2dfd4a807ce12e98c0f56716a9cbf2bd44f3729110f17ec24ba1d60` |
| `check_report_layout.py` | 2931 | `96e369940941e642f762ad042ac0c7b3ff2dae0b30f286875c4f5f5b28e3e7d5` |
| `data/coefficients.csv` | 22671 | `337a233d60e8b2b7068bb3d3c782ef20c95ada2cd539c779439039de28b7af2c` |
| `data/convergence.jsonl` | 28596 | `515de4f9f7b08c7f7a665664653140b8ac7a185d4084d1b3b5b34f47cd67fe7d` |
| `data/convergence.log` | 7594 | `42cf698877fb5aa6fef1f40fefa7fe0e9383e801c4c93db6aa8f589555ea806e` |
| `data/delayed_diagonal_0.05.jsonl` | 83583 | `65860d9f2a082d043290b9f2ba61748c3e40f48db11323a90aa24a7c819870ce` |
| `data/delayed_diagonal_0.05_extraction.json` | 506989 | `282d3a27a64eb4cd6b9ff605b12f28715fd37392489c76e1804eb9a94a36f549` |
| `data/delayed_diagonal_0.1.jsonl` | 83341 | `f54c6e6579590c2bf4b9d4880bbec9c12708e6f7cae23b6808d6e7fc817dda83` |
| `data/delayed_diagonal_0.15.jsonl` | 83373 | `3a9997fd4e77d521274e66e327f5a4a37e4ff09bda762160fbaf960ff00c230c` |
| `data/delayed_diagonal_0.15_extraction.json` | 506698 | `d21a8bb417c2eced344434307ed27225c26671cfcbd2eb843711bccc91eb6eef` |
| `data/delayed_diagonal_0.1_extraction.json` | 506809 | `d379e7ee9e1e2510f7dfb45c46264d4b013f947663b3b6ad287cd46a6f56da03` |
| `data/delayed_diagonal_0.2.jsonl` | 83310 | `b0ed6ebe91beb4beb2decd75f59c56b1e500902789f214e2d93e1bfaa2ff41a6` |
| `data/delayed_diagonal_0.2_extraction.json` | 506624 | `8c65efb0b8819da06a6465160d6cb28c725cab333a4360fe0cb82af6d9711663` |
| `data/delayed_diagonal_0.3.jsonl` | 83300 | `3c62b159fab34a66ee3f1c01743ed085cafbbda6bfeab529fb25e9b2c2b6a642` |
| `data/delayed_diagonal_0.3_extraction.json` | 506420 | `19dee57a2fa094ea9c132deecce110251f8af675a1ece21ff40d45ec08edf01a` |
| `data/delivery_checks.json` | 3001 | `ccb6a9271884778ee387cd1fdad8b87f38eb6153a905b038b116497a0db0d387` |
| `data/ensemble_pilot.log` | 3268 | `98928dfa134cad5cedfaaeef281892500d5c9d9b2b968297337b873c26d839fe` |
| `data/exp_axis_0.02.jsonl` | 75351 | `7733106ca772be89c8aa0134d8a4ab33f0d9b97b7282bd1da3f3dede9fcd98e3` |
| `data/exp_axis_0.02_extraction.json` | 507241 | `484fcc6873742685d5e507729d3be131dbe4543a6f8168f44a82cd49db310a13` |
| `data/exp_axis_0.02_fits.json` | 868810 | `865190beaa772ffbd38c01f17be0398cfbfe7c41806c59bb48ac6c31116d2e56` |
| `data/exp_axis_0.04.jsonl` | 75352 | `61acd5d11d3e234e70304a3d588373f0c9b5877dcae0d626e9f8a68b55f36380` |
| `data/exp_axis_0.04_extraction.json` | 507063 | `c93fd79dc9f0ac43577e7f6f679937d98fac1e555f1302871f2eb83f693487c0` |
| `data/exp_axis_0.08.jsonl` | 75288 | `e4e0d522242f0c06fce707c2adc322c1c8710d8fff57307c28c9a5ec748a08ea` |
| `data/exp_axis_0.08_extraction.json` | 506752 | `44d10f9c6531251167a09bfc31ec4f73c2571f3f69cce083259bb95c35e1a417` |
| `data/exp_axis_0.12.jsonl` | 131711 | `8b62d22e1daeff71137e687fdaede62448d504550b8ed3fc9c2fd80dc97a8622` |
| `data/exp_axis_0.12_extraction.json` | 506585 | `7ee1ca9b030850b326043bbbc0c4d6dcc3eeb482d5209132626a884e08a56eb1` |
| `data/exp_axis_0.16.jsonl` | 75177 | `4bbcfc774fd6e5aed761873e51a11c1598d2e92afb509a3e264e0d2c5fe72eba` |
| `data/exp_axis_0.16_extraction.json` | 506540 | `8377d2be64ab78d75d53b793e41081cda5d93c75a29b77569b51c01eb6cd2384` |
| `data/exp_axis_0.2.jsonl` | 75126 | `62cce4d930895f968aeb176da34ca6f9c0202ac1e9822c7baef73ebda5b4ba76` |
| `data/exp_axis_0.2_extraction.json` | 506340 | `c95244942337614bc9e0a613945bdb2c882954dab2ef9583d570085be455fadb` |
| `data/exp_axis_0.3.jsonl` | 75109 | `5ec940fa66dc78930630883c06d0e7d454da42259c5387bf392e1890919edc56` |
| `data/exp_axis_0.3_extraction.json` | 506083 | `4f30ebb40c85cbdb76515441c26da9bfd78275de7304d6338f055f08c316011a` |
| `data/exp_generic_0.02.jsonl` | 79141 | `c6db1e8bcd41d68526f22db3ea38b5669808ce95c1df1c41512e913a189eb177` |
| `data/exp_generic_0.02_extraction.json` | 507236 | `3fce5d20fc5d9e4ac09472a74d48b49ea31015d36944f65f350d704b1dc7b486` |
| `data/exp_generic_0.04.jsonl` | 103836 | `d766af40b99ba6a3c34bd7d11d6a0361e09041ffa19e77ba63a9a83ba5920ba7` |
| `data/exp_generic_0.04_extraction.json` | 507042 | `979e3fab534e03f7d2af97d94e3bf9817e1c31013c1193515292d90785dcaa19` |
| `data/exp_generic_0.08.jsonl` | 148323 | `4798c9058eedb9ca0dcbb608201cc1574e68c13254b646c072ba6ea9c16ccafc` |
| `data/exp_generic_0.08_extraction.json` | 506781 | `f641c09a8530772aacd5754efc53d5d369ae967eb2243c5c7ef935b645ca7a9c` |
| `data/exp_generic_0.12.jsonl` | 154756 | `df85cc0655128e5a48ec651b81640f4741e6b1502e50caec18089508becfb92a` |
| `data/exp_generic_0.12_extraction.json` | 506660 | `0e5afa334f0281a81cf9c10d54fe7971720b26653000b0811b2dc7936cda40a5` |
| `data/exp_generic_0.16.jsonl` | 82261 | `a20ea85f89414aaea3501703c7fe615f23fc30397b4047e0f4a9f94771dd9a92` |
| `data/exp_generic_0.16_extraction.json` | 506509 | `d2d61204772cdfbe0881e3ed7bef7e9838dfa8901ce4fb30f5bc7237570a27a2` |
| `data/exp_generic_0.2.jsonl` | 78866 | `87387b2c4cf2c2415b8c93a2ead57609116763b284973d5de835c1f0c7b0920a` |
| `data/exp_generic_0.2_extraction.json` | 506456 | `338d0e41dcb24e5f7aeb1b9a5069a738209ed9af1d25523d8e35b19e1365f16a` |
| `data/exp_generic_0.3.jsonl` | 78884 | `de671d139a2db64e93b3f85808100433f2ede5b528ad365c6be3d60e638f9155` |
| `data/exp_generic_0.3_extraction.json` | 506274 | `84d2f66744cb72b8364d88d576602c9e3a3f7db3fcd220fa1c2784364a1049ed` |
| `data/extremal.csv` | 34507 | `ce06ab58a969a85311d3367b45539bc6bb42455598ed57d1f074915ff2376c23` |
| `data/fit_ensemble_high.log` | 4010 | `badf23ff649a4c6bbbe18ce4e62d40b12e106d65b734af751966cc474070fbe7` |
| `data/fit_pilot.log` | 17494 | `dc191e54e7f162a42505d9b08166d7302c119c43ba4d10ada44727b974eae460` |
| `data/fit_pilot2.log` | 5270 | `06d2a7379f0307fbf126854db300494ec49aa8b66cffa298206019281df26a07` |
| `data/fit_stability.csv` | 267342 | `fd52d47d480afd07db339575118d6a85ca6bd757debc0d619b924f585c73c8e9` |
| `data/leading_log2_investigation.json` | 176397 | `340bbf573f3878f6fa21198343234bcd37b7a7c0e991cb13096679df47bd05c6` |
| `data/leading_log2_investigation.log` | 3508 | `badb170248bb263cb44e37a8c6f3e7e22be1405cc0009405eae1bef69b42b8d3` |
| `data/log2_pilot.log` | 2468 | `f79ed1591c665e774cdb84d5bf070d60fb36e4edf776d3238f68c6abdb51bdae` |
| `data/qr_final_stress.json` | 1540 | `54fdcb92353fcfa91a3f85c8007199eac63facb558e3100228184f17fef85d51` |
| `data/regeneration_check.json` | 240 | `c34f7e3f877a0000c173cf92b7ba20852349051beb0bcbcb039daaf45ae1934e` |
| `data/regeneration_check.log` | 0 | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `data/rejected_resolution.jsonl` | 398966 | `9439528501de0c8cad645aacd546dd23e480b902687da71e65f075fbd09d8e9f` |
| `data/results.json` | 35847 | `11bc1d687121fe63e8465825d98cfab6a169a746cf0d4b616bc71eb9e1928b0d` |
| `data/scan_delayed.log` | 11960 | `e82148bda65e1d7573eacbd45e68772bacbc0626fbe488fdd6441030f2b1e85c` |
| `data/scan_delayed_refined.log` | 21122 | `6c03f6e96b0155a7b0bbe74ce5c1a828417d2e2dfcc634d6d335aca8d8a7e5a5` |
| `data/scan_exp_axis.log` | 16374 | `f3f47b986cf5865e63c2f13059ca92583c16642d5aed0fd83385c27489b9bd64` |
| `data/scan_exp_axis_refined.log` | 23224 | `4d728f888665e135f184ed094c5e8e3938b8de9919130a9cef8bed03f68ae3f9` |
| `data/scan_exp_generic.log` | 24872 | `151a3039250489b2276c146210a0fb1a7bbccf82522f882260ee87481cfbfc50` |
| `data/scan_exp_generic_refined.log` | 31774 | `4a6b28e59c7fcfb848c4936c6efb4b923536754f221b9f3757f3490a90ecf38c` |
| `data/scan_t3.log` | 17268 | `742f7fb3c2d72bbb75abf082b310a3bb05e6a6046315de5d75fd5e53b7169ac1` |
| `data/scan_t3_refined.log` | 5058 | `91f1c07c9e7b2bdf56aeb226eecb3ccd6903ca9a718f9537bd15e6b20faf6d17` |
| `data/summary.log` | 5426 | `c8a0a5bd4cfc25cba16cf4d061c252a7acccc0e71a12301f91ce2209e0dc91db` |
| `data/t3_axis_0.05.jsonl` | 78747 | `1e22e96915252ad150499794220d6a81954244ceb8a18d0cca1abbb6e6777a83` |
| `data/t3_axis_0.05_extraction.json` | 506843 | `d7a962a1ecdad1e053cd0fe3a265b5133a9c428d655b188661062130570a098d` |
| `data/t3_axis_0.15.jsonl` | 78620 | `f46b05492353f69ada8ef4b880b6522dc5038e1eca5e4d390ac523bfad4b85cb` |
| `data/t3_axis_0.15_extraction.json` | 506502 | `27d3d3b7fb841e33b43e43fba4fff90e0d07db3c8075ac631ee9434ee0c93fb9` |
| `data/t3_axis_0.3.jsonl` | 147202 | `98aa34967ff642712db4086708dc4f71308882e97d39c89e413bc9fce1bb8d0e` |
| `data/t3_axis_0.3_extraction.json` | 506273 | `25bcfaf43ef1a6488f16fcfcf46579fb6e2496124b218bd110a8b4360fd6916c` |
| `data/thermal.csv` | 1426394 | `417fcaccc04116dc0a52b24c2e57dcfbc44852161ca7ff8fa4f78ef27d2b810b` |
| `data/thermal_validation.jsonl` | 9360 | `ec0ef3d4a723186d89c2d26e74a806e693512330e6961c1de90628140d0d36b8` |
| `data/verify_delivery.log` | 6008 | `d985b971a391c51ae09f614eeeb1795221ae444434fc5d4ab190e017e3d29c17` |
| `data/wolfram_collocation_comparison.json` | 554 | `afa363ed644c644e9fff5fe3ad421b74230366a715aa7d6734a04661965bcf2a` |
| `diagnostics/fit_residuals.png` | 109616 | `b5e256c8dfd3f6a5ec3ff95e6f07ba9cda9ff28269763f64a6826c8362737ad7` |
| `diagnostics/ratios.png` | 84541 | `1a5bace9a264ebf03048d0d85e3cacc4c48aaab8ed19d6eda4e65fab114b6797` |
| `diagnostics/report_layout/layout_check.json` | 458 | `218bc6df4740eb10f5d8a9f3e8f85ddba1b8b53e46d11dd80944af2051d8a28a` |
| `diagnostics/report_layout/math_0.png` | 4954 | `8597bc139e09256da6f92061698330ba53b6dbc469a18ff350d8060b98eccd13` |
| `diagnostics/report_layout/math_1.png` | 2569 | `2833798e20a572250cfe1ba5a637e4f91b122820efe512b175a8925c3c748062` |
| `diagnostics/report_layout/math_10.png` | 13472 | `b79dae482911e1f83b0badf58930062d33ac97af1167e05c185579388df184d8` |
| `diagnostics/report_layout/math_11.png` | 9596 | `7e60d55d8a3041a3beec2092bd0e3cf21fa69e276381952ff328e17b59947efc` |
| `diagnostics/report_layout/math_2.png` | 4191 | `be3f3004a5d0d58430bc4ba5fd152e23e5bec5f437d25c2d145a31092a0867e5` |
| `diagnostics/report_layout/math_3.png` | 2147 | `efa9ecaa4b2e89f8f198d4af3e3be2eb6fb42f16ab65d05a24c9fbd016462582` |
| `diagnostics/report_layout/math_4.png` | 1720 | `e2538b7b5cacfa628812d1e1b4482a0bbdd2d142b01c956240f7efc7669bd3a7` |
| `diagnostics/report_layout/math_5.png` | 2623 | `f920389e90894aeecbb412a2cbed060cbb957863109289f12fa7a93139b680f6` |
| `diagnostics/report_layout/math_6.png` | 6036 | `fcd82d259c7e39f0a096e01269e9808e9b13b7d6d374d1bda350eed4129997e5` |
| `diagnostics/report_layout/math_7.png` | 3599 | `5f48945bad5a274c0d8a680932ab6595740a8e5462084a4d4be123c9c0cef34d` |
| `diagnostics/report_layout/math_8.png` | 14833 | `cb6f6e8e7f80c0f1171ae2c31285786cde46c71d077f5531ff51ec33efc1599a` |
| `diagnostics/report_layout/math_9.png` | 6841 | `32ae22ecef68b9811d652140296f24ba61b4784626b19d0de478c3a6436ada21` |
| `diagnostics/report_layout/page_1.png` | 299680 | `3faa9d2fb02e83d8ac813ed8583f7c3410dc277e6f033c62880f6b3c1202c4f0` |
| `diagnostics/report_layout/page_2.png` | 231174 | `80357da61034100ed14f75bbd056d41e9da44642ab2ab2742253ec042a162d41` |
| `diagnostics/report_layout/report.html` | 15569 | `62ae78f3800de6a95d6be5a12ea178de63306c929965b9106b17dedf2c246f36` |
| `diagnostics/report_layout/report_layout_check.pdf` | 1636770 | `a3915cf14b5cac11ae5c6494a29ce66f3dd24032f530fce9d93c2d693ce703bb` |
| `diagnostics/source_truncation.png` | 51586 | `08a333520cdb17216d81def1d512a6f632eae0b1f3bb88668e33bf11d3e8a4a4` |
| `diagnostics/visual_review.json` | 1155 | `a3f22c18bd0a7a384a0a61f3178c50d3421fa11e7c47c0eede4623903fa62329` |
| `extraction.py` | 4729 | `40e9e469a5d1fbdbcdc22717b613bf0eab58e36c368de7fbff5c054a2bb138b4` |
| `extremal.py` | 18212 | `13c4dbe8de9357ecb8ea6131d132521d3da7b170f029965b318dcf531b3a329a` |
| `extremal_results.jsonl` | 39814 | `fba8c6e0760ee9a7dbf4defe78a484c023ea1813b9e065d6c16784155d35c36c` |
| `extremal_validation.json` | 17380 | `2c0a51dd42f82a3ae963361b86c13872cd6b374dbbca7968f6bbd0c35b2b61a0` |
| `make_manifest.py` | 4464 | `b1e25177d2cbf6479595f74f13d3466ef48d0d14e82f827a54749f41a8b16a7d` |
| `regenerate.py` | 688 | `5ae11ab7835b03c59dac4c35ef2bef721594424ebb3fd3d5211def86b76e1a66` |
| `run_scan.py` | 2577 | `5a3d6b35e7653403928ff6baf9127b4d51b3e765b1b611b8db9f05ada58cc87a` |
| `summarize.py` | 8258 | `8577913e46921e559be2708ffe65295ba1836999c5511b851d65a0e217544a24` |
| `thermal.py` | 9833 | `cbbd931f1e67052b3efd2dd5f3a4ec3abc99139cf9c85c3b4c1e4c3bef95fc76` |
| `validate_fit_qr.py` | 1747 | `d58c5ca9a35ce88ace94c082d52bfc9d230f7f3b522e3c01f92128ec8878e8c0` |
| `validate_thermal.py` | 1127 | `346c7e220518c10f11138102c1ef4b95e328d914946984654150d62b90e6b7fb` |
| `validation_wolfram.jsonl` | 9214 | `db1ac2dc6d5497c23bea37ed04ed017a07b07486790c521c3fc4268da03f4499` |
| `vendor/flint/flint_base/flint_base.pyd` | 271360 | `cb8fffb322708f770b73d0ec4d322cb0e85b396ec02ca282770109e19b23cb7a` |
| `vendor/flint/flint_base/flint_context.pyd` | 87552 | `88d83bdf31add7779e8f9e15185d18977cb3d32ffc144a55c6f69fa6682a1112` |
| `vendor/flint/functions/showgood.pyd` | 81408 | `593b6d6cc9986128e757743d371b253bb8f9ea93e2beb55c62626c98b9694053` |
| `vendor/flint/pyflint.pyd` | 23040 | `f1427349d712cb17a6aa1cd19dcce469417462fa66bd7edd6d049b5d11138a55` |
| `vendor/flint/types/_gr.pyd` | 410112 | `2e546f92c5188e0d018534acaeebfae194fa24784519b80fc5309a3f4405cc9c` |
| `vendor/flint/types/acb.pyd` | 359424 | `6559277133403ebdc06730c50f2768570568ce0a2d5d9084d527f5d85ed0b93c` |
| `vendor/flint/types/acb_mat.pyd` | 133632 | `7101fb1549d94da162bd029d1e5278d7637018288dce6f41a037fda3004ca716` |
| `vendor/flint/types/acb_poly.pyd` | 110592 | `27997d1dce6e869e1242b0f4d985a0d203e751d751cfa99e0735085fc97f6d3f` |
| `vendor/flint/types/acb_series.pyd` | 163328 | `353a75b54fcf83530b3c5633ff7c2ebfcea05724665ea0b67c370524fca12595` |
| `vendor/flint/types/acb_theta.pyd` | 57344 | `17c886333765f18328b1534726f9c873f5f8a549bbdd8804a800b62ac8a62fda` |
| `vendor/flint/types/arb.pyd` | 322048 | `8216e9ab3fd7358234bbc3aec620998bf4a637ed93baadb2acfabd0a82428360` |
| `vendor/flint/types/arb_mat.pyd` | 125440 | `ae68a710f826366d0f0ece01f79fbf8d4a97fae7de34f0f16eb0ed740590c821` |
| `vendor/flint/types/arb_poly.pyd` | 103936 | `ae58bff417d89274132a0daee15eee0dc8db3f685d2b32c0b002d0d3c9d3d795` |
| `vendor/flint/types/arb_series.pyd` | 163840 | `123464b87628208dc2586ef71e3b8d481f7e2b1e601d3e89de579b6d02d864a4` |
| `vendor/flint/types/arf.pyd` | 88064 | `50581c442f4122301c4cf4e0324b97b5596ce399319cd72299307df69372a86e` |
| `vendor/flint/types/dirichlet.pyd` | 78848 | `a57a1046bf7ae0fbfa08f625530d8eb6a56bffdf6ba3be0d4e97bcfff7ae2381` |
| `vendor/flint/types/fmpq.pyd` | 99328 | `b480310ef0126c937170650dce5bc30442b0d6b3cb0560d2751edd93928ce15b` |
| `vendor/flint/types/fmpq_mat.pyd` | 92672 | `069c658fb7c984483f7befe451157da22722c367d456aa49aa127818d6055b56` |
| `vendor/flint/types/fmpq_mpoly.pyd` | 214528 | `5ee8fc039915ecbb1a1bca4be6a989e4dae5f446b38f0ed886c02509492ecd25` |
| `vendor/flint/types/fmpq_poly.pyd` | 141824 | `eb5f00243b93a49d86b4c6080cfc2f49e8afa4fe1e22bc8435a16f2aa8a08087` |
| `vendor/flint/types/fmpq_series.pyd` | 109568 | `6ace0c8ac7860484a9b9c9dced6b8b9b89122be54d8f1becb1cfda8c21b24fad` |
| `vendor/flint/types/fmpq_vec.pyd` | 69120 | `ed9c98cd497750def04fc955459f5054bc053a2597321cdb4a0f9466cc152af1` |
| `vendor/flint/types/fmpz.pyd` | 135680 | `98c1791d1374d067e7af124a7e2235f787ac20a0c784d7e6effaad46c526a53d` |
| `vendor/flint/types/fmpz_mat.pyd` | 135680 | `71d70ab91529fbe050e6e864f4a6029c24c6a0548d4fe559f84ff2f9b631046c` |
| `vendor/flint/types/fmpz_mod.pyd` | 95744 | `0f6b76557c4bfb80367ae216082a924fbdf736151c34490875fed8173c05d4f3` |
| `vendor/flint/types/fmpz_mod_mat.pyd` | 130048 | `6611f0be6a2d3467b0d37b1dd7a1eaad91749d213fa5ef5cef8b96a74543b383` |
| `vendor/flint/types/fmpz_mod_mpoly.pyd` | 211968 | `59cf2971a08f9e029e18964d43757e217aa2ff5b20e7cf88d33b6c5b6529865c` |
| `vendor/flint/types/fmpz_mod_poly.pyd` | 228352 | `a23719e0d70ff4d15fbd3fba615a4a37aec2eedefb54c23ddb868be8b792a423` |
| `vendor/flint/types/fmpz_mpoly.pyd` | 228352 | `cc98e6373791ca6c802ae6d8a03990033f402da6e1ca909a30273b976428b721` |
| `vendor/flint/types/fmpz_poly.pyd` | 154624 | `62282cb1b2ebb98bf74f2fa2a41d35d6ec2574e345736c126328ce3cc59180f0` |
| `vendor/flint/types/fmpz_series.pyd` | 86016 | `472ab331df82e2fe1d0c03c4a844b63fc6bbaffa5dd73304b174b800cae048cf` |
| `vendor/flint/types/fmpz_vec.pyd` | 72192 | `f8c3c4a09bf4de5b33a56f41041f3042387665f776e09ebab78b7319d5f65d4b` |
| `vendor/flint/types/fq_default.pyd` | 140288 | `d0e1f8dcb793950e4943ef207f6fe7856c7ff990671ce3bdd368b39abf2750ca` |
| `vendor/flint/types/fq_default_poly.pyd` | 232448 | `c3d07a44a8bdaa10e521809529137bdfcf2f23116c3ec2b5da4b53a220280e62` |
| `vendor/flint/types/nmod.pyd` | 71168 | `d2db1c5a790978e341a811ed3d6f5e14181e2bf3526e77020470c41671060dd7` |
| `vendor/flint/types/nmod_mat.pyd` | 98816 | `665bec3b90f0959a6de7604136dfbcd429defb5079de74448168b130de007f3d` |
| `vendor/flint/types/nmod_mpoly.pyd` | 209920 | `bfa9a70724c4fd13f4ee6d0a3c66b58f4cbbc207d26e58f44c3d506fb8fdcccd` |
| `vendor/flint/types/nmod_poly.pyd` | 170496 | `4ad643d2d9c1fc22008d3d7e3890e2cf0986f057ff8453bd2b0ceb65ee7dd53b` |
| `vendor/flint/types/nmod_series.pyd` | 46592 | `7b318b370791acc2e145e9ee69b06575db721b4298b4fbe8a5e269483bd95036` |
| `vendor/python_flint-0.9.0.dist-info/METADATA` | 24779 | `5916181439cbc4d71a2e033aa50f8809cff66a641879da630023500eaef34901` |
| `vendor/python_flint.libs/libflint.24.0.0-9b2d98b6da8eded35def7bc3b288ff65.dll` | 14806405 | `aac725ed1c5dbb74c57230dda97634a87d6475e46acd54b3849d16c134a23e57` |
| `vendor/python_flint.libs/libgcc_s_seh-1-ca70890bbc5723b6d0ea31e9c9cded2b.dll` | 143872 | `4661795a1debb1448f2ccfecc054fc369561f44c616ff3dfa25650327555037f` |
| `vendor/python_flint.libs/libgmp-10-b84ebdfad40b1a203ac4096a9c8425c2.dll` | 1085401 | `b84ebdfad40b1a203ac4096a9c8425c288d88f1ebc71e052e048ada8a46975b0` |
| `vendor/python_flint.libs/libmpfr-6-681398cede0f6f27feb0cbd931b38241.dll` | 903030 | `dddd060671cc9adfd6e7c78b44b0daff3957abe9f4831212805aebf4cd7bff05` |
| `vendor/python_flint.libs/libwinpthread-1-f5042e8e3d21edce20c1bc99445f551b.dll` | 55808 | `f5042e8e3d21edce20c1bc99445f551b89212403164e9388d2c6f48d6d6bcb78` |
| `verify_delivery.py` | 4127 | `e70ac1645be432bd13c4543a3024bd9575a6451c72bd05156c11a17387b9cefa` |
| `wolfram_check.wl` | 4947 | `4dbbf5c505ad7f861eb58b95498301d96498750575aae8de78317b9162d774bc` |
