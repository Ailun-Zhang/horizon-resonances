# Artifacts and reproducibility

Final record-local inventory, 2026-11-03. All paths below are relative to this folder. The earlier model-probe record (`symbolic/model_probes/` of this package) was read only; no executable dependency imports from it. REPORT.md is the final report. It was printed with XeLaTeX to four A4 pages (11-point main text, 9-point tables), with no overfull boxes, and all page renders were visually inspected.

## Accepted evidence and limits

- data/*_certified.json: 910 final physical-domain-checked stationary representatives at 65-digit working precision. The word certified in filenames means numerical acceptance, not interval arithmetic or exhaustive mathematical certification.
- data/attractors.csv and attractors_large_volume.csv: complete root inventories; the latter has integral transformed charges, min(y)>=3 and D>=30 for every row.
- data/*_attempts.jsonl: all 9600 seeded discovery starts, successful and unsuccessful. Discovery/statistical ensemble and refinement are distinct.
- data/*_quartics.json, structured_families.json, statistics.json: relaxed quartic classification, phase families, continuation successes/failures and finite-sample statistics.
- data/*_alpha.json: corrected continuation histories at classical D=10,30,100; failed targets retain intermediate steps. degree18_alpha_fold.json is a bounded local fold diagnosis, not absence of all corrected roots.
- flows/: accepted full unaligned exterior CSVs, residuals, fit-window diagnostics and plots. Raw fast projections contain nonlinear contamination and are not homogeneous amplitudes.
- zero_mode/: exact and independent Wolfram quartic/phase/spectrum/alpha proofs; full aligned exterior and dense mesh comparison; displaced corrected minima. ZERO_MODE.md lists accepted evidence.
- verification/: independent direct-prepotential Wolfram reconstruction, guarded polishing, connection and fold checks, report review, print preview and the returned Wolfram outputs.
- literature/: primary PDFs, embedded-text extraction, page metadata, retained renders and visual inspection record. A rerender does not itself constitute a new visual inspection.

Rejected/superseded records are deliberately retained: data/degree8_superseded_unconstrained_refinement.json and degree12_superseded_unconstrained_refinement.json contain flat-orbit representative jumps outside the cone and must NOT enter results. zero_mode/log_flow* contains an initial inappropriate BVP boundary trial; full4_validation_failed.json and aligned_full4_profile_failed.csv retain a failed spline extrapolation; alpha_displaced_results_trial2.json retains a rejected eigenvector-sign duplicate branch labelling. Use alpha_displaced_results.json for displaced minima. Older logs record the corresponding investigations. The final acceptance checks are QA.json (45/45).

The independent report review was completed before a few identified typesetting/numerical qualifications were applied. REPORT.md contains the corrected tidal denominator, epsilon spacing, full-spectrum alpha shift .00580, and the newer dense exterior comparison <8e-11 at 20002 points; the original audit receipt remains as provenance.

## Rerun commands

From this folder in PowerShell:

```powershell
python -X utf8 rerun_all.py
python -X utf8 rerun_all.py --full
python -X utf8 make_report_print.py
python -X utf8 build_manifest.py
python -X utf8 verify_manifest.py
```

The default rerun checks retained data; --full regenerates numerical outputs and logs, including the ODE solutions. Exact formula derivations can also be rerun individually with zero_mode/derive_quartic.py and zero_mode/phase_check.py (the latter is slower). Main entry points are cy_core.py, scan_branches.py, refine_scan.py, quartic_inventory.py, structured_families.py, correction_survey.py, alpha_fold.py, full_exteriors.py, flow_diagnostics.py and summarize_data.py. All computations use the specified Python executable; Python 3.12.13 was observed. Source reruns are listed in literature/SOURCE_ARTIFACTS.md.

In a fresh Wolfram Language session evaluate Get[absolutePath] in these groups:

1. literature/geometry_checks.wl.
2. zero_mode/quartic_check.wl; then phase_universal.wl, charge_map_universal.wl, aligned_characteristic.wl, d0d6_flat.wl, alpha_zero_universal.wl in that same session.
3. verification/independent_reconstruction.wl; then independent_polish.wl, independent_formula_identities.wl, independent_christoffel.wl, independent_fold.wl and report_aligned_representatives.wl in that same session.
4. verification/radial_checks.wl is standalone.

Actual outputs are preserved in adjacent JSON receipts. The Wolfram files locate their inputs and outputs relative to their own location (`$InputFileName`). General assumptions and normalization are in REPORT.md, ZERO_MODE.md and INDEPENDENT_CHECK.md. High working precision is not identical to a formal error bound; ODEs use ordinary double precision with endpoint/tolerance checks. The print PDF may acquire different metadata timestamps on rebuilding; compare the source, visual content, numerical outputs and checks separately from PDF byte identity.

## Hash policy and inventory

SHA-256 is calculated from file bytes. The live run log, bytecode/cache directories, the manifest itself, this generated inventory and MANIFEST_CHECK.json are excluded to avoid self-reference and moving-target hashes. All substantive saved scripts, inputs, data, failed trials, PDFs, PNGs, reports and stable logs are included. Do not interpret a matching hash as a proof of scientific correctness.

Observed package versions: numpy 2.5.1, scipy 1.17.1, sympy 1.14.0, mpmath 1.4.1, matplotlib 3.11.0, PyMuPDF 1.27.2.2.

Inventoried files: 233.

| File | Bytes | SHA-256 |
|---|---:|---|
| `alpha_fold.py` | 2680 | `95f90ea385f40a847f38b9a41d965c6d422f5d6d7f2bcfade99a240ad1662daa` |
| `build_manifest.py` | 7312 | `3185acf9307efc0ce7a67c25210e73a53fbd68a1e3b0f601362e5d18b18cedd3` |
| `core_checks.json` | 5044 | `82e76f153d72ad2a725d88d58d01babaa0925cfaeba02dfe1e83e815f0c87ad1` |
| `correction_survey.py` | 2887 | `915f293576c5a01be04ed48cac39d772d11fbc80ecaaec22b0929a7ec7f807de` |
| `cy_core.py` | 11138 | `d4384a58995eab3f585ff1433357b0a8ee02b4fde4dc820f5310139540dbdce7` |
| `data/attractors.csv` | 853905 | `bde15b45c9b03d068311e22d75784469fcffb38f8f9860e46025bce4e4b8d509` |
| `data/attractors_large_volume.csv` | 670209 | `3ddefe79213380e1ccd06207ec11091222cd49f266683ccd3437eb4c74ed1154` |
| `data/bicubic_alpha.json` | 176348 | `91dfe3d4b06144e1eec1d483f657b197cfc8f734adefe10ebe588d9a551b1d95` |
| `data/bicubic_attempts.jsonl` | 851423 | `a02dba89b7003ce6682ca1ae4696073d4411289cae4ecc47639edb1c7570f743` |
| `data/bicubic_certified.json` | 628799 | `f66a661432579d79448f67fdfce6f0cb49f80eb70a68eab0834ca24c7b2dcc7c` |
| `data/bicubic_discovery.json` | 237964 | `bc5bcacb627e75ca8d924297f7a76db3aba4fcf655759e994d2377d80f5a9b9f` |
| `data/bicubic_quartics.json` | 88642 | `881cbea8d709279763cc34e49db15099dcf74da2244a0f2bed7882a199c15550` |
| `data/cmin_distribution.png` | 42991 | `02d3d991f6b1eaf849bb3f44ac3f0e5c0847a879e2b9af32831924f53a788931` |
| `data/degree12_attempts.jsonl` | 877175 | `c7d6ab5b15ec88bc702133bc02235e5a4e25ffa25299ede937faf991fc28ad8a` |
| `data/degree12_certified.json` | 719979 | `f3c606bd666bf10a4ab38f3a1059bc4b94edcd0db7273248ec14304739698205` |
| `data/degree12_discovery.json` | 259792 | `63cb08a002d95ef7149a73f07df20be42924366cc45e340fd6ecc0fa9e97ba14` |
| `data/degree12_superseded_unconstrained_refinement.json` | 687355 | `3f3b0c7a6dfb1c8b82b5883c0dd3588739f6834456f7a0f57fe06fcae5b9b667` |
| `data/degree18_alpha.json` | 151852 | `5b1aeb83b40b28d541d09527514ca86375cd7f4dd10e9d7f2d0475580c2acd30` |
| `data/degree18_alpha_fold.json` | 49271 | `6f5f242451f4b274f5ec1a97eeb9fe373c1b1d23e611bd1fab8779dca7da045c` |
| `data/degree18_attempts.jsonl` | 861642 | `ac7917966b6887ed218da271ca33abda448c3ec997d7ab2b9855647080477e6a` |
| `data/degree18_certified.json` | 1106419 | `224850846e41e5acc1528f656bb61af36f6db734fab81cd7e1774a42c77a2469` |
| `data/degree18_discovery.json` | 344370 | `453b9554581aaffd64b76f88b46987c1db1e6fe80ec7c64a8d90386c1e75fd66` |
| `data/degree18_quartics.json` | 51338 | `cdbd1a2f4e58b9f7dd1aa93dd3dc05a6f3324b63696a293f3d51801cf2a872f0` |
| `data/degree8_attempts.jsonl` | 879440 | `24dc2438624597a5bf6e1fd723d938d423ad716665ed3024f0d56ae381fb56b3` |
| `data/degree8_certified.json` | 717022 | `e316b39f484e17e18e8001666ece3b2813d700327a81f767d118f215ad9e05ce` |
| `data/degree8_discovery.json` | 259545 | `56c9d37edc7daed105aaf6612885c8d05239008e1eef2eb45379e4e53a2eb35b` |
| `data/degree8_superseded_unconstrained_refinement.json` | 689352 | `d2443a4ed01411b6f1495ce924f83e724ed582590c491da817407b2d5e239495` |
| `data/statistics.json` | 5475 | `9b298c8fdefa3463935c676494e15d7eadfa0a0d558dc92f21774f0e05ec7a88` |
| `data/structured_families.json` | 358348 | `34729ad595259e1efdf3a9525d49874c81c21437a492046153fe9d2ad308cbf4` |
| `flow_diagnostics.py` | 1328 | `65c7c2343e059f4777b9f27e0cdbe62109dc5ae01e82f77e591efe5e7e1e50e2` |
| `flows/bicubic_exterior.png` | 154724 | `7129bf26a269330a5a405a4d17c24584401285ba9417ddca732763fdf5e68fe8` |
| `flows/bicubic_exteriors.json` | 5316 | `0535acab187ee0a63ddc39d149e645a7b61195d9be29843260b3689d48ee5a7e` |
| `flows/bicubic_flow_35.csv` | 1163846 | `2dd9ab0a52dc56b46a4c2e9baf7ad8030dfa1639beb153feee7374cebeee9bd5` |
| `flows/bicubic_flow_50.csv` | 1163995 | `046d7b59b836703f9b20d78707f8044c2d23875655afb980450622e29e1d5a40` |
| `flows/bicubic_flow_65.csv` | 1163820 | `9bf255886c47d50209d22916eb55300a1a19aabfe34e341bb7f49444463b3250` |
| `flows/degree18_exterior.png` | 154957 | `b7e269a4db647253615a2a33d720eeaf98d0fedda1a394e0a722f3eea7716f20` |
| `flows/degree18_exteriors.json` | 5316 | `4c1c62fff5d38e0e71f11aaacc7e383a55c9bc02422a5f5bb6bf33cf0a961abf` |
| `flows/degree18_flow_35.csv` | 1158225 | `f9c84957ad667cda036beff648097729be6dd4047da12dd9b992e3ec0aaa160d` |
| `flows/degree18_flow_50.csv` | 1158249 | `4d53fe89275b501b79ec7d6e595ea3835820bc294b50c0c340efd7179208e86b` |
| `flows/degree18_flow_65.csv` | 1158165 | `3698e4362949fda011766bd6cbd72059366fc5a59023fbaca2b3b0f1dd5d500f` |
| `flows/fit_diagnostics.json` | 6801 | `3d405e0dd2c4ffe51ac501ca21d1e8bf37fcad75fdcda598713301e9731e156d` |
| `format_report.py` | 1371 | `4fb83a0dab4cb20f089c1899f69d1f549c99ab4c0acddb272d94ea5ba9ea5cb4` |
| `full_exteriors.py` | 7241 | `d19e01e2a192517c831da591ef65333be3bccb42a45a77090941fc7c69011905` |
| `GEOMETRY_SOURCES.md` | 11847 | `8654830969f69bc286626ad70063f23e7e3b80c80bc5bd359ecea0b9ca1314e3` |
| `INDEPENDENT_CHECK.md` | 13949 | `57c5f982c6c2339030b013c6efee92dc37844b75ce52f4b28d1d60ed1d85d4db` |
| `literature/alpha_prepotential.pdf` | 969909 | `10ce6d362e4e2885ce3296e975f0b7d665b112e11d4f65cbd896f82c5a3cca0b` |
| `literature/alpha_prepotential.txt` | 100416 | `d086c5ddca178a360fb531bfc27b4bdec8f9677503bebce79f1c64fee2a89ab4` |
| `literature/bicubic_cone.pdf` | 839338 | `9e4a8ab4b984196fe3f8c3b5b0aa52708d6bb68ce66e26f383594d7d24d50d92` |
| `literature/bicubic_cone.txt` | 39194 | `af3aa575ea53e4f35f8cbe8e47bcce7e1ea38d9a7b4464b25719595ed583df23` |
| `literature/bicubic_metrics.pdf` | 1101932 | `8f95be0c00079a739724fb8306850fe76368c3be96a7a906719c8a608b7b17f9` |
| `literature/bicubic_metrics.txt` | 108344 | `b696f37ce4dbeb8d89ab3305bd2ef42000a74ac8ac1fc15cc9e8396579bff563` |
| `literature/cfkm18.pdf` | 382856 | `b0fd191815bf1f26eb48341d9a979a3dba1cb0791daf27e879b90ebfc80f2104` |
| `literature/cfkm18.txt` | 99642 | `b63591e617d8ebaaf2f99c7a7c03068d66cf7fcf2a43d9cb40c5062011525606` |
| `literature/cfkm_controls.pdf` | 398088 | `00723fbeebe37e715196d56714fe4852a54ca2681b23a6c6767e355869979ad5` |
| `literature/cfkm_controls.txt` | 113808 | `813303ce0932466787c5317dc5b9f2edf3e7584f2d6cfd348ad026cd10066604` |
| `literature/download_more.py` | 956 | `2622c9959a3804497f4113a2fee5072b2341b1c4b9a9591bbf82bcce71c9c8e0` |
| `literature/download_sources.py` | 889 | `812f1b3d7039b9fb878f1584ce3d69d88ad3c835fe72caf3278a35f9828bdbc6` |
| `literature/geometry_checks.json` | 2288 | `c264432b0065f9871a415c4e9bc68a9ecead2c14123e51ccecf9570e17ec84e7` |
| `literature/geometry_checks.wl` | 1195 | `debca924c9b13071901f9a0eaf1baead224b1543c56e103554d0e4b87404ed7a` |
| `literature/locate_pages.py` | 558 | `474aeb115397b3fec7bef1f4083d3e223d71a67cadf36cfe2129822bcdbf66b9` |
| `literature/nampuri_tripathy_trivedi.pdf` | 219438 | `22f6cde5afad76238ed6e53d5937bd7ea219a9c42af6523ce8dab4fe14c652d8` |
| `literature/nampuri_tripathy_trivedi.txt` | 40975 | `6faf67b176a37f2ad927610579ae0af7b5a8729b1749ac684e68e74b596e63aa` |
| `literature/pdf_metadata.json` | 9935 | `9d894b5e2ce7897286f82c8a72a92f27e7f89a9f9d2f1bb7801f8737a92bda08` |
| `literature/render_manifest.json` | 7047 | `00dd58b7d1dba84cc0cf08196c50df5ccc15ab3ccff5a86aa816e65153f21777` |
| `literature/render_sources.py` | 695 | `35a9ecdc81c81ff24237bab6ee1e8b594d5602ef77afb0554a67c9d6c357808d` |
| `literature/renders/alpha_prepotential_p05.png` | 582901 | `b250ae5ff86746d59ca808abba4e8213888dc62c4f7de5ae234705c3d154c2ca` |
| `literature/renders/alpha_prepotential_p07.png` | 580877 | `efe26f6ec7a07f3d1b8fe905e2670cfa3dae945877d2c3f57daf99b4e56d9eac` |
| `literature/renders/alpha_prepotential_p08.png` | 571083 | `1ea612596b1ff19cff0f210a8a910daadc04cfb27e0fd5a585d30ad82e39ef0d` |
| `literature/renders/bicubic_cone_p09.png` | 528448 | `5bbe3793fa96bca0708c014b16f9a6ddb6c600d2bcb3707aadcca14b35535072` |
| `literature/renders/bicubic_cone_p10.png` | 617921 | `0d00fa3c34e5281ef38b5cfdada5f59ca82222c8995399151472e66c0a27b181` |
| `literature/renders/bicubic_metrics_p22.png` | 576268 | `07773ab9c6f36ce0cd4bb2b02ec23a9dfb84de9ed0b5f23b0ebb0db996da795a` |
| `literature/renders/bicubic_metrics_p23.png` | 620584 | `e6ae74e0ef16ba5f89a716ef78e661a21e1f55704fb2380b74e0f6e62a841a99` |
| `literature/renders/cfkm18_p05.png` | 476536 | `2ac1450c33e52eb9928e77156e24dcf858365f74f29c7b26444a9e5d769a0459` |
| `literature/renders/cfkm18_p06.png` | 369982 | `939eb3c6c9379ad6f44a129ccd46859121984d97d15f9a6657eddc1b03daea36` |
| `literature/renders/cfkm18_p07.png` | 234240 | `08c7d4b790e4e7c1f1ebba9fb173275a3b696435be3aeb9e049b169fc6868e72` |
| `literature/renders/cfkm18_p50.png` | 344835 | `112266d881885da367886ccce3abfaaa35bccd321e3e84012b7ad3e322caecda` |
| `literature/renders/cfkm_controls_p05.png` | 437474 | `62c78b3eb19abdda99e0782ebd22b1b3ac834d278272a107febb987db333521e` |
| `literature/renders/cfkm_controls_p06.png` | 443925 | `5aa79a7f889832257f01eb5d030f2b9e744e82a4f1b69ab8e69e4fc23beb200f` |
| `literature/renders/cfkm_controls_p07.png` | 481795 | `36e921d9a0520e0321c8defdcb6bf421c63db9ecc8c4b5f4c512d5e5a742ad36` |
| `literature/renders/nampuri_tripathy_trivedi_p03.png` | 456622 | `d55e3e26f89ff5a0548528705b49c64a81270214b39dc956c1b874298a670933` |
| `literature/renders/nampuri_tripathy_trivedi_p08.png` | 410633 | `567c71693882663d23c612a8cb8c6799019e3c9f7aaad8b904f975a81c744950` |
| `literature/renders/nampuri_tripathy_trivedi_p09.png` | 514044 | `6a618d738ac0e4906f92d6f247efafc830d9db646ce4d524b838372cff1a4897` |
| `literature/renders/nampuri_tripathy_trivedi_p10.png` | 417781 | `95414677e5c28706c709bc22aa82bb73eab40886ddefe67d3be659da11cf2717` |
| `literature/renders/nampuri_tripathy_trivedi_p11.png` | 509830 | `664eeaa762e4198772d8e1a5a9f3f243e08f09b39f974dd1db9c32e28f7c40f2` |
| `literature/renders/tripathy_trivedi_p24.png` | 433956 | `d51cc0861337d24193c5295ff24ec861bda77a8e05702688ec2ffafb54b7a276` |
| `literature/renders/tripathy_trivedi_p25.png` | 403188 | `6140e0b7880cf4341258cd9159919ffd2fde6cbba390beea75bb9750c8241531` |
| `literature/renders/tripathy_trivedi_p26.png` | 432144 | `0af5b2e43bcbaba4b93f5d3fe27f3705f46f828fd342631dbc3dee693c56779e` |
| `literature/renders/tripathy_trivedi_p27.png` | 382020 | `ace366698be9b771f6d8c1c8181a7f101a2b60516c67ed0a539912e05d5feea5` |
| `literature/renders/tripathy_trivedi_p28.png` | 428800 | `64a526806168b21e1f6049a58ce6578e5200becc0e1b560a94b5a5937ff6d318` |
| `literature/renders/tripathy_trivedi_p29.png` | 401917 | `1413721f37d912b6879342b38629a13942546646b57c3d9d7e6ce6e9a5fec96c` |
| `literature/renders/tripathy_trivedi_p30.png` | 313337 | `acb4bd7c020a6763a6a994e97fa7ff3c46726b3ca62d07202e3c7148cbd47b22` |
| `literature/SOURCE_ARTIFACTS.md` | 6733 | `4825da0911d7dfcca3ddefecb63702339356b7647d45741b0aea5bc5b7d1dfad` |
| `literature/source_manifest.py` | 3906 | `dc5607fefe5298499dfc92e755617bb5a07f9e05e55d7fdf06435e8f630a7ead` |
| `literature/STATE_GEOMETRY.md` | 1353 | `f71865f6bf619ccc8cd000abbef6c02b0f5b6be16e51bf136aa2fc3013a51388` |
| `literature/tripathy_trivedi.pdf` | 294707 | `eb2b8c14e736221d51dfa5e32136b0672ecc1953832502939c91c504fb902528` |
| `literature/tripathy_trivedi.txt` | 65422 | `46bc49a93ea817b2130a8f6a775d545f7abea26e2271b74b24342b14696f4915` |
| `literature/visual_qa.json` | 945 | `7fb28a9bafe1577af473509c65b94d466444001a4b63790f33d49d1672014a3c` |
| `logs_alpha_bicubic.txt` | 2174 | `76e63d26d8825b197a6d03162a9130b49c1632f4da91728544a3acbf7d38d49f` |
| `logs_alpha_bicubic_final.txt` | 3270 | `30ef8487099bc1cb06423e9ba570681a288b6a90b1083d5c4b50a9b9d4db5992` |
| `logs_alpha_degree18.txt` | 1804 | `0d61fbd9cb056476db5560bc7e97682e5647fff435b3c15f1e9735ce8c064151` |
| `logs_alpha_degree18_final.txt` | 2538 | `c816ab93e74d2b266523de9b1baa8b4fbe2a11dc96f0b643215e3e6544c8850e` |
| `logs_alpha_fold.txt` | 5498 | `4b1f752521b0849c4f066cbe5268a546b2f1e09cbdb57100ad6f3be27c8df392` |
| `logs_exterior_bicubic.txt` | 530 | `4182f8d6958f181fc9609b58f1d0224d1b8e4bab89c2e186730d4edab10fc279` |
| `logs_exterior_degree18.txt` | 534 | `70caecd0aec380b6ded677b7927927d0be036ec17f479bda85a2892dd51f2c6e` |
| `logs_flow_diagnostics.txt` | 9598 | `37a1ace5968b201c6829dda95c3267ef5c1053dea609924f052a1c88ea5cd519` |
| `logs_QA.txt` | 112 | `0b9bbf44d3720215702bde1b498aa8eced871952c3380c9d856086fc3fccc884` |
| `logs_QA_final.txt` | 112 | `0b9bbf44d3720215702bde1b498aa8eced871952c3380c9d856086fc3fccc884` |
| `logs_quartics_bicubic.txt` | 178 | `6fc0fce456db723198466591865380faa38867851169da6fa5c02d33717191ca` |
| `logs_quartics_degree18.txt` | 180 | `3e440d8f82634cb8fa8d8761cf6f92d4bc52d8e02481fa0bf959d1f691147a71` |
| `logs_refine_bicubic.txt` | 1942 | `f6991531c4766d644035e9d2411198c6b9be82bf821ef13671cb77d5db85f998` |
| `logs_refine_degree12.txt` | 2208 | `d23e0f0d8e8bf759408ccd9c37d24f545cde2624df85ae4465cb2e084565479b` |
| `logs_refine_degree12_physical.txt` | 2192 | `2753dd6f1fc9bed67abf90b23876d1e9ad832319cd498b8af837eee43462ef61` |
| `logs_refine_degree18.txt` | 3252 | `be2780b586a0fbf84b49616ab8f2375644a4b9a3996497ef462833b9329ee015` |
| `logs_refine_degree8.txt` | 2196 | `f4b3fde808fb30a5a65a8dac1b1db1e341a8570dd5cb8822d7eeadd9bfd0ebbf` |
| `logs_refine_degree8_final.txt` | 2162 | `5e2040f1cc297b1b178c7ed9196d943dd28148f9bcf6d17342d50737d3567a81` |
| `logs_refine_degree8_physical.txt` | 2150 | `e39570d39c3559875ac707084729712339a15029a5c4d23587cba65552e751ad` |
| `logs_scan_bicubic.txt` | 6266 | `57eb43d71db8509a733605c80588a183810a66e4a62639f1bcf41eff10bd207b` |
| `logs_scan_degree12.txt` | 6290 | `b90459d3b48d7c465a5b99aa8455a548e40807e043d1295d6ef8407a02d66a78` |
| `logs_scan_degree18.txt` | 6360 | `4d53b374b963edd0eaa2f82d028e7433dc60391ce99e398dc4ab5aef9260a303` |
| `logs_scan_degree8.txt` | 6240 | `972fe14fbeffaff3e646c38a6c39c8cf5de58757d1a2a47d6b7774bc1c403953` |
| `logs_statistics.txt` | 10956 | `992d4564f5aa24bb8590535eeeabb5ec59a92b46f2f45a3b228812204e2812df` |
| `logs_structured.txt` | 80 | `c7eb1d76b316d81c00a131c87f51bf72d29f3750072ff4551e2d47b7d81c10ab` |
| `make_report_print.py` | 4297 | `39e860db7c5ea7141debef67613541c4a8dee109c253026557f03acd3bfc9d2a` |
| `normalize_flow_metadata.py` | 655 | `2b215420eaeb4c9d28c97b21801a5a21429d694e5f8178efcd2827631aeca98a` |
| `QA.json` | 6071 | `7d792a36fa3c0be7faad3088ce5a905565e23358b6f558fb0b233451bf24e606` |
| `quartic_inventory.py` | 1519 | `55086802d2ee1bb126b75865eac9f987148cdd6ed308a2230a068ffdf7ed9d2f` |
| `refine_scan.py` | 2218 | `939bcfe36e50c494338dd7539a8e021f781f66640e052e378d4c3208ea5c344d` |
| `REPORT.md` | 13500 | `02ce6a874c2e33dc587e65ab629a716b2a09790a01845ec26dbb30e9e7e2857a` |
| `rerun_all.py` | 1637 | `b1bf53f296d60e226da28da4b5b89ee0d06bd4e2f1ed85aabeff4cdcd49884c6` |
| `rerun_logs/verify_delivery.py.log` | 55 | `d95a9daed04139b979f2af10a0116ab63338f19e2ed6d448d2e46ca9c9b86b33` |
| `scan_branches.py` | 2834 | `0aeb854f46ca28053570bbde430f258195c93bcdeec6805078f0545fb4e2c85f` |
| `structured_families.py` | 2097 | `69b70986384604b15bfdd7af2cd6111458ada2c8fcb3f8dbe40c94ad3bacaa2b` |
| `summarize_data.py` | 4052 | `10c55237cad32e5182cc074bbee5bb7b1e707be8bbf898c283215cd7bb1a97a5` |
| `verification/christoffel_inputs.json` | 15290 | `7e2560f06699f8f9e29d27ecf8f7ab94d75e697f4fe71c2f39493a58696f9047` |
| `verification/final_cone_inventory.json` | 1476 | `3c74afa40dffa27378dd89b0d13656a7af8e687ff6f0216c6698a14ceb9717ea` |
| `verification/final_visual_qa.json` | 1710 | `acdf0b477400689264ba0b33d5c306f5c520cd092c81c770eb82d8a114c4acd2` |
| `verification/independent_christoffel.wl` | 838 | `59b9778d9015671348fd053669d971bf35ed1f2b36a3cd9cfe7e83140457c267` |
| `verification/independent_christoffel_results.json` | 1389 | `facd732dae323cb26b343882601c2786f569a9cf4fad6c2c3605a7c743e1c55b` |
| `verification/independent_fold.wl` | 1658 | `b2a2062b335ce6b3b10b062b5f5efd6b0c90b8a96ffc9d893e6dcc2f48fc22d5` |
| `verification/independent_fold_results.json` | 2372 | `520648a320ab5958c63dc84cff8ab3f53fdf02e4beaa01c8e7b84c5689347594` |
| `verification/independent_formula_identities.json` | 516 | `fd2856a8b977d74e9652763fbb69579e170f45debd0884212eb474f88f5a08ca` |
| `verification/independent_formula_identities.wl` | 1079 | `c9e7a7a6a3c772faf7d7184ed4b57d8b852f0ad0ffa5c44284fdac27721bb47c` |
| `verification/independent_inputs.json` | 12973 | `a7e5d000e212adbfb58ad96cf8171574365d67101bcde1995aa037d4a6c0b009` |
| `verification/independent_polish.wl` | 1630 | `6e48b1c5de8a487536cedfdbdedc7587489f5a02d2c69bb7254262c36f1792f1` |
| `verification/independent_polish_results.json` | 17673 | `84481f42f49821a84c2e68a0c1a891b9f73e195656bc7e3221888ea9d20aa839` |
| `verification/independent_reconstruction.wl` | 3363 | `bb54a1beca9bb7321100c4392b37901dd9f59593166b6414ed66cf93d6b6e573` |
| `verification/independent_reconstruction_results.json` | 17552 | `f7f003d2cd9df46c5983d4befdbc05aaa22f49b17fb24e77c71f628ea8f78234` |
| `verification/wolfram_receipts.json` | 13788 | `dc2db1e7bba9863f211b04c8b192cf9df37571ff0b9bd0b1dc530065108b77ee` |
| `verification/print/build1.txt` | 8233 | `6ff08bb865a79a894d9073c5625e112002713c308a5ae22a7a71da01141232b7` |
| `verification/print/build2.txt` | 8233 | `6ff08bb865a79a894d9073c5625e112002713c308a5ae22a7a71da01141232b7` |
| `verification/print/page_1.png` | 290266 | `8a6d3f4ddafed1931c6bd95cfb784b0454764b845d36c408546f121655638221` |
| `verification/print/page_2.png` | 204385 | `dac5e86242a6b120d4f14676cbcc814e8ebf5503d12d206ff33ff6e7378a68ef` |
| `verification/print/page_3.png` | 273571 | `52907bc06067b949683d89329b49e3c4912eaccbd4a04dff274d1659576bab74` |
| `verification/print/page_4.png` | 96311 | `3ad598a260150bc6419110f664b542df59a3449018cabc200f60e27da1974f91` |
| `verification/print/print_qa.json` | 356 | `79d678bc3477a946b6ca1e51341845dde28fcc809592f6cd97533d7222dc972c` |
| `verification/print/REPORT_print.aux` | 848 | `4afdb5af824b5baaa5c3c673b8eb97f148f2bcde13cf0cafdd67ba979c230b07` |
| `verification/print/REPORT_print.log` | 27086 | `b61555db4039638108019fc57eaf59cbe9e2b66fa679756a7b582d036ef818c8` |
| `verification/print/REPORT_print.out` | 0 | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `verification/print/REPORT_print.pdf` | 82174 | `e25a3fffb080616f5561841931311c21b7bd4c4456f4bf726f218e4340310d98` |
| `verification/print/REPORT_print.tex` | 17332 | `11d0a0852c8486f1230aecef4cb7321c5013b4dddb648293c2da6a7e158bdef6` |
| `verification/radial_checks.json` | 300 | `d66597272a9ab67c1f82a8c7bdaa6e6182a664e52575d9f8d708897c6e57d757` |
| `verification/radial_checks.wl` | 416 | `427d26f12f1f1503e8c3d16a7b97a2c548c563eda4a633ae22488b7f6dee4011` |
| `verification/report_aligned_representatives.json` | 311 | `545d377e2c10efa75ee7eee334516073c9f61270cd12eb1db50fda8852c85772` |
| `verification/report_aligned_representatives.wl` | 655 | `73d87a647836cb78a69e309e50ddda5c1561aa95f89e14b3c000df5767158072` |
| `verification/report_audit.json` | 2310 | `9d552ed634b488342f4321fa5219047070b052fd2001be94e7e5191350df1de5` |
| `verification/review_snapshot.json` | 2416 | `c67a9bc5baf7fcad0069c13f9f0b7e58b16884b86a71b71312e3407c8f4f154d` |
| `verification/verification_manifest.json` | 3542 | `6d8c953e28bbd8e717932c9efd110964ac955d3cd9c78eb0194a7e951c24e293` |
| `verify_delivery.py` | 4944 | `44021cdecb2bfda18d1f401b1ae0a3128575d5f7ccd464ff6ffa414c6c8febfa` |
| `verify_manifest.py` | 629 | `b9794129d8895583933d44d7b09f8ae94226783819be8c703a9ed1b772d9df2b` |
| `zero_mode/aligned_characteristic.wl` | 143 | `3d98fc967d6e7f299c4e7bf8520bef2247c73e2effd8b594cc0f55c9f9834756` |
| `zero_mode/aligned_characteristic_wolfram.json` | 126 | `14ac76a6e55614454dd1cc165bd8c6495ec739f0112e631c90016ae08ea6f23a` |
| `zero_mode/aligned_exterior.log` | 10032 | `17b3e72fecc57d230d440cbdbfd534d40c50754caf2588bc171bd8a8b3506fd7` |
| `zero_mode/aligned_exterior.png` | 105513 | `14928c3c42ec71b04eac47f9aa899d385c4c1fb890df00b78246e3f3df5b6666` |
| `zero_mode/aligned_exterior.py` | 4130 | `f1deaab1bc0d817b64414f6e4cdc63fbc8ee77f8b475383cd64908cdf95f156d` |
| `zero_mode/aligned_exterior_L12_1e-08.csv` | 878844 | `1707a787103d6643b1b69e078e7862b76d093a3acea0fbf891777e71e53088a8` |
| `zero_mode/aligned_exterior_L14_1e-10.csv` | 879131 | `1a934db0dbc6b8ae2478e506c88f98b19e283bda995af031570163b38d2a3e40` |
| `zero_mode/aligned_exterior_L16_1e-10.csv` | 878566 | `1689432e05a5abd2b99a1421819787c921d0b8b06c261b5dbfd6551d1d54d005` |
| `zero_mode/aligned_exterior_results.json` | 5333 | `614eb9cc616b86b250dc51cf2b247b7f98bbc40ecd17153d2b9f7ffd75040195` |
| `zero_mode/aligned_full4.log` | 5878 | `9e83a045be769b64db0f40386aa3fdde2b79f41597e6be0a573a0bf04e6dbf28` |
| `zero_mode/aligned_full4.png` | 136461 | `20b2cde7bd19ef45e623ef91cd16608c3c4c8179cd7d8b9af371bdb961932675` |
| `zero_mode/aligned_full4.py` | 6029 | `f39bf970ada39d94e27bede3fc66973e2bc89b99f5eed10eece24b0feb31c2ee` |
| `zero_mode/aligned_full4_profile.csv` | 1179889 | `00be62b6f120d39b31125303dd8a7d1527b6bd24e8827c41384ebcc74e64f078` |
| `zero_mode/aligned_full4_profile_failed.csv` | 1885682 | `ce82425479ca6bacf91aa5b33408f1504ecf26d7c63269c1a38b34ea04fe5c20` |
| `zero_mode/aligned_full4_profile_fine.csv` | 1888318 | `2efc27d7bd067857cd811f856686b690846ca1a1624e85adfec065931638257d` |
| `zero_mode/aligned_full4_results.json` | 12031 | `e2d7a1bc3ecfeae9f47a29da38aa0eb5009fa477ffc7bfbaea3d28674ec2a7e5` |
| `zero_mode/alpha_displaced.log` | 3776 | `0b80701eec117bbc1ba4a79bd2ec022c2da5f1d668c47590ad8011bbfdbd5473` |
| `zero_mode/alpha_displaced.py` | 3625 | `e4a59ab8327cd4dfe5085f793b5a143470ee4edf8f95c191e3b20591bc6715f2` |
| `zero_mode/alpha_displaced_results.json` | 59139 | `60af6e7d20b98927643f309b946a2bb193fd3977ae247b5c1ea17e9510c9275e` |
| `zero_mode/alpha_displaced_results_trial2.json` | 100919 | `777c73f82be10645d6c675bab6105bfcfc9cdddae303e8541edec9b5e03e7039` |
| `zero_mode/alpha_displaced_trial2.log` | 1890 | `2aab772e20b56305aa12e45e81380b8658833adb8c63610b56f0644e29ca21f7` |
| `zero_mode/alpha_displaced_trial3.log` | 1272 | `efcf3d78f5a310c5b9ee25f21aba41bda763659e4bc67d0f9e1ab6b6b5eb61d6` |
| `zero_mode/alpha_zero_universal.wl` | 593 | `bad1027c23fe5505f3fac1227dbf9987943cd1ac0f63edb9d658d10230b16b76` |
| `zero_mode/alpha_zero_universal_wolfram.json` | 266 | `179b61bba55c849041d91a3f695c33e89c1eb495fc54b9aa954e5cc8a0f924ad` |
| `zero_mode/charge_map_universal.wl` | 406 | `8bcaea67c3976483961e6f86d1c56829e68fe2684b2171d314d306e47931530f` |
| `zero_mode/charge_map_universal_wolfram.json` | 194 | `7ca0265f7a522ffbbb5c395bb3ad88be16859122001afee8b4eb8bf3a379a1b8` |
| `zero_mode/d0d6_flat.wl` | 411 | `523ed4dae7853b2ff845e3047d610097f4334011a7226c345f4bc9fccb010e15` |
| `zero_mode/d0d6_flat_wolfram.json` | 291 | `05cf11e0189ceddb1996eb412263222619a6dc66f194e407a58715796ece6fe9` |
| `zero_mode/derive_quartic.log` | 7342 | `2b3be6058e538205e34235ecdcaacd8fabf9dbd0c6b4666bc803963cdc55e3f9` |
| `zero_mode/derive_quartic.py` | 1712 | `c66883e2c9df9ca5a187cfd389bc2da7d87a8f1ebf7710b8d628e7f28152d000` |
| `zero_mode/fix_markdown_math.py` | 1967 | `614edfa4c5a0a5c0c0a1a0611cf7efcb47aff690e15dd421d5fadb715572e71f` |
| `zero_mode/full4_dense_validation.json` | 303 | `57e554bc02ab20635bef2131b8db5bc35e6dc4fbda27049a633e8270f912cfc5` |
| `zero_mode/full4_validation.json` | 6912 | `300cb8cfc93c31292bc5b648e447e226926aa723520351355f9b9eb5658323a1` |
| `zero_mode/full4_validation.log` | 19048 | `d3feb8ba3c4b615f67c505487c30ee5e500af9a2d5278c787ad1df5553d9d2bd` |
| `zero_mode/full4_validation.py` | 1737 | `1a8016cd684550ea8f093f8e61ec5e7e9486f577fbfdfc8fa284d7e9711fbe17` |
| `zero_mode/full4_validation_failed.json` | 6817 | `6e824c030b9803e22c1c31a280306c246372b4902998ff632cc281d3fda0cbae` |
| `zero_mode/full4_validation_reproduction.log` | 14402 | `dd2bf52e9c265729a31d5eda66fbdb1f21a39015d96f3947413c3cebf8dbff63` |
| `zero_mode/full4_validation_trial2.log` | 13830 | `e62dcc09186c2ed1dfaa3a0a826ffad1d83c4c426f287708449ed093294b9658` |
| `zero_mode/full_log_flow.log` | 6090 | `5c17ce421a7820d36cdc3f3c124bf57b65a8e46a578e36daa79cf54f4e01e897` |
| `zero_mode/full_log_flow.py` | 3773 | `53fd0b9790e9eb9c281cdea824372d380574908cd1da2235b1318c1edfff2021` |
| `zero_mode/full_log_flow_trial2.log` | 5264 | `fd208c8c129f9ecc17900d2582992a33a62393c3d6d2a7f46bdccf7bd3029b7b` |
| `zero_mode/log_flow.png` | 119936 | `d92b759ea7c4acf3c5a98ea44096166a9c15ca5d562072663144647865b07753` |
| `zero_mode/log_flow_1e-08.csv` | 560294 | `3bed564d49351fa0fade2e091073b4cf944ad4b96dd2dc2fdaa4b5be2c78f6bc` |
| `zero_mode/log_flow_1e-10.csv` | 560294 | `3bed564d49351fa0fade2e091073b4cf944ad4b96dd2dc2fdaa4b5be2c78f6bc` |
| `zero_mode/log_flow_results.json` | 2753 | `fd1faa027a58e1a45c70fb3a91ee420c995391de3db43f9aabc5e23ebb34563b` |
| `zero_mode/logarithmic_fits.json` | 1435 | `3e63db00c4cfb19f3e15c9c073955344a95e28193ad3e829cbaf3aa8a0ec9a4f` |
| `zero_mode/make_plots.log` | 2876 | `473a157ff4277d77ca7447f62fcd2f2031205d563038f0c651a861b408dd0ce3` |
| `zero_mode/make_plots.py` | 2013 | `dc94f4f50f754756947658a445e5b11c1dcb0efd93d27c15e6d1a11b5ee92ada` |
| `zero_mode/near_horizon.png` | 121913 | `66f21b63b25216f925d35e59adbb5831a8431b94c1be8d9212843ff0301ade74` |
| `zero_mode/near_horizon_1e-08.csv` | 559032 | `aceec8d2a851bf449299e2db12995aca060a4333bcc94bdfb54200f6bc3ba8ba` |
| `zero_mode/near_horizon_1e-10.csv` | 558630 | `4058df7807a24b3918aaae6f492f7daf40cdd8f84618470b68ba5cfe18e713ec` |
| `zero_mode/near_horizon_results.json` | 2784 | `46d0d442cd3577e446b0c4965696eacf69da49ce6b00e3bd9fc3affa15a908ba` |
| `zero_mode/phase_check.log` | 7312 | `21f2d18d031a627e87ff9e9fee759cd7a24d188f3f34a409f1a24a03946f53c9` |
| `zero_mode/phase_check.py` | 2929 | `f65623f5b91bf73b7b9ab1e19f195e48e8981aed0b2641faf16b752a64d3982c` |
| `zero_mode/phase_exact.json` | 4436 | `f4c73e9610b56bf12cbf4f94ac3b9b8c4435b90aa0383e67a62872da75442e79` |
| `zero_mode/phase_numeric.log` | 19826 | `1d13636ea47b42d99e1dca525e8afed55edb23257a8811221c0a7035361f856b` |
| `zero_mode/phase_numeric.py` | 3037 | `30ee9f699b19b71d7d84fce4467817f585a5dbb0e0a7ab7b6d7a0cf971db358d` |
| `zero_mode/phase_numeric80.json` | 11501 | `ced959c87374d23549cc3330979c0dad11314c491bea6cf198e7c6fe9e818024` |
| `zero_mode/phase_universal.wl` | 1021 | `7e252a2651f3321cb60093f78f81ff9dbc8ba3a38ded636cdcaaf9bf7357af0d` |
| `zero_mode/phase_universal_wolfram.json` | 225 | `30af41be9f5cd9a6f83ce89d1c0fcdea120f06b1fa688d44789548f87acebf95` |
| `zero_mode/quartic_check.wl` | 1264 | `3e4486d2fb8da5ceb456c8370c81ba2fc5f7919b92b69b31a2e3d2d304255b35` |
| `zero_mode/quartic_exact.json` | 4988 | `a01b92cadaf855d29352d070f01d47ffc91e2ecb35be434c468d062723bc92ce` |
| `zero_mode/quartic_wolfram.json` | 998 | `8d2b6b6d99d23e9842ad6b7fc2ce638c657fa9e05c859a1077c7fe0eb230c896` |
| `ZERO_MODE.md` | 15959 | `70da193b817ed5086afa3700fe0656818ff77651654ed7a1bcefb682d022f71d` |
