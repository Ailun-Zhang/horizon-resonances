# Artifact inventory and reproduction

Date: 2026-11-03. All paths are relative to this directory. The final report is
REPORT.md. PROOF.md contains the full proofs, while ZERO_MODES.md and BEYOND.md
retain specialist derivations and source/convention details.

All mathematical zero claims are exact. The 80-digit numbers in JSON are displays
of algebraic constants, not floating-point zero tests. The independent
integration validator QA.json passed every listed check. A passing validator
does not replace the analytic proofs or claim exhaustive classification.

## Evidence map

| Files | Purpose and verification |
|---|---|
| aligned_exact.wl, aligned_exact.log | Reconstruction from K,W; exact Wolfram full Hessian/cubic check |
| aligned_n2_checks.json, aligned_n3_checks.json | All 20/56 symmetric cubic components, arbitrary shape coefficients and phase |
| aligned_n*_tensors.wl, aligned_n*_jet.wl | Full ordered Hessian/cubic tensors and underlying directional jets |
| zero_exact.py, zero_analyze.py, zero_n2_*.json | Independent binary cubic/quartic reconstruction and massive elimination |
| zero_fourth.py, zero_fourth_results.json | Full binary geodesic fourth jet, ordered mixed channel and other quartic examples |
| zero_n3_reduced.py, zero_n3_results.json | General ternary transverse cubic, arbitrary null vector and massive couplings |
| zero_n3_fourth.py, zero_n3_fourth_results.json | Full fourth tensor restricted to E2 plus E0 |
| zero_verify.wl, zero_wolfram_results.json | Independent original-potential check of quartic after massive relaxation |
| zero_invariant_verify.wl, zero_invariant_results.json | Dimension-independent invariant expansion |
| zero_verification.log | Zero-mode execution and source-reading record, including abandoned full-jet attempt |
| beyond_exact.wl, beyond_wolfram.log | Wolfram: 5 cubic, 3 correction, 4 fifth-jet checks, all True |
| beyond_counterexample.py/.json/.log | Independent exact six-field counterexample over Q(sqrt2,sqrt33) |
| beyond_alpha_and_jet.py/.json/.log | Independent exact all-phase correction and fifth-prepotential-jet example |
| beyond_alpha_tuned.py/.json/.log | Exact obstruction for the specified fixed-cubic first-order continuation |
| zero_sources/ | Structural preflight and reading manifest of the source PDFs (PDFs, text extraction and page renders not redistributed) |
| validate_results.py, QA.json | Exact cross-file checks of normalization, eigenspaces, positivity, obstructions and source hashes |
| document_qa.py, document_qa.json | Balanced mathematical delimiters and compact report checks |
| integrate_proof.py | Idempotent integration of BEYOND.md into PROOF.md |
| rerun_all.py, rerun_results.json | Reproduction driver; latest run records which scripts actually ran |
| *_artifact*.json, beyond_artifacts.json | Receipts of the sub-calculations; the manifest below supersedes them for final bytes |

## Reproduction

Use PowerShell from this working directory:

~~~powershell
python rerun_all.py
python rerun_all.py --wolfram
python rerun_all.py --validate-only
~~~

The first command rebuilds all Python evidence and checks the delivered Wolfram
result files. The second additionally runs the Wolfram kernel scripts (kernel from
$WOLFRAM_KERNEL or `wolfram` on PATH). Equivalently, evaluate
Get["<absolute path>/aligned_exact.wl"] in a Wolfram Language kernel,
then zero_verify.wl, zero_invariant_verify.wl, and beyond_exact.wl. Each script
writes only beside itself. The exact Wolfram assumptions are real coefficients,
real phase parameters with u^2+v^2>0, interior positive metric and volume.

The ordinary API computations have no special precision setting because they
are exact. Python requires SymPy; PDF source inspection additionally used PyMuPDF
and Pillow. No script imports the prior evidence folder. An interrupted
six-variable fourth-jet exploration was replaced by complete contractions
covering the claimed channels; it is not counted as completed evidence.

PDF structural preflight returned PASS for both source PDFs. On Windows the
upstream --output option required unavailable POSIX dirfd operations, so the
successful stdout JSON was saved locally unchanged. This was an output-path
portability issue, not a failed source-integrity result.

The report is deliberately compact (about 1,000 whitespace-separated words plus
displayed equations and the channel table). Markdown itself has no fixed page
geometry; no paginated PDF is represented as an inspected deliverable.

## SHA-256 inventory

The two manifest files exclude themselves to avoid a recursive hash.
The live run log and transient bytecode are also excluded.
Rerunning computations changes their logs; regenerate this manifest afterward.

| File | Bytes | SHA-256 |
|---|---:|---|
| aligned_exact.log | 639 | f3f0feed8b3000ccc37f55db3e813c803b879f664e00987d26c0bb7efcc61e11 |
| aligned_exact.wl | 4353 | 7d2dbbf77bf1e1c9e2ab4b2570d3543c356dd59aa66df3fea5a4d18e05a03653 |
| aligned_n2_checks.json | 307 | 662eaf244d9c6b38522c67ab31c6c82c79cad2a0399a86f623698777aad8b104 |
| aligned_n2_jet.wl | 2996 | d60bdda786fb05b22a69fcc6690006620c31f7dd21d2e4fadcdfdf186f889de3 |
| aligned_n2_tensors.wl | 2242 | 6d82385e3fccc94e6f5033bdedf86876f28bb3cb55ed484af65e1bb42934c6e7 |
| aligned_n3_checks.json | 337 | c6f66b345be88ec591a1c84d2c74b89c30f1d55e25833dd79dc1ee4249a67c92 |
| aligned_n3_jet.wl | 7156 | f4303f6f580919c5a2ed542d6299d4f00c5ab3420c48c3f07729a5558ff99a2e |
| aligned_n3_tensors.wl | 6254 | 39c7e4b0f71f4a69b8a65567619477c10ef40102d54053b04cb1a081286242d1 |
| BEYOND.md | 11335 | 8b5f8ab77831953f72dfbeb7eb553762cda7acedd8bb9ef697e8d80f40fbb69f |
| beyond_alpha_and_jet.json | 1484 | 5f001ecb4d68cc1f869a1b98d3a45ba9de84867a5da6a843eaae1a1f2802bf2f |
| beyond_alpha_and_jet.log | 3086 | 634b38e4044e14bae3d9b1b5a6c9650441b48678a3d61f89553920f022a4e7d2 |
| beyond_alpha_and_jet.py | 5287 | 2cd252f651d0fbbd7b10da0786e12cf3f4d779965846d2072148e3e0115ed39a |
| beyond_alpha_tuned.json | 1657 | f4bc718ed123c01b56542f08ffcd18d4c7abb7e3815bf085e28e92b4a4e3665a |
| beyond_alpha_tuned.log | 10760 | ba83f0224b0ceeb71db235ca65146f92cb66f2141baaa108130729622b2c0503 |
| beyond_alpha_tuned.py | 3950 | c94d3c03e22ec275ffc258f86a68d3e9bfcb756506375c81620b1dcbdd6a8eea |
| beyond_artifacts.json | 1820 | c50f825af779aae2c92582b79748071d0cc52d6ce6d1a30de7a3ccbd80c2ad67 |
| beyond_counterexample.json | 3722 | 1404771c307cbbdc94551db621b445e1ca7171c9f070d8b5aaf8250ccc5874d7 |
| beyond_counterexample.log | 7446 | 94dd778c524b7296e8a81a565a37c30d765a3d97554307a31259bee7e2646e6a |
| beyond_counterexample.py | 7519 | 60f585f463ce687c3c2e68535b5a2491d140f68bcfb28e47c4729b20f0c4ad74 |
| beyond_exact.wl | 4752 | ecf44fd202f8aefeb87d23f07fbcb0dd46492250ab61ac84302bf19ebf3b24cb |
| beyond_wolfram.log | 1525 | aea13825b1f279e430cc5dfbf516a90e5caab5e07f49484d2c9bf38abd47eb73 |
| document_qa.json | 624 | 1402dc9f3f0835e75fd9dd0bfa4409e68b1d552aef6f84962365f378703aae7c |
| document_qa.py | 1545 | bf19abae810cd86e6b2b952e25e0a0bb024dfa96cb558ff9d10e81514e6aaa22 |
| document_qa_rerun.log | 626 | d86681aac5e5bac3ca9de470802f274cbbd990d5f96aa71b621c103800d92ddb |
| integrate_proof.py | 4861 | 4add69992cd570d6ea9277b2514fba451e9d6f2cbc98fcbfd0da6cc2419a124c |
| make_manifest.py | 6723 | eff117cfbf57eed550426bb9037346ec5b378550591c4582cefcacc4f2de098a |
| PROOF.md | 33055 | e3035884a04f184fd304ed24eeb4c26a4b1228f0809dfaae3c31056fa8661bf1 |
| QA.json | 2860 | 7fa11c0e2bc27e7b10e264b6556f8635f32251783e340996f8fed282338aa07e |
| REPORT.md | 8685 | 46d26b2ec61aa7c29f2df8eedaecc61663884003ce11666ed6ee89616394f680 |
| rerun_all.py | 1884 | c0a8cc15bda9ac22578ca3048244af2c4e7fe091ad8e6add997bd6a1ea594bd5 |
| rerun_results.json | 261 | 639e9b665a5d8766f59ea1275e70311c82438218fa44fe65e983dfcbb5f0502a |
| runtime_versions.json | 547 | c56bb1bfab9d11dafba938f5280aea2730c3b5494878bbb933c578bcb41a90df |
| validate_results.py | 4473 | bdd604a3903d23d0e5a25f6c7989e7357263e6449cc744961fee2cc52976e127 |
| validate_results_rerun.log | 43 | cfe1cfe5d6cacf0af76ed364f96c042628ab4e6e89c85fbb7791b7282733b30b |
| zero_analyze.py | 2318 | ec1bbf4e427673f70d9df8ea455d622bea705f941e8e55d6545c2701f9f36fb1 |
| zero_artifact_manifest.json | 4604 | 5248903762f9ce44c919829c448cfbe666117ad7c6db5277195dc0b2a9275b61 |
| zero_document_qa.json | 141 | ef659c8e0bd8d49b3c11bc38839aec67ee70d7276d1dc8133c52b476a5408b4f |
| zero_document_qa.py | 1899 | 7211d6963b277905afb37d7971d5677a26547eddfb5cc3094facd1dbe3e26b35 |
| zero_exact.py | 2106 | d4677e8652ffb30a45a6ddb87ec977e5c1af20c71121a8c9ec9880a590fcfcf4 |
| zero_fourth.py | 4077 | b28bf4d99421ce51c15ec9503bb8967a32c5127f3778c58d4206d28fd54450b2 |
| zero_fourth_results.json | 1268 | dbc44cc3386e217fa44afe363eda9ce38982a66ad391d2b1c2bbeb235401168a |
| zero_invariant_results.json | 272 | 11e4fc22fc85931a813a542b4c6a4fbb352ff738f9169a2113858b9ac505a823 |
| zero_invariant_verify.wl | 1434 | 535c8f75dcbb30b1b3d733bd2df3a8684fb3336bb61774e8dd9f28995fef1570 |
| ZERO_MODES.md | 16186 | 2eee3221ab8ec08b3928b86c479765252e8598db0886138b0af0267ed7e27908 |
| zero_n2_jets.json | 2934 | 925b7a3c283c976b8c745651f0d7e2a376a747e2e927eb049fb79dad09cd6d09 |
| zero_n2_results.json | 844 | 0f041ffe3d97cc8d52a4ff53954e9e292a683ff69daa87fe1acb7bf318ba988b |
| zero_n3_fourth.py | 1366 | b2b635730a2ed084a21c123dbeaa7c634883e89bab5cce2428eae45712b637ab |
| zero_n3_fourth_results.json | 1581 | 7ce1252baf0becaf6e979133f7d8f677873d7a87130c29de9b65ade9a1243338 |
| zero_n3_reduced.py | 1811 | 4d7e9a8d266dd412aee25bee3712bccbc096b9553ae2ff059e2865c544e21701 |
| zero_n3_results.json | 2880 | 7471698e68a5488370b3b2e482b85ae06086f9b94dc8eb81ecb7b4873739206b |
| zero_sources/inspection_manifest.json | 667 | f49029b3eeec45e221c6f541a2806334a4b3cadd194c34f992706672a0b16b63 |
| zero_sources/NTT07054554.pdf | 219438 | 22f6cde5afad76238ed6e53d5937bd7ea219a9c42af6523ce8dab4fe14c652d8 |
| zero_sources/NTT07054554.txt | 40956 | f3007ca0ca2c0db1edfd0d5fc7d00928862dbe6f540a6a0692556983f922f6ea |
| zero_sources/NTT07054554_p08.png | 410633 | 567c71693882663d23c612a8cb8c6799019e3c9f7aaad8b904f975a81c744950 |
| zero_sources/NTT07054554_p09.png | 514044 | 6a618d738ac0e4906f92d6f247efafc830d9db646ce4d524b838372cff1a4897 |
| zero_sources/NTT07054554_p10.png | 417781 | 95414677e5c28706c709bc22aa82bb73eab40886ddefe67d3be659da11cf2717 |
| zero_sources/NTT07054554_preflight.json | 380 | 1b467e7adbb09c73087a824fb65627b212d154b3649e26a75beecaeced6ca855 |
| zero_sources/TT0511117.pdf | 294707 | eb2b8c14e736221d51dfa5e32136b0672ecc1953832502939c91c504fb902528 |
| zero_sources/TT0511117.txt | 65354 | 05a5f3d1e3b3b80688883bba8b099eb45a426011756e1baeb03af4a7c8f9504d |
| zero_sources/TT0511117_p28.png | 428800 | 64a526806168b21e1f6049a58ce6578e5200becc0e1b560a94b5a5937ff6d318 |
| zero_sources/TT0511117_p29.png | 401917 | 1413721f37d912b6879342b38629a13942546646b57c3d9d7e6ce6e9a5fec96c |
| zero_sources/TT0511117_preflight.json | 378 | b720efed9f9dffacc90934718842086c499496f9de451a353af7b01ea8bb8ff6 |
| zero_sources.py | 1046 | e30648fa590390f371332acede1e1ca2dd1479773898554f350c8d6fbc996e1c |
| zero_verification.log | 2163 | 1e9f303d896122560ce86d28f36b8a583614e1388525f807d987f0711b16fd54 |
| zero_verify.wl | 1538 | 6848c1661916601cd97aa8353ed448fdfd25b378e14daae97e9ffa8b73330584 |
| zero_wolfram_results.json | 275 | 1925268ea4834627de94d546ee5247016edfdcd21679c54e85d2e406aa87da6a |
