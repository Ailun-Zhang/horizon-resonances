# Changes to the computational records

The folders below `finite_source/`, `calabi_yau/`, `symbolic/` and `figures/` are copies of the original computational records. This file lists every change made to those copies: first the patches made when the records were assembled into this package (Section 1), then the edits made for the public release (Section 2), and finally the edits made when the version 2.0 records were added (Section 3).

Neither of the first two steps changed a numerical value, a data entry, a tolerance, a precision setting or an algorithm. The version 2.0 edits changed no numerical value, tolerance, precision setting or algorithm either; Section 3 lists the one corrected program line and the renamed file and keys. All paths are relative to the repository root. In the "Before" column, `<original record folder>` stands for the absolute location of a record on the machine where it was computed, `<workstation interpreter>` and `<workstation kernel>` for the absolute paths of the Python interpreter and the Wolfram kernel used there, and `<old name>` for the folder name a sibling record had before it was renamed.

## 1. Relocation patches (package assembly)

Each "Before" string occurred exactly once in the copy and was replaced verbatim (`⏎` marks a line break). Where a file was edited again for the public release (Section 2), the "After" column shows the final text.

### A. Absolute paths into the original record folders

| File | Before | After | Reason |
|---|---|---|---|
| `finite_source/coefficient_validation/wolfram_qr_check.wl` | `rootValidation = "<original record folder>";` | `rootValidation = FileNameDrop[$InputFileName, -1];` | record directory → directory of this file |
| `symbolic/appendix_checks/parent_checks.wl` | `Export["<original record folder>/parent_wolfram_results.json",out,"RawJSON"];` | `Export[FileNameJoin[{DirectoryName[$InputFileName],"parent_wolfram_results.json"}],out,"RawJSON"];` | output written beside this file |
| `symbolic/appendix_checks/selection_recompute.wl` | `auditRoot = "<original record folder>/";` | `auditRoot = DirectoryName[$InputFileName];` | output directory → directory of this file |
| `symbolic/model_probes/base_u3_wolfram.wl` | `Export["<original record folder>/base_u3_wolfram.log",` | `Export[FileNameJoin[{DirectoryName[$InputFileName],"base_u3_wolfram.log"}],` | output written beside this file |
| `calabi_yau/alpha_full_sample/final_qa.py` | `inputs=read('inputs.json');src=Path(inputs['source'])` | `inputs=read('inputs.json');src=ROOT.parent/'survey'  # relocated; inputs['source'] records the survey folder` | `inputs.json` stored the absolute location of the survey record → sibling folder `survey/` |
| `calabi_yau/alpha_full_sample/summarize_verify.py` | `    inputs=load('inputs.json');source=Path(inputs['source'])` | `    inputs=load('inputs.json');source=ROOT.parent/'survey'  # relocated; inputs['source'] records the survey folder` | as above |

### B. Relative paths to sibling records that were renamed or moved

| File | Before | After | Reason |
|---|---|---|---|
| `finite_source/coefficient_validation/audit_results.py` | `PROD = ROOT.parent / "<old name>"` | `PROD = ROOT.parent / "production"` | sibling record renamed |
| `finite_source/coefficient_validation/validate_series.py` | `PROD = HERE.parent / "<old name>"` | `PROD = HERE.parent / "production"` | sibling record renamed |
| `finite_source/early_log_test/build_report.py` | `PROD = HERE.parent / '<old name>'` | `PROD = HERE.parent / 'production'` | sibling record renamed |
| `finite_source/early_log_test/run_earlylog.py` | `PROD = HERE.parent / '<old name>'` | `PROD = HERE.parent / 'production'` | sibling record renamed |
| `finite_source/early_log_test/verify_earlylog.py` | `PROD = HERE.parent / '<old name>'` | `PROD = HERE.parent / 'production'` | sibling record renamed |
| `calabi_yau/alignment_audit/check_alignment.py` | `DATA = HERE.parent / "<old name>" / "data"` and the matching usage line of the docstring | `DATA = HERE.parent / "survey" / "data"`; docstring `(reads ../survey/data/*_certified.json)` | sibling record renamed |
| `calabi_yau/alignment_audit/fourderiv_fullsample.py` | `CY / "<old name>" / "data" / "attractors_large_volume.csv"`, `CY / "<old name>" / "member_results.csv"` | `CY / "survey" / "data" / "attractors_large_volume.csv"`, `CY / "alpha_full_sample" / "member_results.csv"` | sibling records renamed |
| `calabi_yau/alpha_full_sample/continue_sample.py` | `SOURCE = ROOT.parent / '<old name>'` | `SOURCE = ROOT.parent / 'survey'` | sibling record renamed |
| `calabi_yau/alpha_full_sample/inspect_sources.py` | `SOURCE = ROOT.parent / '<old name>'` | `SOURCE = ROOT.parent / 'survey'` | sibling record renamed |
| `symbolic/unaligned_theorem/constructed_family_checks.py` | `ROOT.parent/'<old name>'/'cy_core.py'` | `ROOT.parents[1]/'calabi_yau'/'survey'/'cy_core.py'` | record moved from the Calabi–Yau folder to `symbolic/` |
| `symbolic/unaligned_theorem/family_crosschecks.py` | `ROOT.parent/'<old name>'/'cy_core.py'`; `ROOT.parent/'<old name>'/'data'/f'{name}_certified.json'` | `ROOT.parents[1]/'calabi_yau'/'survey'/'cy_core.py'`; `ROOT.parents[1]/'calabi_yau'/'survey'/'data'/f'{name}_certified.json'` | as above |
| `symbolic/unaligned_theorem/reproduce_examples.py` | `SOURCE = ROOT.parent / '<old name>'` | `SOURCE = ROOT.parents[1] / 'calabi_yau' / 'survey'` | as above |
| `symbolic/unaligned_theorem/verify_hessian.py` | `ROOT.parent/'<old name>'/'cy_core.py'` | `ROOT.parents[1]/'calabi_yau'/'survey'/'cy_core.py'` | as above |
| `figures/figB_cy_landscape.py` | `CY = HERE.parent / "<old name>" / "CY"` ⏎ `DATA = CY / "<old name>" / "data" / "attractors_large_volume.csv"` ⏎ `FAMILY = CY / "<old name>" / "family_crosschecks.json"` | `CY = HERE.parent / "calabi_yau"` ⏎ `DATA = CY / "survey" / "data" / "attractors_large_volume.csv"` ⏎ `FAMILY = HERE.parent / "symbolic" / "unaligned_theorem" / "family_crosschecks.json"` | project layout → package layout |
| `figures/figC_finite_source.py` | `DATA = HERE.parent / "<old name>" / "<old name>" / "data" / "coefficients.csv"` | `DATA = HERE.parent / "finite_source" / "production" / "data" / "coefficients.csv"` | project layout → package layout |

### C. Workstation-specific executables

| File | Before | After | Reason |
|---|---|---|---|
| `calabi_yau/survey/rerun_all.py` | `PYTHON=Path('<workstation interpreter>')` | `PYTHON=Path(sys.executable)` | the interpreter running the driver |
| `symbolic/selection_rule/rerun_all.py` | `import argparse, subprocess, json, os, time` | `import argparse, subprocess, json, os, sys, time` | import needed by the next line |
| `symbolic/selection_rule/rerun_all.py` | `PYTHON=Path("<workstation interpreter>")` | `PYTHON=Path(sys.executable)` | the interpreter running the driver |
| `symbolic/selection_rule/rerun_all.py` | `WOLFRAM=Path("<workstation kernel>")` | `WOLFRAM=Path(os.environ.get("WOLFRAM_KERNEL","wolfram"))` | `$WOLFRAM_KERNEL`, or `wolfram` on the `PATH` (used only with `--wolfram`) |

### D. Path handling that depended on the original location or on Windows separators

| File | Before | After | Reason |
|---|---|---|---|
| `symbolic/model_probes/validate_results.py` | `check('report local link '+Path(target).name,Path(target).exists())` | `check('report local link '+Path(target).name,(ROOT/Path(target).name).exists())` | the report links pointed to absolute locations; check the same-named file in this folder (see also Section 2.1) |
| `finite_source/coefficient_validation/audit_results.py` | `(PROD / entry["file"])` (twice) | `(PROD / entry["file"].replace("\\", "/"))` | stored relative paths use Windows separators; normalised so that the check also runs on POSIX systems |
| `finite_source/early_log_test/build_report.py` | `hashlib.sha256((PROD / p).read_bytes())` | `hashlib.sha256((PROD / p.replace('\\', '/')).read_bytes())` | as above |

### E. Consequences of files that were not copied

| File | Before | After | Reason |
|---|---|---|---|
| `finite_source/production/regenerate.py` | `('build_report.py',),('check_report_layout.py',),('make_manifest.py',)]` | `('build_report.py',)]` | report-layout rendering and the record-local hash manifest are not included (`MANIFEST.sha256` supersedes the latter) |
| `symbolic/selection_rule/validate_results.py` | `    check(stem+" source binding",hashlib.sha256(p.read_bytes()).hexdigest()==r["sha256"])` | `    if p.exists():` ⏎ `        check(stem+" source binding",hashlib.sha256(p.read_bytes()).hexdigest()==r["sha256"])` ⏎ `    else:` ⏎ `        print("skip "+stem+" source binding: zero_sources/"+stem+".pdf (arXiv) not redistributed; expected SHA-256 "+r["sha256"])` | third-party arXiv PDFs are not redistributed; the hash check runs if the PDF is placed in `zero_sources/` |

Record folders were copied under new names; inside each record the original relative layout is unchanged, and the patches of section B are the only consequence of the renames.

## 2. Public-release edits

### 2.1 Scripts: edits to executable lines

These are all edits that changed more than comments or docstrings. This was verified by comparing the Python syntax trees (docstrings removed) of every edited script with the originals; the parsed expressions of all 62 Wolfram files are identical to the originals, so their edits touch comments only.

| File | Edit | Effect on stored outputs |
|---|---|---|
| `calabi_yau/alpha_full_sample/build_report.py` | links written as `[name](name)` instead of absolute links into the record folder; report text: "All new files are in this folder", `python -I` instead of the workstation interpreter, "in a Wolfram Language kernel", "originally specified benchmark"; a working file that is not redistributed removed from the file list | `REPORT.md` regenerated (text only) |
| `calabi_yau/alpha_full_sample/final_qa.py` | a run log that is not part of the package removed from the files excluded from the hash inventory, and from the recorded exclusion list | `artifact_manifest.json` and `final_qa.json` regenerated; they now describe exactly the files of this folder |
| `finite_source/coefficient_validation/build_validation_report.py` | an internal citation footer removed from the last paragraph list; `python -I` in the reproduction sentence | `VALIDATION.md` regenerated |
| `finite_source/early_log_test/build_report.py` | the final step that rewrote the report links into absolute paths removed; footer and a sentence about internal working notes removed; `python -I`; "Local Wolfram Language verification" | `REPORT.md` regenerated |
| `finite_source/production/build_report.py` | report wording: "exact Wolfram checks", "the earlier prototype", `python regenerate.py` | `REPORT.md` regenerated |
| `finite_source/production/extremal.py` | metadata written to `extremal_validation.json`: evaluator label normalised, session identifiers removed; one comment in the emitted Wolfram code | `extremal_validation.json` edited to match (metadata only; requires python-flint to regenerate) |
| `symbolic/model_probes/rerun_all.py` | final printed message ("rerun exact .wl files in Wolfram Language") | `rerun_all_20261103.log` edited to match |
| `symbolic/model_probes/validate_results.py` | the check that `REPORT.md` ends with an internal citation footer removed (the footer was removed); the local-link check now finds the relative links of `REPORT.md` | re-running gives 94 checks, all passing, including the 7 link checks (stored record: 96; Section 2.5) |
| `symbolic/selection_rule/validate_results.py` | the same footer check removed | re-running gives 28 checks, all passing (stored record: 31; Section 2.5) |

Comments and docstrings only: `calabi_yau/alignment_audit/fourderiv_fullsample.py`, `independent_alpha_d0d4.py`; `calabi_yau/alpha_full_sample/continue_sample.py`, `summarize_verify.py`; `calabi_yau/survey/rerun_all.py`; the four scripts in `figures/`; `symbolic/model_probes/corr_alpha.py`, `emcs_scan.py`; `symbolic/selection_rule/beyond_counterexample.py`, `rerun_all.py`; and the Wolfram files `calabi_yau/survey/verification/radial_checks.wl`, `calabi_yau/survey/zero_mode/aligned_characteristic.wl`, `finite_source/production/audit.wl`, `wolfram_check.wl`, `symbolic/appendix_checks/thermal_wolfram_checks.wl`, `symbolic/ir_dictionary/dictionary_checks.wl`, `symbolic/model_probes/corr_protection.wl`, `emcs_exact.wl`, `symbolic/selection_rule/aligned_exact.wl`, `beyond_exact.wl`, `symbolic/unaligned_theorem/wolfram_checks.wl`.

### 2.2 Documentation

In the record documentation (`REPORT.md`, `ARTIFACTS.md`, method notes):

* absolute links and paths were made relative to the record, and commands that named the workstation interpreter or kernel now use `python` and `wolfram`; `Get[...]` examples use `<absolute path>`;
* wording specific to the software environment of the original runs was replaced by neutral wording: the evaluation interface of the Wolfram kernel is called "Wolfram Language", the problem definition given for a calculation "the specification", the primary computation checked by an independent one "the main calculation";
* internal citation footers at the end of four reports, session identifiers, and references to working files that are not redistributed (state files, task descriptions, work logs, internal notes) were removed;
* a note was added to `symbolic/model_probes/ARTIFACTS.md` (its inventory was written for the first run of those scripts, the stored logs and JSON outputs come from the documented rerun).

Files: `calabi_yau/second_implementation/RESULTS.md`; `calabi_yau/survey/{ARTIFACTS,GEOMETRY_SOURCES,INDEPENDENT_CHECK,REPORT,ZERO_MODE}.md`; `finite_source/production/{ARTIFACTS,AUDIT,EXTREMAL_NOTES}.md`; `symbolic/appendix_checks/thermal_wolfram_checks.md`; `symbolic/ir_dictionary/{REPORT,dictionary_derivation,dictionary_review,marginal_report,wolfram_verification}.md`; `symbolic/model_probes/{ARTIFACTS,REPORT,SURVEY_DETAILS,base_results,base_u3_results,corr_results,emcs_results}.md`; `symbolic/selection_rule/{ARTIFACTS,BEYOND,PROOF,REPORT,ZERO_MODES}.md`; `symbolic/unaligned_theorem/{REPORT,REPRODUCE}.md`, `binary_independent/NOTES.md`, `general_n/{THEOREM,numerical_results}.md`, `proof_audit/AUDIT.md`. The four regenerated reports are listed in Section 2.1.

### 2.3 Data and metadata files

* **Wolfram receipts** (`calabi_yau/survey/literature/geometry_checks.json`, `calabi_yau/survey/verification/wolfram_receipts.json`, `radial_checks.json`, the six `calabi_yau/survey/zero_mode/*_wolfram.json`, `finite_source/coefficient_validation/data/wolfram_receipts.json`, `wolfram_numeric_receipt.json`, `finite_source/early_log_test/wolfram_check.json`, `finite_source/production/extremal_validation.json`, `symbolic/ir_dictionary/dictionary_checks.json`, `marginal_wolfram_results.json`, `symbolic/unaligned_theorem/binary_independent/wolfram_verification.json`, `proof_audit/wolfram_verification.json`, `general_n/wolfram_counterexample_tool_result.json`): transport messages appended by the evaluation interface were removed from the returned-content lists, session identifiers were removed (including one in the context name quoted by a kernel shadowing message, now ``Sessions`<session>` ``), and the evaluator label reads "Wolfram Language 15.0 (local kernel)". The returned results are unchanged. The receipt file of `calabi_yau/survey/verification/` was renamed to `wolfram_receipts.json` and all references were updated.
* **Path metadata:** `calabi_yau/alpha_full_sample/inputs.json` (`source`: `../survey`); `calabi_yau/survey/artifact_manifest.json` (`root`: `calabi_yau/survey`); `symbolic/unaligned_theorem/SOURCE_HASHES.json` (paths relative to the repository root); `symbolic/selection_rule/zero_sources/inspection_manifest.json` (keys relative to the record); `symbolic/selection_rule/runtime_versions.json` (`python_executable`: `python`; the key naming the evaluator is now `wolfram_evaluator`).
* **Run logs:** in `calabi_yau/survey/zero_mode/alpha_displaced.log`, `full4_validation.log` and `full_log_flow.log` (UTF-16 PowerShell captures) absolute paths in warnings and tracebacks were replaced by `calabi_yau\survey`, `<python>` and `<path>`; `symbolic/selection_rule/zero_verification.log` and `symbolic/model_probes/rerun_all_20261103.log`: evaluator wording and session identifier.

### 2.4 Record-level inventories and regenerated outputs

* Entries for working files that are not redistributed (state files, task descriptions, work logs, an internal note) were removed from the inventories (`calabi_yau/survey/artifact_manifest.json`, `ARTIFACTS.md`, `verification/verification_manifest.json`; `finite_source/production/MANIFEST.json`, `ARTIFACTS.md`; `symbolic/selection_rule/artifact_manifest.json`, `beyond_artifacts.json`, `ARTIFACTS.md`; `symbolic/model_probes/ARTIFACTS.md`; `symbolic/unaligned_theorem/ARTIFACT_MANIFEST.json`), exclusion lists that named the live run log or tool folders were shortened, and the stated file count of `calabi_yau/survey/ARTIFACTS.md` was updated (233).
* The size and SHA-256 of every edited file were updated in each inventory that lists it, together with the dependent hashes (`symbolic/unaligned_theorem/DELIVERY_CHECK.json`, the hash of `MANIFEST.json` quoted in `finite_source/production/ARTIFACTS.md`, and the inventories of patched copies). Every listed file that is present now matches its recorded size and SHA-256, except the documented first-run entries of `symbolic/model_probes/ARTIFACTS.md`.
* Regenerated by their own scripts after the edits of Section 2.1: `calabi_yau/alpha_full_sample/REPORT.md`, `artifact_manifest.json` and `final_qa.json`; `finite_source/production/REPORT.md`; `finite_source/early_log_test/REPORT.md`; `finite_source/coefficient_validation/VALIDATION.md`. Each differs from its original only in the edited text.

### 2.5 Stored validation records

`symbolic/selection_rule/QA.json` (31 checks) and `symbolic/model_probes/QA.json` (96 checks) are the records of the original validation runs, made with the source PDFs present and before the edits above. Re-running the validators in this package gives 28 and 94 passing checks: the two source-PDF hash checks are skipped because the PDFs are not redistributed, one syntax check refers to a record-local manifest script that is not included, and the report-footer checks were removed. For the same reason the word counts in `symbolic/selection_rule/document_qa.json` refer to the documents before the wording edits.

## 3. Version 2.0 additions

The six folders added in version 2.0 (`calabi_yau/finite_temperature/`, `calabi_yau/five_dimensional_strings/`, `symbolic/renormalization_group_form/`, `symbolic/zero_central_charge/`, `symbolic/manifolds_of_attractors/` and `symbolic/gauged_stu/`) and the three-panel `figures/figB_cy_landscape.py` are copies of the original records with the following edits.

* **Paths.** Absolute paths, and relative paths into the original record folders, were replaced by paths relative to the script or to the repository root: the `REPOSITORY` constant in `calabi_yau/finite_temperature/cy_geometry.py`; the location of the general-dimension cubic geometry in `symbolic/zero_central_charge/implementation_a/branch_checks/scripts/census.py`; the module search path in `rational8.py`, `six_modulus.py`, `five_modulus_and_critical_curve.py` and `offpoint_spectrum.py` (`symbolic/zero_central_charge/implementation_b/`); the data paths in `figures/figB_cy_landscape.py`. The last line of `calabi_yau/finite_temperature/data/amplitude_curve.log` now shows the relative path that the edited `amplitude_curve.py` prints.
* **Names.** Eight script files whose names referred to the organization of the original work were given descriptive names, and the imports between them were updated; two implementations of the same check are called implementation A and implementation B. Docstrings, comments, printed check labels and Wolfram context and symbol names that referred to that organization were reworded; the printed labels now cite the appendices of the paper, and `verify_derivations_python.txt` was regenerated with them.
* **One corrected line.** In `calabi_yau/finite_temperature/run_bulk.py` the progress message of `run()` printed `tangent[0]` without assigning `tangent`; the source tuple is now unpacked as in `describe()`. The line affects only console output.
* **Seeded random charges.** In `symbolic/zero_central_charge/implementation_a/branch_checks/` the trial file of the seeded random charge vectors is `data/random_charges.jsonl`, with the keys `random_charges` in `census_summary.json` and `analytic_st2_random` in `binary_orbits.json`; the original record used a different name for this sample. `binary_orbits.py` reproduces `binary_orbits.json` byte for byte with the renamed file.
* **Encoding and captured outputs.** `symbolic/zero_central_charge/implementation_a/integer_model/qa/check_outputs.txt` was converted from UTF-16 to UTF-8. The console output of `verify_stu.py` and `check_throat.py` is stored in `symbolic/gauged_stu/implementation_a/data/`.
* **Plotting.** `calabi_yau/finite_temperature/plot_thermodynamics.py` no longer sets a local Matplotlib cache directory.
* **Table numbers in the consistency scripts.** The arXiv version inserts a new Table 1, so the earlier Tables 1–5 are now Tables 2–6. The labels printed by `finite_source/derived_numbers.py` and `calabi_yau/derived_numbers.py` were updated accordingly; their regenerated `derived_numbers.json` differ from the earlier ones only in these labels.
* **Not copied.** Working notes, status reports and run instructions of the original records. What each script checks is summarized in the README of its folder.

## 4. Additions of 2026-11-27

The folder added for the final manuscript, `symbolic/matching_proofs/`, is a copy of the original record with the following edits. No numerical value, tolerance, precision setting or algorithm was changed.

* **Names and wording.** Docstrings, comments and printed check labels that referred to the organization of the original work were reworded; references to internal notes were replaced by the line element or the paper appendix they meant; LaTeX label names in printed labels were replaced by the equation numbers of the paper ((A.12), (B.5), (B.7a)–(B.7e), (G.34d), (G.34g)), in the scripts and in their stored logs.
* **Not copied.** Working notes, task descriptions, review reports and run transcripts of the original record, and a helper that spliced proof text into a private build of the manuscript.

## 5. Renumbering for the final manuscript

The final manuscript reorders the appendices (old C and D are now C; old E.1–E.7 are D.1–D.7 in the order aligned branch, zero-mode quartic, STU, limits, unaligned points, D0–D4 edge, vanishing central charge; old E.8 and E.9 are F.1 and F.2; old F is E, with the quartically lifted direction, old G.4, as E.4). Every appendix and equation reference in the documentation, in the location labels of both `derived_numbers.py` and in printed check labels of the version 2.0 records was renumbered from the label map of the two builds, and the regenerated `derived_numbers.json` files differ from the earlier ones only in these labels and in the quoted values listed next. `calabi_yau/derived_numbers.py` checks the values as the final manuscript prints them: the Sec. 5 spectrum to six decimals, the tidal slopes and 2c − 2 to six decimals, the B-A exponents to four decimals; the bounds that the manuscript no longer prints (the residuals and digit counts of the survey refinement, |c − 1| ≤ 7e−54, the family residuals and the B-A regression error) are labeled "record". References to other papers were not renumbered.
