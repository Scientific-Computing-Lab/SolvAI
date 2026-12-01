# SolvAI Communications Chemistry reproduction map

## Where are the hydration free energies?

| Quantity | File in `upload/` | Columns | Rows |
|---|---|---|---:|
| New measured gas-to-water free energy | `supplementary_data/Supplementary_Data_1_new_water_measurements.csv` | `experimental_kcal_mol`; `original_measurement_doi`; `cohort` | 13 |
| New SolvAI, structure, source-control and Jazzy predictions | Same file | `solvai_prediction`, `structure_only_prediction`, `computed_ten_prediction`, `combisolv_only_prediction`, other `*_prediction` | 13 |
| ARROW experimental and simulation hydration values | `supplementary_data/Supplementary_Data_2_ARROW_85.csv` | `y_true`, `delta_g_pimd8`, `delta_g_classical_arrow`, `A_structure_only`, `F_full_solvai`, `fold` | 85 |
| Historical Henry-derived experimental and predicted values | `supplementary_data/Supplementary_Data_3_historical_external_220.csv` | `experimental_dg_kcal_mol`, `y_true`, `structure_only_prediction`, `solvai_prediction`, `maximum_endpoint_training_morgan_tanimoto`, `chemical_series`, `speciation_alert` | 220 |
| Size-split experimental and predicted values | `supplementary_data/Supplementary_Data_4_size_controls_205.csv` | `delta_g_exp`, `size_linear_prediction`, `tree_structure_prediction`, `tree_full_prediction`, `ridge_structure_prediction`, `ridge_full_prediction` | 205 |
| Training-size summary | `supplementary_data/Supplementary_Data_5_learning_curve_summary.csv` | `cohort`, `training_n`, `model`, `mae_mean_kcal_mol`, `mae_sd_across_training_subsets` | 20 |

Units throughout are kcal mol⁻¹ unless a column explicitly says otherwise. Negative hydration free energy favors water. `original_measurement_doi` identifies the primary measurement for all thirteen new rows; `source_compilation_doi` identifies the tabulation. The nine `primary_direct_pfas_pure_water` rows form the locked primary cohort; the four `secondary_direct_henry` rows are separate. Do not pool them to imply independent experimental studies. Original ARROW PIMD values are physical references; they are not SolvAI features.

## Recompute the main numbers

The joined new table is sufficient for independent arithmetic: on each cohort, compute `mean(abs(prediction - experimental_kcal_mol))` for each prediction column. For paired differences compute the rowwise difference of absolute errors before averaging. The source-data CSVs in `upload/source_data/` map directly to figure panels. `build_claim_ledger.py` checks row counts and records their SHA-256 digests. The delivered headline metrics are checked by `recompute_submission.py`; new scoring used `score_locked_flexisol.py`, `score_controls.py`, `score_size_controls.py` and `score_learning_curve.py`. Prediction-only scripts are separated from label joins. `make_publication_figures.py` (also available through the compatibility entry point `make_submission_figures.py`) draws all five figures locally from sanitized scored ledgers and writes eleven panel-keyed source-data files. The figure sequence is: overview; new measurements and source controls; historical chemical domain; hydration-label efficiency; size boundary.

```bash
python3 reproduction/recompute_submission.py --upload upload
python3 reproduction/compose_illustration_assets.py
python3 reproduction/make_publication_figures.py
python3 reproduction/build_claim_ledger.py
```

The default figure output is `reproduction/figures/`; regenerated CSVs go to `reproduction/source_data/`. `SOLVAI_FIGURE_OUT` and `SOLVAI_SOURCE_DATA_OUT` override those destinations. Each figure has an editable SVG master, a PDF and a 300-dpi PNG. Plots, labels, axes, diagram elements and all 2D molecular depictions remain vector objects. Fig. 1 alone embeds molecular and conceptual illustration inserts, exported at 600 dpi inside the vector PDF/SVG. Plates are 180 mm wide. The supplied Liberation Sans 2.1.5 font files (SIL OFL 1.1) provide portable typography; SVG labels remain editable text.

The measured Fig. 1 molecule is FlexiSol row 137. Its validated 2D graph is `assets/3-3-ftoh_rdkit_2d.json`; its RDKit depiction coordinates are `assets/source_art/ftoh_depiction_coordinates.json`. Coordinates are used for illustration only. `create_source_art.py` documents the optional RDKit generation step (RDKit 2022.09.5, NumPy 1.26.4); deposited coordinates allow the standard rebuild without RDKit. Water glyphs are constructed locally with a 104.5-degree angle; their placement is illustrative, not a simulated shell.

Twelve RDKit molecular SVGs and their identity/provenance manifest are in `assets/molecules/`. Optional `create_molecular_assets.py` regenerates them from the deposited experimental tables with RDKit 2022.09.5. The standard figure build uses these deposited vector assets and does not need RDKit. All nine primary molecules are shown; Figure 3c examples are the alphabetically first name in each source group, not selected by prediction error.

The illustrative water patch and generic tabular-learning pictogram in Fig. 1a,b use image-model artwork. The official unmodified imagegen CLI edit mode was used with `gpt-image-2.5-sunburst`, starting from author-created geometric references. The output has no atoms, bonds, labels or data. `assets/imagegen/v4/provenance.json` maps the exact input, prompt and output hashes; `water_patch_prompt.txt` and `predictor_chip_prompt.txt` supply the complete prompts. Earlier artwork revisions are retained for provenance but are not used by the figure builder. No credentials or service connection are included. The model is not called during figure rebuilding. `SOLVAI_ART_MODE=deterministic` substitutes local vector water and predictor glyphs while preserving all molecular and quantitative content.

| Source Data | Content |
|---|---|
| Figure 1c | Four matched PFAS model MAEs |
| Figure 2a | Screening counts |
| Figure 2b | Thirteen measured rows and paired errors; panel selects the primary nine |
| Figure 2cd | Five models on each of two cohorts |
| Figure 3a | Three frozen historical cohort summaries |
| Figure 3b | Thirty-five distant molecules and source-series information |
| Figure 3c | Three molecular examples, validated identities, provenance and selection rule |
| Figure 4ab | Twenty learning-curve means and subset SDs |
| Figure 4cd | Forty-two paired repeat values, including two single-fit points |
| Figure 5b | Fifteen model-by-size-stratum summaries; panel shows all 205 |
| Figure 5ac | All 205 heavy-atom counts and ridge-versus-tree paired errors |


The new evaluation protocol was committed before error scoring (private protocol commits `500684e`, `3669eb0`, `cf3bcda`); the pre-score input and prediction hashes are in `run_manifest.json`. Clark job PIDs, exit codes and end times are also there. The full frozen release's audit, metrics, artifact and release-manifest checks passed. Its old, separate all-test suite had 29 passes and seven presentation/figure-builder failures; those are recorded in the private readiness report rather than represented as a clean all-test run.

## Obtain the original inputs lawfully

The SolvAI frozen code and the original ARROW/external tables come from [Scientific-Computing-Lab/SolvAI](https://github.com/Scientific-Computing-Lab/SolvAI), commit `055a5f104dfe692d1c6194dc4c869f2db70ac0f2`. The article of record is Research Square v1, DOI [10.21203/rs.3.rs-11334582/v1](https://doi.org/10.21203/rs.3.rs-11334582/v1). FlexiSol's authors' data are linked from DOI [10.1039/D5SC06406F](https://doi.org/10.1039/D5SC06406F) and the source repository. Henry compilation v5 is at DOI [10.5194/acp-23-10901-2023](https://doi.org/10.5194/acp-23-10901-2023). Primary new PFAS measurements: DOI [10.1021/acs.est.3c02545](https://doi.org/10.1021/acs.est.3c02545); secondary sesquiterpene and organochlorine measurements: DOI [10.1016/j.chemosphere.2015.07.075](https://doi.org/10.1016/j.chemosphere.2015.07.075) and [10.1016/j.chemosphere.2005.06.035](https://doi.org/10.1016/j.chemosphere.2005.06.035). Bulk third-party tables and model weights are not redistributed here.

## Boundaries

The 220, 97 and 205 cohorts were previously examined; chemical and size analyses on them are retrospective. The nine new PFAS values come from one study. The full model improves against structure, but not against computed-ten or CombiSolv-only refits by point estimate. Neither source composition nor extrapolation has a validated universal winner. This package was prepared locally for author review; it does not claim submission or a public revision release.

Mathematical SVG annotations retain editable glyphs with explicit per-character coordinates, avoiding coordinate-list incompatibilities in SVG importers. The general Figure 1 learner is labelled Tabular ML; the caption identifies the actual frozen ExtraTrees predictor used for the displayed results.

## Supplementary figures and reading captions

`make_supplementary_figures.py` generates two additional vector plates using the same style and SVG text compatibility handling. The first displays all 156 molecule-by-model absolute errors (13 molecules, 12 models), with separate primary and secondary panels. The second displays all 220 historical paired errors, four fixed similarity-bin aggregates, and four overlapping source/speciation sensitivity subsets. Four `Source_Data_Supplementary_Figure_*` CSV files contain these exact plotted values; they supplement the original eleven main-figure CSVs. No new fit or prediction is introduced. `make_submission_figures.py` rebuilds all seven plates.

Full captions sit immediately below each figure in the manuscript and SI. The source archive also includes `figure_proofs.tex`, a five-page reading proof with the complete main-figure captions. To regenerate it from the editable manuscript using a TeX installation, run `python3 reproduction/build_figure_proofs.py --source PATH_TO_UNZIPPED_SOURCE`. Its captions are copied verbatim from `main.tex`. The SI contains ten methods/results sections, six captioned tables, two captioned figures and its own cited references.


## Input correction and source audit: 1 December 2026

The current manuscript uses corrected primary-source structures for FlexiSol rows 139 (4:2 FTMAC) and 145 (6:2 FTAC); each compilation input had one extra carbon. Experimental targets, cohorts, model seeds and fitting settings are unchanged. The correction follows the initially locked evaluation and is disclosed as postreview. `input_correction_20261201/` retains both structures, source crosswalks, original-output hashes and the 13 evaluated prediction rows. Full candidate inputs remain in the private source audit; acquire third-party tables from their cited source for reconstruction.

Clark reruns used the original source commit and unmodified prediction/control/learning scripts.132 unaffected endpoint/control predictions and 14,784 unaffected learning-curve predictions match exactly; subset-manifest bytes match. Intermediate neural-source descriptors differ by at most 3.82e-6, with no downstream effect on unchanged molecules. `results/locked_external_results/unchanged_prediction_verification.json` and `results/learning_curve/unchanged_learning_predictions.json` document those checks. `integrate_corrected_inputs.py` joins unchanged targets to those outputs and recomputes paired intervals. `score_learning_curve.py` accepts the deposited historical CSV directly.

Supplementary Data 6 contains every published Endo Table S5 variant on the nine primary compounds, matched through Table S2 molecular structures. COSMOtherm MAE/RMSE are 0.584/0.668 kcal/mol. NA HenryWin group-contribution values remain missing; seven-molecule support is reported separately. The primary labels retain their original 0.01 kcal/mol precision. The seven originally correct structures are an additional input-integrity sensitivity set, not an independent study.

`identity_audit_20261201/` independently verifies global exclusion of all 80 FreeSolv connectivity matches to ARROW-85, all five fold memberships, experimental-residual exclusions and byte-identical deposited OOF prediction lineage. It records source-metadata corrections and a 21-entry legacy HBA metadata discrepancy that does not enter the frozen feature assembly. The 85 PIMD8 values are the published 2022 calculations averaged across four groups; the 2023 ARROW-NN model is cited but not evaluated on this benchmark.

Current figures are rebuilt locally by make_publication_figures.py and make_supplementary_figures.py; three supplementary plates now accompany five main figures. Molecular depictions use RDKit 2026.03.5. `sync_manuscript_views.py --source <paper_directory>` derives the journal-order view; build_figure_proofs.py derives full captions verbatim from main.tex. The current upload has six Supplementary Data CSVs and sixteen Source Data CSVs. Use recompute_submission.py to validate headline values, and the repository's `make commschem-verify` to check public archives. Earlier dated run manifests remain historical records; the correction directory identifies the new inputs and outputs.
