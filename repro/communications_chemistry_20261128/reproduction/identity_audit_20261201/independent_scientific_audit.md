# Independent ARROW-85 identity-exclusion and prediction audit

Audit date: 1 December 2026. This audit reads source data, code, fold records and predictions; it performs no model fitting and changes no manuscript or original training artifact. Publication tables contain aggregate audit results, not private correspondence or restricted source tables.

## Finding

**The deposited MAE of 0.2022340672 kcal mol⁻¹ is supported by held-out ARROW predictions whose public hydration and experimental-residual source pools exclude all ARROW identities.** FreeSolv copies were removed globally before public-label aggregation, so they are absent in every hydration fold. The remaining 68 ARROW labels are then used as that fold’s training labels.

The independently downloaded FreeSolv release contains 80 of 85 ARROW molecules by connectivity; 78 match full InChIKey/canonical isomeric SMILES. The two stereochemical differences are 2-butanol and 2-pentanol. Only 43 of the 80 experimental values are identical at tolerance 10⁻¹⁰ kcal mol⁻¹; 37 differ, with a maximum difference of 0.18. Thus the overlap count is correct at connectivity level, but the values are not uniformly identical.

## Direct data and fold evidence

The original training-workspace tables were copied read-only and their SHA-256 hashes exactly match the deposited manifest: legacy 1,147 rows (`f79d8826…aab2d5`), expanded 5,075 (`603ed02b…c4`). Reconstruction from the pinned FreeSolv/CombiSolv inputs and checksum-verified SoluteML archive reproduces every molecule ID, row order and experimental label. Applying the recorded selection yields the actual 1,280 public training molecules: 1,147 legacy plus 133 SoluteML additions.

Fresh RDKit checks find **zero** overlap with ARROW-85 under canonical isomeric SMILES, full InChIKey, connectivity, fragment parent, uncharged parent and canonical tautomer identity. All five training manifests also have zero overlap with their held-out molecules under all six definitions.

| Primary fold | ARROW held out | ARROW training | Public training | FreeSolv copies of held-out molecules removed | Remaining identity overlap |
|---|---:|---:|---:|---:|---:|
| 0 | 17 | 68 | 1,280 | 17 | 0 |
| 1 | 17 | 68 | 1,280 | 16 | 0 |
| 2 | 17 | 68 | 1,280 | 17 | 0 |
| 3 | 17 | 68 | 1,280 | 16 | 0 |
| 4 | 17 | 68 | 1,280 | 14 | 0 |

These are portions of one global exclusion of 80 FreeSolv records, not five different public-label pools. CombiSolv-Exp removes 73 matching water records; SoluteML removes 86 water records representing 84 ARROW identities. Thirty preserved matched graph-baseline logs independently retain exactly the reconstructed 1,348 training IDs and 17 held-out IDs for their respective folds. They corroborate pool membership; they are later graph-baseline logs, not original SolvAI fit manifests. Direct checks of the original cached structure-feature tables also confirm exact ordered alignment with the 5,075 public and 85 ARROW rows; each residual/Abraham prediction table covers all 5,160 destination identities without omissions.

The operative source locations are `training/arrow_distill/data.py:241` (global FreeSolv/CombiSolv exclusion before aggregation), `training/scripts/prepare_soluteml_hydration.py:36` (SoluteML exclusion), `scripts/confirmatory_common.py:38` (1,280-row selection) and `scripts/confirmatory_common.py:222` with `scripts/run_confirmatory_endpoint.py:23` (public labels plus only the 68 training ARROW labels).

## Experimental-residual supervision

Both raw source ingestions were reconstructed independently from public upstream files and compared with the deposited retained tables.

| Source | Raw records | ARROW records removed | Retained records before connectivity aggregation | Retained molecules | Remaining exact/standardized ARROW matches |
|---|---:|---:|---:|---:|---:|
| OpenFF 2.3.0 | 603 | 80 | 523 | 520 | 0 |
| GBn2 source | 633 | 80 | 553 | 550 | 0 |

All retained OpenFF identities and numeric targets reproduce exactly. GBn2 identities reproduce exactly and numeric targets agree to 7.2×10⁻¹⁵ kcal mol⁻¹. The residuals are computed only after benchmark exclusion: FreeSolv experiment minus OpenFF calculation (`prepare_openff_alchemical_teacher.py:44`), and source `exp_dG` minus `delta_F` (`prepare_implicit_solvent_teacher.py:48`). Each source removes the same 17, 16, 17, 16 and 14 held-out copies by primary fold. The retained Abraham source (8,098 molecules) is also clean under all six identity definitions.

## Exact prediction lineage and deployment distinction

`scripts/run_standardized_exclusion_endpoints.py` calls the fixed-fold endpoint runner with the standardized-exclusion CombiSolv-QM, MolSolv-SMD and ConfSolv teacher outputs. Its `standardized_exclusion_primary` partition contains all 680 predictions (85 molecules × eight methods). Pivoting those rows and joining the two physical-reference columns reconstructs **all 17 columns of Supplementary Data 2 byte for byte**, SHA-256 `777021b7a33f1489aea122488b144ab883154bf3d02fca431b86a231f6066461`.

Recomputed MAEs are 0.20223406721910994 for full SolvAI, 0.30334846559549733 for the matched structure learner, 0.20483647058823526 for PIMD8 and 0.7846482352941176 for classical ARROW. No model refit was used to obtain these results.

The packaged `models/final/head.joblib` is a different, post-evaluation fit. `scripts/package_confirmatory_artifact.py:28` deliberately trains it on 1,280 public plus all 85 ARROW labels (1,365 total). Its predictions on ARROW must not be substituted for the recorded held-out predictions. Serialized tree sample counts corroborate 1,365 for the deployed heads and 520/550 for the OpenFF/GBn2 physical and residual teachers; they do not encode a row-identity manifest.

## Provenance corrections requested

1. **OpenFF:** in `data/manifests/training_source_manifest.json:58` and the matching row of `data/manifests/training_source_manifest.csv`, change `benchmark_overlaps_removed` from 83 to **80**, retain `original_records=603` and `filtered_records=520`, and separately record **3 rows collapsed by connectivity aggregation**. Record the actual ingested upstream path `openforcefield/alchemical-benchmark-resources/submissions/2026_03_17_openff-2.3.0_freesolv/get_results/output/computational_results.json.bz2`. Verification retrieval commit: `8f500d41704b68c58160a7f942ed0f2f155ac846`; this is a verified current snapshot, not a claim about the unrecorded historical checkout.
2. **GBn2:** in the same JSON at lines 69–80 and corresponding CSV row, use **`original_records=633`, `benchmark_overlaps_removed=80`, `filtered_records=550`, `connectivity_aggregation_reduction=3`**. The actual source is **`Popov-Lab-UNC/mlimplicitsolvent-RAW`**, files `explicit.csv` and `yank.csv`, as required by the ingestion code; the listed `rinikerlab/GNNImplicitSolvent` source is incorrect for this retained table. Verification retrieval commit: `52b03ada9ece3ab1a586371db0fe1d201b260f54`. The assigned DOI and CC-BY-SA data licence are not established by that upstream repository; replace them with verified provenance or explicitly mark them unverified. Its root README supplies no citation and no root licence file was found at that commit.
3. **Reproduction routing:** `scripts/download_data.py`, its `implicit` branch, currently directs users to the unrelated Riniker repository. Correct the source retrieval instructions to the actual Popov-Lab files plus the pinned FreeSolv identity mapping. Keep the current retained-table SHA-256 values, which were verified.

These metadata defects do not change the freshly verified exclusions or the deposited OOF metric.

## Corrected PFAS structures

The corrected Endo structures, 4:2 FTMAC (`TYNRPOFACABVSI-UHFFFAOYSA-N`) and 6:2 FTAC (`VPKQPPJQTZJZDB-UHFFFAOYSA-N`), have zero matches under all six identity definitions in the actual/reconstructed public hydration pool, all six source-supervision tables, ARROW-85 and all 221 historical Tier-A qualification records (including the 220 previously evaluated records). For MolSolv and ConfSolv, every fluorinated source SMILES was freshly standardized; these operations cannot create fluorine from a fluorine-free input. Recovered original CombiSolv-QM data close the initial missing-source gap. The corrected identities therefore retain eligibility under the recorded source/earlier-evaluation exclusion rules. Their new predictions and revised performance claims require a separate audit.

## Reproduction and scope

Audit scripts and full evidence are saved alongside this report. `run_pinned_audit.py` runs ingestion/identity comparisons only; `reconstruct_deposited_csv.py` recreates the deposited CSV without fitting. The final repeat used Python 3.11.15, RDKit 2026.03.5, pandas 3.0.5 and NumPy 2.4.6. `publication_tables/` contains publication-suitable counts, identities of the two corrected queries, and hashes. Raw downloaded and original merged source tables remain private under `private_inputs/`; they are not publication attachments.

One limited reconstruction difference remains: 21 cached legacy `hba` metadata values differ from values calculated by the current ingestion function, including under the pinned runtime. All other original table columns, molecular identities and hydration labels agree. The cause is not established. This metadata column is not used by the endpoint input assembly, which reads the separate frozen `rdkit__*`/`morgan2__*` feature cache; no features or models were regenerated for this audit. This discrepancy should be preserved as a reproducibility note rather than described as complete bytewise reconstruction of the training Parquets.

The original-table access gap is resolved. This audit establishes molecular identity exclusion and recorded prediction lineage; it does not rerun the original SolvAI model fitting or assert a new prospective performance result.
