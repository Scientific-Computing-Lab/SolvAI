# Independent scientific validation of the corrected revision

Audit date: 1 December 2026. This review used primary-source files, preserved prediction artifacts, independent numerical calculations, and the revised main manuscript and Supplementary Information. No models were fitted, no manuscript files were edited, and no private correspondence is included.

**Scientific verdict: pass. No critical numerical error or unsupported scientific claim was identified in the revised analysis.**

## Primary-source and numerical checks

- Fresh extraction and visual inspection of Endo Supplementary Tables S2 and S5 confirm all **21 structures and seven numeric columns**, including NA entries, against the transcribed source data. The corrected 4:2 FTMAC and 6:2 FTAC structures each remove one erroneous carbon and pass all source/earlier-evaluation identity exclusions.
- Published comparator predictions are matched to **exactly the same nine primary molecules**. The conversion factor is **RT ln(10) = 1.3642470139673302 kcal mol⁻¹** at 298.15 K. Every method uses the same preserved experimental targets. Conversion of the source's rounded experimental log values differs from those targets by at most **0.005526 kcal mol⁻¹**; this precision limit is disclosed rather than used to substitute different targets across models.
- The revised primary MAEs independently reproduce: structure-only **3.300455**, full SolvAI **1.435943**, computed ten **1.162510**, CombiSolv-derived control **1.184872**, and published COSMOtherm **0.584359 kcal mol⁻¹**. COSMOtherm and SolvAI RMSEs are **0.667776** and **1.683645**, respectively. All other reported comparator and sensitivity-subset errors also reproduce.
- Full-minus-structure MAE is **−1.864512**, with molecule-bootstrap 95% interval **[−2.982990, −0.770600]**, family-bootstrap interval **[−3.546870, −0.615358]**, and improvement in **8/9** molecules. Reported source-control contrasts reproduce. HenryWin's missing group-contribution predictions are retained; its seven-molecule comparison is correctly distinguished from the seven unchanged-input sensitivity molecules.
- **132** unaffected SolvAI/control hydration outputs are exactly unchanged. Intermediate response predictions differ by at most **3.8147×10⁻⁶**, with no hydration-output effect. All **11** unaffected evaluated Jazzy outputs and **14,784** unaffected learning-curve predictions are exactly unchanged; training-subset manifests are byte-identical. The complete original and corrected run artifacts were checked separately from the publication subset.
- Independent recalculation of **126** learning-repeat metrics and **30** deposited mean/sample-standard-deviation summaries agrees within **10⁻¹²**. Every primary PFAS subset retains a negative full-minus-structure contrast. The single 1,365-label fit is correctly distinguished from subset averages and the three-seed predictor.

## ARROW and provenance

All 85 experimental, classical and PIMD8 values exactly match original ARROW Supplementary Data 1a. Their MAEs are **0.7846482353** and **0.2048364706** for classical and PIMD8 calculations. The original article/SI support quantum-only monomer/dimer/multimer parameterization and the reported four-group simulation procedure. The manuscript correctly distinguishes these published 2022 calculations from the later ARROW-NN model and from experimentally supervised statistical prediction.

The separate identity audit verified original merged-table hashes and zero held-out identity overlap in every hydration fold and experimental-residual source. The source ledger now distinguishes exclusion from aggregation: OpenFF **603 → remove 80 → 523 → 520 molecules**; GBn2 **633 → remove 80 → 553 → 550 molecules**. The actual Popov-Lab source and uncertainty about its historical checkout/licence are represented transparently.

One reproducibility limitation remains: **21 cached legacy HBA metadata values** differ from current ingestion outputs, including under the pinned runtime. Identities, labels and all other original table columns match; the endpoint reads a separate verified-order RDKit/Morgan feature cache. The cause of the metadata difference is not established and must not be described as complete bytewise reconstruction of the original training Parquets.

## Manuscript assessment

The correction chronology, unchanged cohorts and fitting recipes, retrospective addition of published comparators, source rounding, common-support comparisons and single-study limitations are explicit. The text does not claim six-source necessity, superiority over direct COSMOtherm, physical equivalence to ARROW, a measured speedup, or prospective validation after the input corrections. The three requested wording clarifications were applied; SI now refers to **merged-table hashes** and uses deposited fold IDs **0–4**.

The downloader correction is resolved: `scripts/download_data.py` now writes the verified Popov-Lab files to `data/external/repos/mlimplicitsolvent-RAW/`, matching `training/scripts/prepare_implicit_solvent_teacher.py:23`. The companion JSON confirms this final path alignment.

The companion JSON records compact checks, metrics, limitations and reviewed-source hashes. Detailed audit scripts and numerical tables are retained separately. Bibliography compilation and final visual PDF inspection are outside this scientific validation.
