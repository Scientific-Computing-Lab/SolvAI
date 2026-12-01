# SolvAI

SolvAI transfers information from six solvent datasets into 15 predicted descriptors, then combines them with molecular structural features to predict hydration free energy. The released predictor starts from a SMILES string and performs no new solvent simulation for the query.

The current manuscript is **Learning hydration free energies of fluorinated solutes from limited experimental data**, prepared for Communications Chemistry and independently audited on 28 November 2026.

[Read the manuscript](paper/communications_chemistry_revision/main.pdf) · [Supplementary Information](paper/communications_chemistry_revision/supplementary_information.pdf) · [Figures with captions](paper/communications_chemistry_revision/figure_proofs.pdf) · [Submission packages](release/communications_chemistry_20261128/README.md)

## Findings and scope

In a locked-cohort evaluation with two postreview molecular-input corrections of nine neutral PFAS measured in pure water, adding the predicted solvent descriptors reduces mean absolute error from 3.300 to 1.436 kcal mol⁻¹ relative to the matched structure-only learner; eight of nine predictions improve. All nine measurements come from one study. Matched refits using ten computed descriptors or one CombiSolv-derived descriptor have lower point errors (1.163 and 1.185); their paired contrasts do not establish superiority over the full model. Published direct COSMOtherm predictions have lower MAE (0.584) on the identical nine molecules. Four independently traced Henry-law measurements form a separate secondary cohort. The 1 December source audit and fixed-recipe reruns are documented in the current SI and reproduction package.

| Evaluation | Structure only | Full 15 descriptors | Molecules |
|:--|--:|--:|--:|
| Corrected pure-water PFAS | 3.300 | 1.436 | 9 |
| Separate Henry measurements | 0.875 | 0.807 | 4 |
| Historical ARROW, out of fold | 0.303 | 0.202 | 85 |
| Historical external, absent from hydration fitting | 1.532 | 1.153 | 220 |
| Nested subset also absent from six supervised source tables | 2.138 | 1.536 | 97 |

Values are MAE in kcal mol⁻¹. Historical cohorts were previously examined and provide descriptive context. The strict 97 are nested within the external 220; their median error increases from 1.102 to 1.244 despite the lower mean error. Historical gains concentrate in a few chemical series. Label-count controls hold source supervision fixed; the size diagnostic reuses an earlier holdout and does not guarantee source-disjoint evaluation for its 192 public molecules. The paper retains these limits and the simpler-source controls.

The current evidence supports transferred solvent information for the tested fluorinated solutes. It does not establish that six sources are necessary or that transfer holds across chemical families. Earlier endpoint-architecture comparisons remain in [their reproduction archive](repro/endpoint_models/README.md); they are not the basis for a cross-architecture claim in the current manuscript.

## Quick start

Requires Python 3.11, [uv](https://docs.astral.sh/uv/) and [Git LFS](https://git-lfs.com/). The public SMILES-only command uses the packaged ExtraTrees endpoint. Pull its existing LFS model files before predicting.

```bash
git lfs install
git clone https://github.com/Scientific-Computing-Lab/SolvAI.git
cd SolvAI
git switch revision/editorial-audit-2026-11-28
git lfs pull
make setup
uv run solvai predict 'CCO'
```

```python
from solv_ai import predict_smiles
predictions, spread = predict_smiles(["CCO", "c1ccccc1"])
```

Predictions and seed-ensemble spread are in kcal mol⁻¹. The spread is not a calibrated prediction interval. The scope remains supported neutral molecules near room temperature; see the [model card](models/final/MODEL_CARD.md).

## Build and verify the current paper

With Python 3 and a LaTeX installation providing `latexmk`:

```bash
make commschem-paper
make commschem-verify
python3 scripts/verify_release_manifest.py
```

`commschem-paper` builds the illustrated reading copy, separate SI, five captioned figure proofs, journal-order manuscript from committed sources into `build/communications_chemistry/`. The deposited, hash-verified PDFs remain unchanged. `commschem-verify` checks both delivered archives, their manifests, source/data agreement and the main numerical summaries without model training. The [current reproduction guide](repro/communications_chemistry_20261128/README.md) documents figure rebuilding and the deposited experiment scripts.

| Material | Location |
|:--|:--|
| Current manuscript, SI and editable figures | [paper/communications_chemistry_revision/](paper/communications_chemistry_revision/README.md) |
| Public scientific archives for both artwork variants | [release/communications_chemistry_20261128/](release/communications_chemistry_20261128/README.md) |
| Current code, figure assets, 15 Source Data and 5 Supplementary Data CSVs | [repro/communications_chemistry_20261128/](repro/communications_chemistry_20261128/README.md) |
| Scientific package verification record | [reports/communications_chemistry_20261128/](reports/communications_chemistry_20261128/README.md) |
| Earlier manuscript and analysis history | [paper/README.md](paper/README.md) · [original reproduction guide](repro/QUICK_REPRODUCTION.md) |

The Communications Chemistry package has not been submitted. The author approved two SI rounding corrections, now applied. The deterministic artwork version is selected for submission; the hybrid version remains a development alternative. Private cover letters, referee reports, responses and editorial working notes are excluded from the current public release. See the [release notes](release/communications_chemistry_20261128/README.md).

## Citation and license

Gal Oren, Boris Fain and Michael Levitt. *Learning hydration free energies of fluorinated solutes from limited experimental data.* Current manuscript and software citation metadata: [paper](paper/communications_chemistry_revision/main.pdf), [CITATION.cff](CITATION.cff).

The code is [MIT licensed](LICENSE). Third-party data, fonts and model weights retain their original terms; see [data provenance](repro/DATA_PROVENANCE.md) and the current reproduction guide. Bulk third-party source tables and licensed fitted contexts are not redistributed.
