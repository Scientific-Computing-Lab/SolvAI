# Current experiment and figure reproduction

This directory preserves the public supplementary-software payload from the audited hybrid submission candidate, unpacked for inspection and execution. `reproduction/` contains scripts, frozen results, font licenses, molecular coordinates, illustration provenance and the run manifest. `upload/` contains the 15 Source Data and five Supplementary Data CSVs used by those scripts. No API connection or credential is required.

From the repository root:

```bash
python3 repro/communications_chemistry_20261128/reproduction/recompute_submission.py \
  --upload repro/communications_chemistry_20261128/upload
```

For detailed source definitions, optional training dependencies, original measurement provenance and figure commands, see [reproduction/README.md](reproduction/README.md). Run its relative commands from this directory:

```bash
cd repro/communications_chemistry_20261128
python3 reproduction/compose_illustration_assets.py
python3 reproduction/make_publication_figures.py
python3 reproduction/make_supplementary_figures.py
```

Generated figures and Source Data go to `reproduction/figures/` and `reproduction/source_data/`; they do not overwrite the committed manuscript plates. Use the pinned figure environment listed in `reproduction/figure_environment.txt`. Saved molecular coordinates avoid requiring RDKit for the standard figure rebuild. Generated illustrative assets are deposited, so rebuilding does not call an image model. Set `SOLVAI_ART_MODE=deterministic` for the vector alternative.

The public workflow recomputes frozen outputs. Original bulk source tables must be obtained from their owners; exact private source-screen ledgers and machine logs are retained by the authors. The deposited pre-score hashes and command templates record the Clark experiments. No new model training was performed during the editorial audit or repository integration.

The preserved `reproduction/release_manifest.json` describes the complete submission ZIP layout; some upload documents therefore live in the [release archive](../../release/communications_chemistry_20261128/README.md), not this data-only `upload/` folder. `make commschem-verify` checks the full archives and this unpacked data together.
