# Communications Chemistry submission candidates — 28 November 2026

Prepared for author review; not submitted. These ZIPs are the exact archives independently validated after the editorial reconstruction:

- [Hybrid artwork](SolvAI_editorial_revision_hybrid.zip): author-requested generated illustrative water/predictor components, with disclosure and provenance.
- [Deterministic artwork](SolvAI_editorial_revision_deterministic.zip): local vector substitutes for those components; scientific molecular and quantitative content is unchanged.

Each archive has 33 upload files, a SHA-256 release manifest and an upload guide. It includes the journal-order PDF; source ZIP (also builds the illustrated reading copy); SI; draft cover letter and response; seven figure plates; 15 Source Data CSVs; five Supplementary Data CSVs; and supplementary software. Select one complete variant so artwork, captions and disclosure agree.

The source and manifests identify the editorial source commit `22df6e869632beb0338270977f283525711c33b6`. Later repository-integration commits add distribution files and documentation; they do not change the scientific text. The original experiment code base remains `055a5f104dfe692d1c6194dc4c869f2db70ac0f2`.

## Author decisions retained

1. SI S7 prints a high-similarity full-model MAE of **1.004**; its deposited value **1.0048413091374941** ordinarily rounds to **1.005** at three decimals.
2. SI S2 prints **Kc≈76.9**; the displayed inputs multiply to **76.8476679163**, ordinarily **76.8** at one decimal. The displayed hydration energy **−2.57** remains consistent.
3. The hybrid generated pictograms require journal-policy classification. The deterministic alternative avoids those generated components. Neither variant claims journal approval.
4. Authors must approve interpretation, declarations, correspondence and final submission.

The two numerical presentations were already present before the editorial audit and remain unchanged under its explicit numerical-preservation requirement. Their proposed corrections are documented rather than silently applied.

## Verification

Run `make commschem-verify` from the repository root. It verifies ZIP CRCs, all upload-manifest hashes, both source archives, full-caption agreement, canonical hybrid source agreement and all 20 CSVs against the unpacked reproduction tree. It also recomputes the main MAEs from delivered measurements/predictions. `python3 scripts/verify_release_manifest.py` checks the repository-wide artifact manifest.

The prior full archive check compiled eight targets from fresh extraction, without warnings, and matched delivered PDF text/pagination. Final visual review covered all 121 rendered pages across 13 PDFs through direct inspection and pixel-identity checks. See [verification evidence](../../reports/communications_chemistry_20261128/README.md).
