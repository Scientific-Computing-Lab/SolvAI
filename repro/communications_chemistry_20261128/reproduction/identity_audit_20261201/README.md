# Publication audit tables

Aggregate findings from an independent read-only audit on 1 December 2026. No model fitting, private correspondence, raw licensed data, or merged public-source tables are included.

- `ARROW_fold_exclusion_summary.csv`: held-out molecule counts and source-copy exclusions, with six identity definitions reported separately. Source exclusions are global; per-fold counts refer to each held-out subset.
- `experimental_residual_source_exclusion_counts.csv`: direct raw-source reconstruction, distinguishing benchmark removal from aggregation of duplicate connectivities.
- `deposited_prediction_lineage.json`: byte-identical reconstruction of deposited Supplementary Data 2 from preserved OOF outputs, plus recomputed MAEs.
- `corrected_pfas_identity_exclusion_summary.csv` and `corrected_pfas_query_identities.csv`: fresh exact/standardized identity checks for the two corrected structures. These are eligibility checks; revised prediction performance is outside this audit.
- `audit_metadata.json`: software versions, provenance hashes, and original-table verification.
- `provenance_metadata_corrections.json`: requested source-manifest corrections supported by the audit.

The accompanying report explains scope and limitations. Fold manifests reconstructed from original tables are corroborated by preserved later matched graph-baseline logs, not presented as original SolvAI fit logs.
