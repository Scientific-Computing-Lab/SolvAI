#!/usr/bin/env python3
"""Hash the canonical scientific and publication artifacts."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TARGETS = [
    "data/benchmark/arrow_solvation_master.parquet",
    "data/manifests/endpoint_label_manifest.json",
    "data/manifests/training_source_manifest.json",
    "results/paper_metrics.json",
    "results/paper_metrics.csv",
    "results/final_metrics.json",
    "results/model_comparison.csv",
    "results/confirmatory/standardized_exclusion_endpoint_predictions.parquet",
    "results/confirmatory/standardized_exclusion_endpoint_shuffle_predictions.parquet",
    "results/confirmatory/standardized_exclusion_global_separation_predictions.parquet",
    "results/confirmatory/zero_arrow_transfer_predictions.parquet",
    "results/confirmatory/confirmatory_summary.json",
    "results/michael_30aug_sensitivity/weight1_predictions.parquet",
    "results/michael_30aug_sensitivity/weight1_metrics.csv",
    "results/michael_30aug_sensitivity/weight1_paired_comparison.csv",
    "results/michael_30aug_sensitivity/weight1_metadata.json",
    "results/tier_a_external/qualification/tier_a_qualification_audit.csv",
    "results/tier_a_external/qualification/tier_a_qualification_audit.parquet",
    "results/tier_a_external/qualification/tier_a_qualification_summary.json",
    "results/tier_a_external/qualification/tier_a_identity_matches.csv",
    "results/tier_a_external/qualification/tier_a_exclusions.csv",
    "results/tier_a_external/qualification/tier_a_endpoint_disjoint.csv",
    "results/tier_a_external/qualification/tier_a_endpoint_disjoint.parquet",
    "results/tier_a_external/qualification/tier_a_strict_response_source_disjoint.csv",
    "results/tier_a_external/qualification/tier_a_strict_response_source_disjoint.parquet",
    "results/tier_a_external/qualification/tier_a_teacher_exposure_summary.csv",
    "results/tier_a_external/evaluation/tier_a_external_predictions.csv",
    "results/tier_a_external/evaluation/tier_a_external_predictions.parquet",
    "results/tier_a_external/evaluation/tier_a_external_response_features.parquet",
    "results/tier_a_external/evaluation/tier_a_external_metrics.csv",
    "results/tier_a_external/evaluation/tier_a_external_paired_comparisons.csv",
    "results/tier_a_external/evaluation/tier_a_external_descriptive_strata.csv",
    "results/tier_a_external/evaluation/tier_a_external_metadata.json",
    "audits/leakage_audit.json",
    "audits/confirmatory/chemical_distance_audit.json",
    "audits/confirmatory/standardized_exclusion_refit_verification.json",
    "audits/artifact_audit.json",
    "models/final/manifest.json",
    "results/runtime/runtime_benchmark.json",
    "release/CONFIRMATORY_FREEZE.md",
    "release/MICHAEL_30AUG_SENSITIVITY_FREEZE.md",
    "release/TIER_A_EXTERNAL_VALIDATION_FREEZE.md",
    "reports/CONFIRMATORY_ANALYSIS.md",
    "reports/TIER_A_EXTERNAL_VALIDATION.md",
    "README.md",
    "assets/readme/solvai-hero.svg",
    "CITATION.cff",
    "pyproject.toml",
    "paper/README.md",
    "paper/main.tex",
    "paper/references.bib",
    "paper/main.pdf",
    "paper/supplementary/supplementary.tex",
    "paper/supplementary_data/Supplementary_Data_1_experiment_ledger.xlsx",
    "paper/supplementary_data/Supplementary_Data_2_molecule_predictions.xlsx",
    "paper/supplementary_data/Supplementary_Data_3_split_assignments.xlsx",
    "paper/supplementary_data/Supplementary_Data_4_teacher_manifests.xlsx",
    "paper/supplementary_data/Supplementary_Data_5_tier_a_external_validation.xlsx",
    "paper/figures/main/fig1_concept.pdf",
    "paper/figures/main/fig2_headline.pdf",
    "paper/figures/main/fig3_transfer.pdf",
    "paper/figures/main/fig4_frontier.pdf",
    "paper/supplementary/figures/Supp_Fig1_residuals.pdf",
    "paper/supplementary/figures/Supp_Fig2_provenance.pdf",
    "paper/supplementary/figures/Supp_Fig3_alternatives.pdf",
    "paper/supplementary/figures/Supp_Fig4_lambda_response.pdf",
    "paper/supplementary/figures/Supp_Fig5_extrapolation.pdf",
    "paper/supplementary_data/Supplementary_Data_1_experiment_ledger.csv",
    "paper/supplementary_data/Supplementary_Data_2_molecule_predictions.csv",
    "paper/supplementary_data/Supplementary_Data_3_split_assignments.csv",
    "paper/supplementary_data/Supplementary_Data_4_teacher_priors.csv",
    "paper/supplementary_data/Supplementary_Data_5_tier_a_predictions.csv",
    "paper/supplementary_data/Supplementary_Data_5_tier_a_qualification.csv",
]

# The current journal PDF includes its supplement. Retain hashes for every vector
# asset and frozen analysis input used by the journal extension as well.
TARGETS += ["repro/JOURNAL_COMPARISONS.md", "repro/JOURNAL_FIGURES.md",
            "paper/endpoint_results.tex", "paper/endpoint_size_results.tex", "paper/endpoint_methods.tex",
            "paper/supplementary/endpoint_methods.tex"]
for pattern in (
    "paper/figures/journal/*.pdf", "paper/figures/journal/*.svg",
    "paper/figures/journal/sources.json", "paper/figures/journal/teaser_components/*.png", "paper/figures/journal/teaser_components/*.json", "paper/tables/journal*.tex",
    "paper/supplementary/tables/*.tex", "paper/supplementary/figures/*.pdf",
    "paper/supplementary/figures/*.svg", "results/journal_20261002/*.csv",
    "results/journal_20261002/*.json",
    "paper/tables/endpoint*.tex", "results/endpoint_models_20261006/*.csv",
    "results/endpoint_models_20261006/*.json", "repro/endpoint_models/*.md",
    "repro/endpoint_models/implementation/*.py", "scripts/make_endpoint*.py",
    "scripts/*journal*.py", "paper/supplementary/figures/endpoint_components/*.png",
    "paper/supplementary/figures/endpoint_components/*.svg",
    "repro/response_sources/*.py", "repro/response_sources/*.md",
):
    TARGETS.extend(str(path.relative_to(ROOT)) for path in sorted(ROOT.glob(pattern)))
# Current Communications Chemistry revision and its verified distribution payload.
# Earlier artifacts remain hashed for historical reproducibility.
for directory in (
    "paper/communications_chemistry_revision",
    "release/communications_chemistry_20261128",
    "reports/communications_chemistry_20261128",
    "repro/communications_chemistry_20261128",
):
    for path in sorted((ROOT / directory).rglob("*")):
        if not path.is_file() or "__pycache__" in path.parts:
            continue
        if path.suffix in {".aux", ".bbl", ".bcf", ".blg", ".fdb_latexmk", ".fls", ".log", ".out", ".toc"}:
            continue
        relative = str(path.relative_to(ROOT))
        if relative.startswith(("repro/communications_chemistry_20261128/reproduction/figures/",
                                "repro/communications_chemistry_20261128/reproduction/source_data/")):
            continue
        TARGETS.append(relative)
TARGETS += ["Makefile", ".gitattributes", ".gitignore", "scripts/verify_commschem_release.py", "scripts/build_release_manifest.py"]
TARGETS = list(dict.fromkeys(TARGETS))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    files = {}
    for relative in TARGETS:
        path = ROOT / relative
        if not path.is_file():
            raise FileNotFoundError(path)
        files[relative] = {"bytes": path.stat().st_size, "sha256": sha256(path)}
    manifest = {"schema_version": 1, "files": files}
    output = ROOT / "release_manifest.json"
    output.write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Hashed {len(files)} canonical artifacts")


if __name__ == "__main__":
    main()
