#!/usr/bin/env python3
"""Generate frozen SolvAI and matched structural predictions before labels are joined."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo", required=True, type=Path)
    parser.add_argument("--workspace", required=True, type=Path)
    parser.add_argument("--candidates", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    repo = args.repo.resolve()
    workspace = args.workspace.resolve()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(repo))
    sys.path.insert(0, str(repo / "scripts"))
    from confirmatory_common import MODEL_SEEDS, endpoint_model, load_confirmatory_data
    from solv_ai.features import canonicalize, descriptor_frame
    from solv_ai.teachers import response_features

    candidates = pd.read_csv(args.candidates)
    assert len(candidates) == 134
    assert candidates.flexisol_row.is_unique
    smiles = [canonicalize(s)[0] for s in candidates.smiles.astype(str)]
    descriptors = descriptor_frame(smiles)
    model_dir = repo / "models/final"
    head = joblib.load(model_dir / "head.joblib")
    columns = list(head["descriptor_columns"])
    structural = descriptors[columns].to_numpy(dtype=np.float32)
    assert structural.shape == (134, 2265)
    responses = response_features(smiles, descriptors, model_dir).astype(np.float32)
    assert responses.shape == (134, 15) and np.isfinite(responses).all()
    full_x = np.column_stack([structural, responses])
    full_prediction = np.mean([m.predict(full_x) for m in head["models"]], axis=0)

    overrides_root = repo / "results/confirmatory/teacher_refits"
    overrides = {
        "combisolv_qm": overrides_root / "combisolv_qm/teacher_predictions.parquet",
        "molsolv_smd": overrides_root / "molsolv_smd/teacher_predictions.parquet",
        "confsolv": overrides_root / "confsolv/teacher_predictions.parquet",
    }
    data = load_confirmatory_data(workspace, overrides)
    structure_benchmark, structure_public = data.feature_sets["A_structure_only"]
    y = np.concatenate([data.public.delta_g_exp.to_numpy(float), data.benchmark.delta_g_exp.to_numpy(float)])
    weights = np.concatenate([np.ones(len(data.public)), np.full(len(data.benchmark), 3.0)])
    train_x = np.vstack([structure_public, structure_benchmark])
    structure_predictions = []
    for seed in MODEL_SEEDS:
        model = endpoint_model(seed)
        model.fit(train_x, y, extratreesregressor__sample_weight=weights)
        structure_predictions.append(model.predict(structural))
    structure_prediction = np.mean(structure_predictions, axis=0)

    result = candidates[["flexisol_row", "name", "smiles", "source_ref"]].copy()
    result["canonical_smiles_evaluated"] = smiles
    result["structure_only_prediction"] = structure_prediction
    result["solvai_prediction"] = full_prediction
    for i, name in enumerate(data.response_names):
        result[f"response__{name}"] = responses[:, i]
    path = out / "locked_predictions_no_labels.csv"
    result.to_csv(path, index=False, float_format="%.12g")
    manifest = {
        "repo_commit": "055a5f104dfe692d1c6194dc4c869f2db70ac0f2",
        "protocol_commit": "3669eb0",
        "candidate_sha256": sha256(args.candidates),
        "output_sha256": sha256(path),
        "head_sha256": sha256(model_dir / "head.joblib"),
        "n": len(result),
        "model_seeds": list(MODEL_SEEDS),
        "python": sys.version,
    }
    (out / "prediction_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
