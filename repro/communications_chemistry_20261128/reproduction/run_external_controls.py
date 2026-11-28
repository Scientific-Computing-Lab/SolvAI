#!/usr/bin/env python3
"""Matched no-label refits of the predeclared source controls on Clark."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser()
    for arg in ["repo", "workspace", "candidates", "locked", "out"]:
        p.add_argument("--" + arg, type=Path, required=True)
    a = p.parse_args()
    repo = a.repo.resolve()
    sys.path[:0] = [str(repo), str(repo / "scripts")]
    from confirmatory_common import MODEL_SEEDS, endpoint_model, load_confirmatory_data
    from solv_ai.features import descriptor_frame
    from solv_ai.teachers import _tree_predictions

    candidates = pd.read_csv(a.candidates)
    locked = pd.read_csv(a.locked)
    assert len(candidates) == len(locked) == 134
    assert candidates.flexisol_row.equals(locked.flexisol_row)
    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    overrides_root = repo / "results/confirmatory/teacher_refits"
    overrides = {s: overrides_root / s / "teacher_predictions.parquet" for s in ["combisolv_qm", "molsolv_smd", "confsolv"]}
    d = load_confirmatory_data(a.workspace.resolve(), overrides)
    columns = d.response_names
    rx = locked[["response__" + c for c in columns]].to_numpy(dtype=np.float32)
    structure = descriptor_frame(candidates.smiles.tolist())
    descriptor_columns = list(joblib.load(repo / "models/final/head.joblib")["descriptor_columns"])
    sx = structure[descriptor_columns].to_numpy(dtype=np.float32)
    assert sx.shape == (134, 2265) and rx.shape == (134, 15)
    op = _tree_predictions(structure, repo / "models/final/openff_teacher.joblib", ["openff23_dg", "openff23_exp_residual"])
    gb = _tree_predictions(structure, repo / "models/final/implicit_teacher.joblib", ["gbn2_alchemical_dg", "gbn2_exp_residual"])
    assert np.max(np.abs((op["openff23_dg"] + op["openff23_exp_residual"]).astype(np.float32) - rx[:, 6])) < 1e-5
    assert np.max(np.abs((gb["gbn2_alchemical_dg"] + gb["gbn2_exp_residual"]).astype(np.float32) - rx[:, 7])) < 1e-5
    computed_test = np.column_stack([rx[:, 0], op["openff23_dg"], gb["gbn2_alchemical_dg"], rx[:, 8:15]]).astype(np.float32)
    computed_train = np.vstack([
        np.column_stack([r["computation_core"], r["smd"], r["confsolv"]])
        for r in [d.public_responses, d.benchmark_responses]
    ]).astype(np.float32)
    train_structure = np.vstack([d.public_structure, d.benchmark_structure])
    train_response = np.vstack([d.public_responses["full"], d.benchmark_responses["full"]])
    train_y = np.concatenate([d.public.delta_g_exp.to_numpy(float), d.benchmark.delta_g_exp.to_numpy(float)])
    weight = np.concatenate([np.ones(len(d.public)), np.full(len(d.benchmark), 3.0)])
    assert len(train_y) == 1365
    block_slices = {
        "combisolv_only": slice(0, 1), "abraham_only": slice(1, 6),
        "openff_corrected_only": slice(6, 7), "gbn2_corrected_only": slice(7, 8),
        "smd_only": slice(8, 9), "confsolv_only": slice(9, 15),
    }
    cases = {"computed_ten": (computed_train, computed_test)}
    cases.update({name: (train_response[:, sl], rx[:, sl]) for name, sl in block_slices.items()})
    rng = np.random.default_rng(20261128)
    shuffle_index = rng.permutation(len(train_y))
    cases["shuffled_full_block"] = (train_response[shuffle_index], rx)
    result = candidates[["flexisol_row", "name", "smiles"]].copy()
    for name, (tr, te) in cases.items():
        tx = np.column_stack([train_structure, tr])
        ex = np.column_stack([sx, te])
        predictions = []
        for seed in MODEL_SEEDS:
            model = endpoint_model(seed)
            model.fit(tx, train_y, extratreesregressor__sample_weight=weight)
            predictions.append(model.predict(ex))
        result[name + "_prediction"] = np.mean(predictions, axis=0)
        print("completed", name, flush=True)
    # A classic one-source delta baseline learns experimental-minus-OpenFF correction
    # from the same molecular structure on the identical labels and weights.
    openff_train = train_response[:, 6]
    openff_test = rx[:, 6]
    residual_pred = []
    for seed in MODEL_SEEDS:
        model = endpoint_model(seed)
        model.fit(train_structure, train_y - openff_train, extratreesregressor__sample_weight=weight)
        residual_pred.append(model.predict(sx))
    result["openff_delta_prediction"] = openff_test + np.mean(residual_pred, axis=0)
    path = out / "matched_controls_no_labels.csv"
    result.to_csv(path, index=False, float_format="%.12g")
    manifest = {"protocol_commits": ["500684e", "3669eb0", "cf3bcda"], "candidate_sha256": sha(a.candidates), "locked_prediction_sha256": sha(a.locked), "output_sha256": sha(path), "n": len(result), "seeds": list(MODEL_SEEDS), "conditions": list(cases) + ["openff_delta"]}
    (out / "matched_controls_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
