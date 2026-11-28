#!/usr/bin/env python3
"""Recreate the exploratory 1,160/205 size holdout and fit simple matched controls."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LinearRegression, Ridge
from sklearn.metrics import mean_absolute_error
from sklearn.model_selection import KFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def ridge_fit_predict(x, y, weights, train, test):
    grid = [0.1, 1.0, 10.0, 100.0, 1000.0]
    folds = KFold(n_splits=3, shuffle=True, random_state=20261128)
    cv = {}
    for alpha in grid:
        scores = []
        for inner_train, inner_val in folds.split(train):
            tr, va = train[inner_train], train[inner_val]
            model = make_pipeline(SimpleImputer(strategy="median", add_indicator=True), StandardScaler(), Ridge(alpha=alpha, solver="lsqr"))
            model.fit(x[tr], y[tr], ridge__sample_weight=weights[tr])
            scores.append(float(mean_absolute_error(y[va], model.predict(x[va]))))
        cv[str(alpha)] = scores
    best = min(grid, key=lambda alpha: (np.mean(cv[str(alpha)]), alpha))
    model = make_pipeline(SimpleImputer(strategy="median", add_indicator=True), StandardScaler(), Ridge(alpha=best, solver="lsqr"))
    model.fit(x[train], y[train], ridge__sample_weight=weights[train])
    return model.predict(x[test]), best, cv


def main():
    p = argparse.ArgumentParser()
    for arg in ["repo", "workspace", "out"]:
        p.add_argument("--" + arg, type=Path, required=True)
    a = p.parse_args()
    repo = a.repo.resolve()
    sys.path[:0] = [str(repo), str(repo / "scripts")]
    from confirmatory_common import MODEL_SEEDS, endpoint_model, load_confirmatory_data
    overrides_root = repo / "results/confirmatory/teacher_refits"
    overrides = {s: overrides_root / s / "teacher_predictions.parquet" for s in ["combisolv_qm", "molsolv_smd", "confsolv"]}
    d = load_confirmatory_data(a.workspace.resolve(), overrides)
    frame = pd.concat([d.public.assign(source="public"), d.benchmark.assign(source="arrow")], ignore_index=True)
    smiles = frame.canonical_smiles.astype(str).tolist()
    mols = [Chem.MolFromSmiles(s) for s in smiles]
    assert all(m is not None for m in mols)
    heavy = np.array([m.GetNumHeavyAtoms() for m in mols])
    carbon = np.array([sum(a.GetAtomicNum() == 6 for a in m.GetAtoms()) for m in mols])
    train, test = [], []
    for source in ["public", "arrow"]:
        eligible = np.flatnonzero(frame.source.eq(source))
        n = max(1, round(0.15 * len(eligible)))
        order = sorted(eligible, key=lambda i: (-int(heavy[i]), str(frame.molecule_id.iloc[i])))
        test.extend(order[:n])
        train.extend(order[n:])
    test = np.array(sorted(test), dtype=int)
    train = np.array(sorted(train), dtype=int)
    assert len(train) == 1160 and len(test) == 205
    y = frame.delta_g_exp.to_numpy(float)
    weight = np.where(frame.source.eq("arrow"), 3.0, 1.0)
    x_structure = np.vstack([d.public_structure, d.benchmark_structure])
    responses = np.vstack([d.public_responses["full"], d.benchmark_responses["full"]])
    x_full = np.column_stack([x_structure, responses])
    # The raw RDKit Ipc descriptor grows approximately exponentially with
    # structure size. Use the prior study's fixed transform before ridge;
    # otherwise a few held-out molecules yield meaningless thousand-kcal/mol
    # extrapolations. The scaler and ridge tuning remain training-only.
    ridge_structure = x_structure.astype(float).copy()
    descriptor_columns = list(joblib.load(repo / "models/final/head.joblib")["descriptor_columns"])
    for name in ["Ipc", "BertzCT", "Kappa1", "Kappa2", "Kappa3"]:
        j = descriptor_columns.index("rdkit__" + name)
        v = ridge_structure[:, j]
        ridge_structure[:, j] = np.log1p(np.maximum(v, 0)) if name == "Ipc" else np.sign(v) * np.log1p(np.abs(v))
    ridge_full = np.column_stack([ridge_structure, responses])
    result = frame.loc[test, ["molecule_id", "canonical_smiles", "source", "delta_g_exp"]].copy().reset_index(drop=True)
    result["heavy_atoms"] = heavy[test]
    result["carbon_atoms"] = carbon[test]
    size_x = np.column_stack([heavy, carbon]).astype(float)
    linear = LinearRegression()
    linear.fit(size_x[train], y[train], sample_weight=weight[train])
    result["size_linear_prediction"] = linear.predict(size_x[test])
    metadata = {"split": {"train_n": len(train), "test_n": len(test), "public_holdout": int(sum(frame.source.iloc[test].eq("public"))), "arrow_holdout": int(sum(frame.source.iloc[test].eq("arrow"))), "train_heavy_range": [int(heavy[train].min()), int(heavy[train].max())], "test_heavy_range": [int(heavy[test].min()), int(heavy[test].max())], "above_train_max": int(sum(heavy[test] > heavy[train].max()))}, "size_linear_coefficients": linear.coef_.tolist(), "size_linear_intercept": float(linear.intercept_), "ridge_fixed_log_transforms": ["Ipc", "BertzCT", "Kappa1", "Kappa2", "Kappa3"], "ridge": {}}
    for name, x in [("structure", x_structure), ("full", x_full)]:
        values = []
        for seed in MODEL_SEEDS:
            model = endpoint_model(seed)
            model.fit(x[train], y[train], extratreesregressor__sample_weight=weight[train])
            values.append(model.predict(x[test]))
        result["tree_" + name + "_prediction"] = np.mean(values, axis=0)
        print("tree", name, flush=True)
        ridge_x = ridge_structure if name == "structure" else ridge_full
        pred, alpha, cv = ridge_fit_predict(ridge_x, y, weight, train, test)
        result["ridge_" + name + "_prediction"] = pred
        metadata["ridge"][name] = {"chosen_alpha": alpha, "training_only_cv_mae": cv}
        print("ridge", name, alpha, flush=True)
    out = a.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    path = out / "size_controls_rows.csv"
    result.to_csv(path, index=False, float_format="%.12g")
    metadata["rows_sha256"] = sha(path)
    metadata["source_commit"] = "055a5f104dfe692d1c6194dc4c869f2db70ac0f2"
    metadata["caveat"] = "Exploratory size split of labels available during prior model development"
    (out / "size_controls_manifest.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(json.dumps(metadata["split"], indent=2))


if __name__ == "__main__":
    main()
