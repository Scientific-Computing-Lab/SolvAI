#!/usr/bin/env python3
"""Join locked, hashed predictions to directly traced experimental measurements."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np

PRIMARY = {137: "fluorotelomer_alcohol", 139: "fluorotelomer_ester", 141: "fluorotelomer_alcohol", 142: "fluorotelomer_alcohol", 143: "fluorotelomer_iodide", 144: "fluorotelomer_iodide", 145: "fluorotelomer_ester", 150: "tertiary_sulfonamide", 152: "tertiary_sulfonamide"}
SECONDARY = {288: "sesquiterpene", 374: "sesquiterpene", 393: "sesquiterpene", 462: "organochlorine"}
RNG_SEED = 20261128
DRAWS = 100_000


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def records(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def metrics(rows, model):
    truth = np.array([float(r["experimental_kcal_mol"]) for r in rows])
    pred = np.array([float(r[model]) for r in rows])
    ae = np.abs(pred - truth)
    return {"n": len(rows), "mae": float(ae.mean()), "median_absolute_error": float(np.median(ae)), "rmse": float(np.sqrt(np.mean((pred - truth) ** 2)))}


def paired(rows, a, b):
    truth = np.array([float(r["experimental_kcal_mol"]) for r in rows])
    x = np.abs(np.array([float(r[a]) for r in rows]) - truth)
    y = np.abs(np.array([float(r[b]) for r in rows]) - truth)
    d = y - x
    rng = np.random.default_rng(RNG_SEED)
    means = np.empty(DRAWS)
    for i in range(DRAWS):
        means[i] = d[rng.integers(0, len(d), size=len(d))].mean()
    groups = sorted({r["family"] for r in rows})
    group_interval = None
    if len(groups) > 1:
        family_arrays = [np.array([d[i] for i, r in enumerate(rows) if r["family"] == g]) for g in groups]
        group_means = np.empty(DRAWS)
        for i in range(DRAWS):
            sampled = [family_arrays[j] for j in rng.integers(0, len(groups), size=len(groups))]
            group_means[i] = np.concatenate(sampled).mean()
        group_interval = list(np.quantile(group_means, [0.025, 0.975]))
    loo = {g: float(np.mean([d[i] for i, r in enumerate(rows) if r["family"] != g])) for g in groups}
    return {"n": len(rows), "difference_mean": float(d.mean()), "bootstrap_95_ci": list(np.quantile(means, [0.025, 0.975])), "family_bootstrap_95_ci": group_interval, "families": groups, "leave_one_family_out": loo, "improved_count": int(sum(d < 0)), "worsened_count": int(sum(d > 0)), "tied_count": int(sum(d == 0))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--flexisol", required=True, type=Path)
    ap.add_argument("--solvai", required=True, type=Path)
    ap.add_argument("--solvai-manifest", required=True, type=Path)
    ap.add_argument("--jazzy", required=True, type=Path)
    ap.add_argument("--jazzy-manifest", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    for tag in ["solvai", "jazzy"]:
        manifest = json.loads(getattr(args, tag + "_manifest").read_text())
        assert manifest["output_sha256"] == sha(getattr(args, tag))
    raw = records(args.flexisol)
    labels = {i: r for i, r in enumerate(raw, start=1)}
    solvai = {int(r["flexisol_row"]): r for r in records(args.solvai)}
    jazzy = {int(r["flexisol_row"]): r for r in records(args.jazzy)}
    selected = PRIMARY | SECONDARY
    output = []
    for row_id, family in selected.items():
        label = labels[row_id]
        sm = solvai[row_id]
        jz = jazzy[row_id]
        assert label["SMILES"] == sm["smiles"] == jz["smiles"]
        assert jz["status"] == "ok"
        cohort = "primary_direct_pfas_pure_water" if row_id in PRIMARY else "secondary_direct_henry"
        truth = float(label["Value (\\kcalpmole)"])
        r = {"flexisol_row": row_id, "name": label["FlexiSol Name"], "smiles": label["SMILES"], "primary_reference": label["Ref."].strip(), "cohort": cohort, "family": family, "experimental_kcal_mol": truth, "structure_only_prediction": float(sm["structure_only_prediction"]), "solvai_prediction": float(sm["solvai_prediction"]), "jazzy_prediction": float(jz["jazzy_kcal_mol"])}
        for model in ["structure_only", "solvai", "jazzy"]:
            r[model + "_absolute_error"] = abs(r[model + "_prediction"] - truth)
        r["paired_solvai_minus_structure_abs_error"] = r["solvai_absolute_error"] - r["structure_only_absolute_error"]
        output.append(r)
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    path = out / "direct_experimental_matched_rows.csv"
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(output[0]))
        writer.writeheader()
        writer.writerows(output)
    report = {"protocol_commits": ["500684e", "3669eb0", "cf3bcda"], "source_sha256": sha(args.flexisol), "solvai_prediction_sha256": sha(args.solvai), "jazzy_prediction_sha256": sha(args.jazzy), "rows_sha256": sha(path), "bootstrap_seed": RNG_SEED, "bootstrap_draws": DRAWS, "cohorts": {}}
    for name in ["primary_direct_pfas_pure_water", "secondary_direct_henry", "exploratory_pooled"]:
        rows = output if name == "exploratory_pooled" else [r for r in output if r["cohort"] == name]
        report["cohorts"][name] = {"coverage": {"structure_only": len(rows), "solvai": len(rows), "jazzy": len(rows)}, "absolute": {model: metrics(rows, model + "_prediction") for model in ["structure_only", "solvai", "jazzy"]}, "solvai_vs_structure": paired(rows, "structure_only_prediction", "solvai_prediction"), "jazzy_vs_structure": paired(rows, "structure_only_prediction", "jazzy_prediction")}
    (out / "direct_experimental_metrics.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report["cohorts"], indent=2))


if __name__ == "__main__":
    main()
