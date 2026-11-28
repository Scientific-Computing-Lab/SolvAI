#!/usr/bin/env python3
"""Score predeclared matched controls on the locked direct-measurement rows."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

PRIMARY = {137, 139, 141, 142, 143, 144, 145, 150, 152}
SECONDARY = {288, 374, 393, 462}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--rows", type=Path, required=True)
    p.add_argument("--controls", type=Path, required=True)
    p.add_argument("--manifest", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    manifest = json.loads(a.manifest.read_text())
    assert manifest["output_sha256"] == sha(a.controls)
    truth = {int(r["flexisol_row"]): r for r in read(a.rows)}
    controls = {int(r["flexisol_row"]): r for r in read(a.controls)}
    conditions = [c for c in next(iter(controls.values())) if c.endswith("_prediction")]
    report = {"rows_sha256": sha(a.rows), "controls_sha256": sha(a.controls), "cohorts": {}}
    for cohort, ids in [("primary_direct_pfas_pure_water", PRIMARY), ("secondary_direct_henry", SECONDARY), ("exploratory_pooled", PRIMARY | SECONDARY)]:
        by_model = {}
        y = np.array([float(truth[i]["experimental_kcal_mol"]) for i in sorted(ids)])
        baseline = np.array([float(truth[i]["structure_only_prediction"]) for i in sorted(ids)])
        base_err = np.abs(baseline - y)
        for c in conditions:
            pred = np.array([float(controls[i][c]) for i in sorted(ids)])
            difference = np.abs(pred-y)-base_err
            by_model[c] = {"n":len(ids), "mae":float(np.abs(pred-y).mean()), "median_absolute_error":float(np.median(np.abs(pred-y))), "mean_paired_difference_vs_structure":float(difference.mean()), "improved_count":int(sum(difference<0))}
        report["cohorts"][cohort] = by_model
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report["cohorts"], indent=2))


if __name__ == "__main__":
    main()
