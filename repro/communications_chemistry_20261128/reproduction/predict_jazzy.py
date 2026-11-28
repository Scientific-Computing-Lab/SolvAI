#!/usr/bin/env python3
"""Run the pinned published Jazzy implementation on locked structures without labels."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

from jazzy.api import molecular_vector_from_smiles


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--candidates", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    # Values are the published source repository's tests/test_api.py reference values.
    for smiles, expected in [("CC", 4.5996), ("C(Cl)#C", -4.5717)]:
        observed = molecular_vector_from_smiles(smiles, "MMFF94")["dgtot"]
        if not math.isclose(observed, expected, abs_tol=1e-4):
            raise AssertionError((smiles, observed, expected))
    with args.candidates.open(newline="") as handle:
        candidates = list(csv.DictReader(handle))
    records = []
    for row in candidates:
        result = {"flexisol_row": int(row["flexisol_row"]), "name": row["name"], "smiles": row["smiles"]}
        try:
            value = float(molecular_vector_from_smiles(row["smiles"], "MMFF94")["dgtot"])
            result.update({"status": "ok", "jazzy_kj_mol": value, "jazzy_kcal_mol": value / 4.184})
        except Exception as exc:
            result.update({"status": "error", "error_type": type(exc).__name__, "error": str(exc)[:250]})
        records.append(result)
    path = out / "jazzy_predictions_no_labels.csv"
    fields = ["flexisol_row", "name", "smiles", "status", "jazzy_kj_mol", "jazzy_kcal_mol", "error_type", "error"]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)
    manifest = {
        "jazzy_source_commit": "f088fc0d7a96e101632965ba16245ab304d863e4",
        "protocol_commit": "3669eb0",
        "author_example_check": "PASS",
        "input_sha256": sha(args.candidates),
        "output_sha256": sha(path),
        "n": len(records),
        "success": sum(r["status"] == "ok" for r in records),
        "unit_conversion": "kJ/mol divided by 4.184 = kcal/mol",
    }
    (out / "jazzy_prediction_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
