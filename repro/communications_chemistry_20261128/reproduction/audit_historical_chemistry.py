#!/usr/bin/env python3
"""Structure-checked retrospective chemistry and source-study sensitivity."""

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase

ACID = Chem.MolFromSmarts("[CX3](=O)[OX2H1]")
SULFONIC = Chem.MolFromSmarts("[SX4](=O)(=O)[OX2H1]")
SULFONAMIDE = Chem.MolFromSmarts("[SX4](=O)(=O)[NX3;H1,H2]")
HAZL = "10.1016/J.HAZL.2022.100070"
PFBHA = "10.1021/JE025545I"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def stats(rows):
    if not rows:
        return {"n": 0}
    a = np.array([float(r["structure_only_absolute_error"]) for r in rows])
    b = np.array([float(r["solvai_absolute_error"]) for r in rows])
    return {"n": len(rows), "structure_mae": float(a.mean()), "solvai_mae": float(b.mean()), "paired_full_minus_structure": float((b-a).mean()), "improved": int(sum(b<a))}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    with a.input.open(newline="") as f:
        records = [r for r in csv.DictReader(f) if r["endpoint_disjoint_eligible"] == "True"]
    assert len(records) == 220
    for r in records:
        mol = Chem.MolFromSmiles(r["smiles"])
        assert mol is not None
        r["fluorine_atoms"] = sum(atom.GetAtomicNum() == 9 for atom in mol.GetAtoms())
        r["carboxylic_acid"] = bool(mol.HasSubstructMatch(ACID))
        r["sulfonic_acid"] = bool(mol.HasSubstructMatch(SULFONIC))
        r["sulfonamide_nh"] = bool(mol.HasSubstructMatch(SULFONAMIDE))
        r["speciation_alert"] = bool(r["carboxylic_acid"] or r["sulfonic_acid"] or r["sulfonamide_nh"])
        doi = r["source_dois"]
        r["study_group"] = doi or "unresolved_source"
        r["chemical_series"] = "PFAS_headspace_2022" if HAZL in doi else ("PFBHA_derivatives_2002" if PFBHA in doi else "other")
        r["is_perfluoroalkyl_named"] = "perfluoro" in r["name"].lower() and r["chemical_series"] != "PFBHA_derivatives_2002"
        s = float(r["maximum_endpoint_training_morgan_tanimoto"])
        r["similarity_bin"] = "<0.30" if s < .3 else ("0.30-0.50" if s < .5 else ("0.50-0.70" if s < .7 else ">=0.70"))
    difficult = [r for r in records if r["similarity_bin"] == "<0.30"]
    assert len(difficult) == 35
    strict = [r for r in difficult if r["strict_response_source_disjoint"] == "True"]
    assert len(strict) == 24
    report = {"input_sha256": sha(a.input), "rdkit_version": rdBase.rdkitVersion, "all_220": stats(records), "similarity_bins": {key: stats([r for r in records if r["similarity_bin"] == key]) for key in ["<0.30", "0.30-0.50", "0.50-0.70", ">=0.70"]}, "difficult_35": stats(difficult), "difficult_strict_24": stats(strict), "difficult_35_fluorine": stats([r for r in difficult if int(r["fluorine_atoms"]) > 0]), "difficult_35_nonfluorine": stats([r for r in difficult if int(r["fluorine_atoms"]) == 0]), "difficult_35_by_chemical_series": {k:stats([r for r in difficult if r["chemical_series"]==k]) for k in ["PFAS_headspace_2022", "PFBHA_derivatives_2002", "other"]}, "difficult_35_speciation_alert": {"alert": stats([r for r in difficult if r["speciation_alert"]]), "unflagged": stats([r for r in difficult if not r["speciation_alert"]])}}
    groups = sorted({r["study_group"] for r in difficult})
    report["difficult_35_study_counts"] = dict(Counter(r["study_group"] for r in difficult))
    report["difficult_35_leave_one_study_out"] = {g: stats([r for r in difficult if r["study_group"] != g]) for g in groups}
    d = {g: np.array([float(r["solvai_absolute_error"])-float(r["structure_only_absolute_error"]) for r in difficult if r["study_group"]==g]) for g in groups}
    rng = np.random.default_rng(20261128)
    draw = np.empty(100_000)
    for i in range(len(draw)):
        draw[i] = np.concatenate([d[groups[j]] for j in rng.integers(0,len(groups),len(groups))]).mean()
    report["difficult_35_study_bootstrap_95_ci"] = np.quantile(draw,[.025,.975]).tolist()
    a.out.mkdir(parents=True,exist_ok=True)
    csvpath = a.out / "historical_220_chemistry_rows.csv"
    with csvpath.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
    report["row_output_sha256"] = sha(csvpath)
    (a.out / "historical_chemistry_metrics.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps({k:v for k,v in report.items() if k.startswith("difficult")},indent=2))


if __name__ == "__main__":main()
