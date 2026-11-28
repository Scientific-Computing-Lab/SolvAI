#!/usr/bin/env python3
"""Independent metrics and molecule-paired intervals for the size diagnostic."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

MODELS=["size_linear","tree_structure","tree_full","ridge_structure","ridge_full"]
PAIRS=[("tree_full","tree_structure"),("ridge_full","ridge_structure"),("ridge_full","tree_full"),("ridge_structure","tree_structure")]


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser();p.add_argument("--rows",type=Path,required=True);p.add_argument("--manifest",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    assert json.loads(a.manifest.read_text())["rows_sha256"]==sha(a.rows)
    with a.rows.open(newline="") as f:rows=list(csv.DictReader(f))
    report={"rows_sha256":sha(a.rows),"bootstrap_seed":20261128,"bootstrap_draws":100000,"strata":{}}
    for cohort,selected in [("all",rows),("above_training_max_17_heavy_atoms",[r for r in rows if int(r["heavy_atoms"])>17]),("within_training_size_range",[r for r in rows if int(r["heavy_atoms"])<=17]),("public",[r for r in rows if r["source"]=="public"]), ("arrow",[r for r in rows if r["source"]=="arrow"])]:
        y=np.array([float(r["delta_g_exp"]) for r in selected]);pred={m:np.array([float(r[m+"_prediction"]) for r in selected]) for m in MODELS}
        ab={m:np.abs(pred[m]-y) for m in MODELS}
        met={m:{"n":len(y),"mae":float(ab[m].mean()),"median_absolute_error":float(np.median(ab[m])),"rmse":float(np.sqrt(np.mean((pred[m]-y)**2)))} for m in MODELS}
        pairs={};rng=np.random.default_rng(20261128)
        for cand,base in PAIRS:
            d=ab[cand]-ab[base];idx=rng.integers(0,len(y),size=(100000,len(y)));ci=np.quantile(d[idx].mean(1),[.025,.975]).tolist()
            pairs[cand+"_minus_"+base]={"mean":float(d.mean()),"ci95":ci,"improved":int(sum(d<0))}
        report["strata"][cohort]={"absolute":met,"paired":pairs}
    a.out.write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report["strata"]["all"],indent=2))


if __name__=="__main__":main()
