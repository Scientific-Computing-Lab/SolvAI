#!/usr/bin/env python3
"""Score frozen test sets for repeated nested label subsets."""

import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

PFAS={137,139,141,142,143,144,145,150,152}
HENRY={288,374,393,462}


def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def read(path):
    with Path(path).open(newline="") as f:return list(csv.DictReader(f))


def main():
    p=argparse.ArgumentParser()
    for arg in ["predictions","manifest","historical","direct","out"]:p.add_argument("--"+arg,type=Path,required=True)
    a=p.parse_args();manifest=json.loads(a.manifest.read_text());assert manifest["output_sha256"]==sha(a.predictions)
    history={"EXTERNAL:"+r["candidate_id"]:float(r.get("experimental_dg_kcal_mol",r.get("y_true"))) for r in read(a.historical) if r.get("endpoint_disjoint_eligible","True")=="True"}
    assert len(history)==220
    direct={"FLEXISOL:"+r["flexisol_row"]:float(r["experimental_kcal_mol"]) for r in read(a.direct)}
    cohorts={"historical_external_220":set(history),"new_direct_pfas_9":{"FLEXISOL:"+str(i) for i in PFAS},"new_direct_henry_4":{"FLEXISOL:"+str(i) for i in HENRY}}
    truth=history|direct
    predictions=defaultdict(dict)
    for r in read(a.predictions):
        key=(int(r["repeat"]),int(r["training_n"]),r["condition"])
        predictions[key][r["candidate_id"]]=float(r["prediction"])
    rows=[]
    for (repeat,size,condition),values in sorted(predictions.items()):
        for cohort,ids in cohorts.items():
            errors=[abs(values[i]-truth[i]) for i in sorted(ids)]
            rows.append({"repeat":repeat,"training_n":size,"condition":condition,"cohort":cohort,"n":len(ids),"mae":float(np.mean(errors))})
    summary={"prediction_sha256":sha(a.predictions),"historical_label_sha256":sha(a.historical),"direct_label_sha256":sha(a.direct),"by_cohort":{}}
    for cohort in cohorts:
        summary["by_cohort"][cohort]={}
        for size in sorted({r["training_n"] for r in rows}):
            sr=[r for r in rows if r["cohort"]==cohort and r["training_n"]==size]
            full={r["repeat"]:r["mae"] for r in sr if r["condition"]=="full"}
            struct={r["repeat"]:r["mae"] for r in sr if r["condition"]=="structure"}
            assert full.keys()==struct.keys()
            deltas=np.array([full[i]-struct[i] for i in sorted(full)])
            summary["by_cohort"][cohort][str(size)]={"repeats":len(full),"full_mae_mean":float(np.mean(list(full.values()))),"full_mae_sd":float(np.std(list(full.values()),ddof=1)) if len(full)>1 else None,"structure_mae_mean":float(np.mean(list(struct.values()))),"structure_mae_sd":float(np.std(list(struct.values()),ddof=1)) if len(full)>1 else None,"paired_difference_mean":float(deltas.mean()),"paired_difference_sd":float(deltas.std(ddof=1)) if len(full)>1 else None,"repeat_values":deltas.tolist()}
    a.out.mkdir(parents=True,exist_ok=True)
    with (a.out/"learning_curve_repeat_metrics.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (a.out/"learning_curve_summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary["by_cohort"],indent=2))


if __name__=="__main__":main()
