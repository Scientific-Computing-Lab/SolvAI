#!/usr/bin/env python3
"""Repeated nested label subsets with frozen surrogates and fixed external tests."""

import argparse
import hashlib
import json
import sys
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

SIZES = [64, 256, 512, 1024, 1365]
REPEATS = [0, 1, 2, 3, 4]
TREE_SEED = 11


def sha(path):
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    p=argparse.ArgumentParser()
    for arg in ["repo","workspace","candidates","locked","out"]:
        p.add_argument("--"+arg,type=Path,required=True)
    a=p.parse_args()
    repo=a.repo.resolve();sys.path[:0]=[str(repo),str(repo/"scripts")]
    from confirmatory_common import endpoint_model,load_confirmatory_data
    from solv_ai.features import descriptor_frame
    overrides_root=repo/"results/confirmatory/teacher_refits"
    overrides={s:overrides_root/s/"teacher_predictions.parquet" for s in ["combisolv_qm","molsolv_smd","confsolv"]}
    d=load_confirmatory_data(a.workspace.resolve(),overrides)
    train_struct=np.vstack([d.public_structure,d.benchmark_structure])
    train_resp=np.vstack([d.public_responses["full"],d.benchmark_responses["full"]])
    y=np.concatenate([d.public.delta_g_exp.to_numpy(float),d.benchmark.delta_g_exp.to_numpy(float)])
    weight=np.concatenate([np.ones(len(d.public)),np.full(len(d.benchmark),3.0)])
    assert len(y)==1365
    ext=pd.read_csv(repo/"results/tier_a_external/qualification/tier_a_endpoint_disjoint.csv")
    ext_smiles=ext.smiles.astype(str).tolist()
    new=pd.read_csv(a.candidates);locked=pd.read_csv(a.locked)
    assert new.flexisol_row.equals(locked.flexisol_row)
    all_smiles=ext_smiles+new.smiles.astype(str).tolist()
    descriptors=descriptor_frame(all_smiles)
    head=joblib.load(repo/"models/final/head.joblib")
    columns=list(head["descriptor_columns"])
    test_struct=descriptors[columns].to_numpy(np.float32)
    existing=pd.read_parquet(repo/"results/tier_a_external/evaluation/tier_a_external_response_features.parquet")
    existing=existing.set_index("candidate_id").loc[ext.candidate_id,d.response_names].to_numpy(np.float32)
    new_resp=locked[["response__"+c for c in d.response_names]].to_numpy(np.float32)
    test_resp=np.vstack([existing,new_resp])
    assert test_struct.shape==(354,2265) and test_resp.shape==(354,15)
    ids=["EXTERNAL:"+str(v) for v in ext.candidate_id]+["FLEXISOL:"+str(v) for v in new.flexisol_row]
    out=a.out.resolve();out.mkdir(parents=True,exist_ok=True)
    records=[];subsets=[]
    for repeat in REPEATS:
        rng=np.random.default_rng(20261128+repeat)
        public_order=rng.permutation(1280);arrow_order=rng.permutation(85)+1280
        for size in SIZES:
            if size==1365 and repeat>0:continue
            n_arrow=85 if size==1365 else max(1,round(size*85/1365))
            n_public=size-n_arrow
            chosen=np.sort(np.concatenate([public_order[:n_public],arrow_order[:n_arrow]]))
            assert len(chosen)==size
            subsets.append({"repeat":repeat,"size":size,"public_n":n_public,"arrow_n":n_arrow,"ids_sha256":hashlib.sha256("\n".join([str(v) for v in chosen]).encode()).hexdigest()})
            for condition,train_x,test_x in [("structure",train_struct,test_struct),("full",np.column_stack([train_struct,train_resp]),np.column_stack([test_struct,test_resp]))]:
                model=endpoint_model(TREE_SEED)
                model.fit(train_x[chosen],y[chosen],extratreesregressor__sample_weight=weight[chosen])
                pred=model.predict(test_x)
                records.extend({"repeat":repeat,"training_n":size,"condition":condition,"candidate_id":id_,"prediction":float(v)} for id_,v in zip(ids,pred))
                print("done",repeat,size,condition,flush=True)
    path=out/"learning_curve_predictions_no_labels.csv"
    pd.DataFrame(records).to_csv(path,index=False,float_format="%.12g")
    (out/"learning_curve_subsets.json").write_text(json.dumps(subsets,indent=2)+"\n")
    manifest={"status":"postreview_diagnostic_not_new_confirmatory_test","training_sizes":SIZES,"repeats":REPEATS,"seed":TREE_SEED,"test_rows":{"historical_external":220,"locked_flexisol_candidates":134},"source_surrogates":"frozen OOF and external predictions","candidate_sha256":sha(a.candidates),"locked_sha256":sha(a.locked),"output_sha256":sha(path),"subsets_sha256":sha(out/"learning_curve_subsets.json")}
    (out/"learning_curve_manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    print(json.dumps(manifest,indent=2))


if __name__=="__main__":main()
