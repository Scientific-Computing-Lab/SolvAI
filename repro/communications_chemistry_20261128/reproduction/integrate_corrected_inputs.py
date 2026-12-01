#!/usr/bin/env python3
"""Join fixed-model input corrections and published Endo comparators; no fitting."""
import argparse,csv,hashlib,json,math
from pathlib import Path
import numpy as np
from score_locked_flexisol import metrics,paired


def read(p):
    with Path(p).open(newline='') as f:return list(csv.DictReader(f))
def write(p,rows):
    p.parent.mkdir(parents=True,exist_ok=True)
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser()
    for n in ['original','original-predictions','run','endo','identity','out']:
        ap.add_argument('--'+n,type=Path,required=True)
    a=ap.parse_args();out=a.out;out.mkdir(parents=True,exist_ok=True)
    run=a.run;original=a.original_predictions
    validation={}
    for sub,name in [('predictions','locked_predictions_no_labels.csv'),('control_predictions','matched_controls_no_labels.csv')]:
        new=read(run/sub/name);old=read(original/name)
        assert [r['flexisol_row'] for r in new]==[r['flexisol_row'] for r in old]
        cols=[c for c in new[0] if c.endswith('_prediction') or c.startswith('response__')]
        diffs=[abs(float(n[c])-float(o[c])) for n,o in zip(new,old) for c in cols if int(n['flexisol_row']) not in [139,145]]
        assert max(diffs)<1e-5,(name,max(diffs))
        endpoint_diffs=[abs(float(n[c])-float(o[c])) for n,o in zip(new,old) for c in cols if c.endswith('_prediction') and int(n['flexisol_row']) not in [139,145]]
        assert max(endpoint_diffs)<1e-7,(name,max(endpoint_diffs))
        validation[name]={'unchanged_candidates':132,'max_abs_difference':max(diffs),'numeric_columns':len(cols),'endpoint_max_abs_difference':max(endpoint_diffs),'response_tolerance':1e-5,'endpoint_tolerance':1e-7}
    predictions={int(r['flexisol_row']):r for r in read(run/'predictions/locked_predictions_no_labels.csv')}
    controls={int(r['flexisol_row']):r for r in read(run/'control_predictions/matched_controls_no_labels.csv')}
    jazzy={int(r['flexisol_row']):r for r in read(run/'jazzy_predictions/jazzy_predictions_no_labels.csv')}
    identities={int(r['flexisol_row']):r for r in read(a.identity)}
    src={r['source_name']:r for r in read(a.endo)}
    rows=read(a.original);before={int(r['flexisol_row']):dict(r) for r in rows}
    for r in rows:
        i=int(r['flexisol_row']);p,c,j=predictions[i],controls[i],jazzy[i];ident=identities[i]
        assert p['smiles']==ident['published_smiles']==j['smiles'] and j['status']=='ok'
        r['smiles']=p['smiles'];r['published_name']=ident['published_name']
        r['structure_source']='Endo 2023 SI Table S2' if i<200 else r['original_measurement_doi']
        r['input_corrected_20261201']=i in [139,145]
        r['original_flexisol_smiles']=ident['old_smiles']
        for col in ['structure_only_prediction','solvai_prediction']:r[col]=float(p[col])
        for col in c:
            if col.endswith('_prediction'):r[col]=float(c[col])
        r['jazzy_prediction']=float(j['jazzy_kcal_mol'])
        if i not in [139,145]:
            assert max(abs(float(r[k])-float(before[i][k])) for k in before[i] if k.endswith('_prediction'))<1e-7
    write(out/'Supplementary_Data_1_new_water_measurements.csv',rows)
    direct=[]
    for r in rows:
        d=dict(r)
        for m in ['structure_only','solvai','jazzy']:d[m+'_absolute_error']=abs(float(r[m+'_prediction'])-float(r['experimental_kcal_mol']))
        d['paired_solvai_minus_structure_abs_error']=d['solvai_absolute_error']-d['structure_only_absolute_error']
        direct.append(d)
    write(out/'direct_experimental_matched_rows.csv',direct)
    report={'status':'postreview_input_correction_unchanged_models','bootstrap_seed':20261128,'bootstrap_draws':100000,'cohorts':{}}
    ctrlreport={'cohorts':{}};contrasts={}
    cohorts=['primary_direct_pfas_pure_water','secondary_direct_henry','unchanged_primary_7']
    for cohort in cohorts:
        rr=[r for r in rows if (r['cohort']==cohort if cohort!='unchanged_primary_7' else r['cohort']=='primary_direct_pfas_pure_water' and int(r['flexisol_row']) not in [139,145])]
        report['cohorts'][cohort]={'absolute':{m:metrics(rr,m+'_prediction') for m in ['structure_only','solvai','jazzy']},'solvai_vs_structure':paired(rr,'structure_only_prediction','solvai_prediction')}
        ctrlreport['cohorts'][cohort]={c:metrics(rr,c) for c in rows[0] if c.endswith('_prediction')}
        if cohort=='primary_direct_pfas_pure_water':
            for c in ['computed_ten_prediction','combisolv_only_prediction','shuffled_full_block_prediction']:
                contrasts['full_minus_'+c]=paired(rr,c,'solvai_prediction')
    factor=1.98720426e-3*298.15*math.log(10);comp=[]
    cmpcols=[k for k in next(iter(src.values())) if k.endswith('_log10_kaw') and not k.startswith('experimental')]
    for r in rows[:9]:
        source=src[r['published_name']];ident=identities[int(r['flexisol_row'])]
        assert source['source_smiles']==ident['published_smiles']
        q={'flexisol_row':r['flexisol_row'],'published_name':r['published_name'],'smiles':r['smiles'],'experimental_kcal_mol':r['experimental_kcal_mol'],**source,'conversion_rt_ln10':factor}
        for col in cmpcols:q[col.replace('_log10_kaw','_prediction')]=float(source[col])*factor if source[col] else ''
        for col in ['structure_only_prediction','solvai_prediction','computed_ten_prediction','combisolv_only_prediction','jazzy_prediction']:q[col]=r[col]
        comp.append(q)
    write(out/'Supplementary_Data_6_Endo_matched_comparators.csv',comp)
    cmpmetrics={}
    for support,rr in [('primary_9',comp),('unchanged_primary_7',[r for r in comp if int(r['flexisol_row']) not in [139,145]])]:
        cmpmetrics[support]={c:metrics([r for r in rr if r[c]!=''],c) for c in comp[0] if c.endswith('_prediction')}
    # Distinct group-contribution support excludes two sulfonamides; compare every model on those same seven.
    rr=[r for r in comp if r['henrywin_group_prediction']!='']
    cmpmetrics['henrywin_group_common_7']={c:metrics(rr,c) for c in comp[0] if c.endswith('_prediction')}
    validation['unchanged_deposited_rows']={'n':11,'tolerance':1e-7}
    validation['input_hashes']={k:sha(v) for k,v in {'original_data':a.original,'endo_table':a.endo,'identity_audit':a.identity,'predictions':run/'predictions/locked_predictions_no_labels.csv','controls':run/'control_predictions/matched_controls_no_labels.csv','jazzy':run/'jazzy_predictions/jazzy_predictions_no_labels.csv'}.items()}
    for name,obj in [('direct_experimental_metrics',report),('matched_control_metrics',ctrlreport),('corrected_contrasts',contrasts),('endo_matched_metrics',cmpmetrics),('unchanged_prediction_verification',validation)]:
        (out/(name+'.json')).write_text(json.dumps(obj,indent=2)+'\n')
    print(json.dumps({'primary':report['cohorts'][cohorts[0]],'Endo':cmpmetrics['primary_9'],'unchanged':validation},indent=2))
if __name__=='__main__':main()
