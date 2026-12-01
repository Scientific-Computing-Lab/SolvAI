#!/usr/bin/env python3
"""Recompute headline MAEs directly from delivered supplementary CSV files."""
import argparse,csv,json,statistics
from pathlib import Path

def rows(path):
 with path.open(newline='') as f:return list(csv.DictReader(f))
def mae(rs,y,p):return statistics.fmean(abs(float(r[p])-float(r[y])) for r in rs)
def pair(rs,y,a,b):return statistics.fmean(abs(float(r[b])-float(r[y]))-abs(float(r[a])-float(r[y])) for r in rs)
def expect(x,y,tol=0.002):
 if abs(x-y)>tol:raise AssertionError((x,y))
ap=argparse.ArgumentParser();ap.add_argument('--upload',type=Path,required=True);a=ap.parse_args();u=a.upload/'supplementary_data'
new=rows(u/'Supplementary_Data_1_new_water_measurements.csv');arrow=rows(u/'Supplementary_Data_2_ARROW_85.csv');historical=rows(u/'Supplementary_Data_3_historical_external_220.csv');size=rows(u/'Supplementary_Data_4_size_controls_205.csv')
assert (len(new),len(arrow),len(historical),len(size))==(13,85,220,205)
pfas=[r for r in new if r['cohort']=='primary_direct_pfas_pure_water'];henry=[r for r in new if r['cohort']=='secondary_direct_henry'];strict=[r for r in historical if r['strict_response_source_disjoint']=='True'];difficult=[r for r in historical if float(r['maximum_endpoint_training_morgan_tanimoto'])<.30]
assert (len(pfas),len(henry),len(strict),len(difficult))==(9,4,97,35)
out={'ARROW85':{'n':85,'structure':mae(arrow,'y_true','A_structure_only'),'full':mae(arrow,'y_true','F_full_solvai'),'pimd8':mae(arrow,'y_true','delta_g_pimd8')},'historical220':{'n':220,'structure':mae(historical,'y_true','structure_only_prediction'),'full':mae(historical,'y_true','solvai_prediction')},'strict97':{'n':97,'structure':mae(strict,'y_true','structure_only_prediction'),'full':mae(strict,'y_true','solvai_prediction')},'difficult35':{'n':35,'structure':mae(difficult,'y_true','structure_only_prediction'),'full':mae(difficult,'y_true','solvai_prediction')},'newPFAS9':{'n':9,'structure':mae(pfas,'experimental_kcal_mol','structure_only_prediction'),'full':mae(pfas,'experimental_kcal_mol','solvai_prediction'),'computed_ten':mae(pfas,'experimental_kcal_mol','computed_ten_prediction'),'combisolv_only':mae(pfas,'experimental_kcal_mol','combisolv_only_prediction'),'jazzy':mae(pfas,'experimental_kcal_mol','jazzy_prediction'),'full_minus_structure':pair(pfas,'experimental_kcal_mol','structure_only_prediction','solvai_prediction')},'henry4':{'n':4,'structure':mae(henry,'experimental_kcal_mol','structure_only_prediction'),'full':mae(henry,'experimental_kcal_mol','solvai_prediction'),'jazzy':mae(henry,'experimental_kcal_mol','jazzy_prediction')},'size205':{'n':205,'tree_structure':mae(size,'delta_g_exp','tree_structure_prediction'),'tree_full':mae(size,'delta_g_exp','tree_full_prediction'),'ridge_structure':mae(size,'delta_g_exp','ridge_structure_prediction'),'ridge_full':mae(size,'delta_g_exp','ridge_full_prediction')}}
for name,vals in [('ARROW85',[.303,.202,.205]),('historical220',[1.532,1.153]),('strict97',[2.138,1.536]),('difficult35',[4.027,2.501]),('newPFAS9',[3.300,1.436,1.163,1.185,6.495,-1.865]),('henry4',[.875,.807,.581]),('size205',[2.246,1.772,1.637,1.506])]:
 keys=[k for k in out[name] if k!='n'];assert len(keys)==len(vals)
 for k,v in zip(keys,vals):expect(out[name][k],v)
print(json.dumps(out,indent=2))
