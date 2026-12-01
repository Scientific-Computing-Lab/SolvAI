#!/usr/bin/env python3
"""Build a panel-level ledger from delivered CSVs and frozen metric JSONs."""
import csv,hashlib,json
from pathlib import Path
R=Path(__file__).resolve().parents[1]
L=R/'reproduction/results'; U=R/'upload'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def csvrows(p):
 with p.open() as f:return list(csv.DictReader(f))
panels=[]
def add(fig,panel,file,status,selector,claim,metric,method):
 p=U/file;rows=csvrows(p)
 panels.append({'figure':fig,'panel':panel,'selector':selector,'source_data':str(file),'source_sha256':sha(p),'rows':len(rows),'status':status,'claim':claim,'metric':metric,'recompute':method})
add(1,'a',Path('supplementary_data/Supplementary_Data_1_new_water_measurements.csv'),'new evaluation of published measurement; validated molecular graph','FlexiSol row 137, 3:3 fluorotelomer alcohol','experimental gas-to-water free energy -2.96 kcal/mol at 298.15 K','measured value; equal 1 M standard concentrations','reproduction/assets/3-3-ftoh_rdkit_2d.json')
panels.append({'figure':1,'panel':'b','selector':'six frozen source surrogates','status':'method schematic','claim':'15 predicted solvent descriptors and 2265 structural features enter the hydration learner','metric':'no statistical metric','recompute':'reproduction/make_publication_figures.py','asset_sha256':sha(R/'reproduction/assets/3-3-ftoh_rdkit_2d.json')})
add(1,'c',Path('source_data/Source_Data_Figure_1c.csv'),'locked cohort with postreview input correction; source refits secondary controls','primary pure-water PFAS n=9','structure 3.300; full 1.436; computed ten 1.163; CombiSolv only 1.185 kcal/mol','MAE kcal/mol on full common support','reproduction/score_locked_flexisol.py; reproduction/score_controls.py')
add(3,'a',Path('source_data/Source_Data_Figure_3a.csv'),'frozen historical predictions; arithmetic independently reproduced','ARROW-85; External-220; nested Strict-97','structure/full MAE 0.303/0.202; 1.532/1.153; 2.138/1.536 kcal/mol','mean absolute error on matched molecules','reproduction/recompute_submission.py')
add(3,'b',Path('source_data/Source_Data_Figure_3b.csv'),'retrospective on previously examined external set','maximum Morgan similarity <0.30, n=35','28 of 35 improved; improvement concentrated in two source series','full minus structure absolute error; negative favors full','reproduction/audit_historical_chemistry.py')
add(3,'c',Path('source_data/Source_Data_Figure_3c.csv'),'illustrative molecular examples from deposited experimental records','alphabetically first name in each of three source groups','actual structures; selection is independent of errors','no statistical metric','reproduction/create_molecular_assets.py')
add(2,'a',Path('source_data/Source_Data_Figure_2a.csv'),'eligibility committed before error inspection','FlexiSol screen','297 water; 290 neutral graph; 134 unexposed; 15 PFAS source; 9 pure-water primary; 4 Henry secondary','sequential record counts','eligibility ledger and protocol')
add(2,'b',Path('source_data/Source_Data_Figure_2b.csv'),'locked cohort with postreview input correction','primary pure-water PFAS n=9','8 of 9 full-model absolute errors lower than structure','individual absolute error kcal/mol','reproduction/score_locked_flexisol.py')
add(2,'c,d',Path('source_data/Source_Data_Figure_2cd.csv'),'locked cohort with postreview input correction; source refits secondary controls','PFAS9; Henry4','PFAS full1.436, structure3.300, computed1.163, Combi-only1.185, Jazzy6.495, COSMOtherm0.584; Henry full0.807, structure0.875, Jazzy0.581','MAE kcal/mol on full common support','reproduction/score_locked_flexisol.py; reproduction/score_controls.py')
add(5,'b',Path('source_data/Source_Data_Figure_5b.csv'),'retrospective reused size holdout','1160/205 split, 188 above 17 heavy atoms','all205 tree structure/full2.246/1.772; ridge structure/full1.637/1.506','MAE kcal/mol','reproduction/score_size_controls.py')
add(4,'a,b',Path('source_data/Source_Data_Figure_4ab.csv'),'postreview diagnostic; PFAS fixed locked labels','external220 and PFAS9, five nested subsets','full descriptor contrast persists at 64 and 1024 labels','mean MAE and between-subset SD, 5 repeats','reproduction/score_learning_curve.py')
add(4,'c,d',Path('source_data/Source_Data_Figure_4cd.csv'),'paired repeated-training diagnostic','five nested subsets at four sizes; one all-label fit','all paired repeat contrasts favor full','full minus structure MAE kcal/mol','reproduction/score_learning_curve.py')
add(5,'a,c',Path('source_data/Source_Data_Figure_5ac.csv'),'retrospective reused size holdout','205 test molecules','188 exceed training maximum; ridge improves 103 of 205 individual errors','heavy-atom count and ridge minus tree absolute error','reproduction/score_size_controls.py')
assert len(csvrows(U/'supplementary_data/Supplementary_Data_1_new_water_measurements.csv'))==13
add('S1','a,b',Path('source_data/Source_Data_Supplementary_Figure_1.csv'),'descriptive decomposition of the locked new-cohort comparisons','13 molecules, 12 fixed-order models','all 156 individual errors retain the same measured labels and full-precision predictions','absolute error kcal/mol; common 0 to 13 display scale','reproduction/make_supplementary_figures.py')
add('S2','a',Path('source_data/Source_Data_Supplementary_Figure_2a.csv'),'retrospective historical cohort','all 220 historical molecules','chemical similarity and source series describe the distribution of paired errors','full minus structure absolute error kcal/mol','reproduction/make_supplementary_figures.py')
add('S2','b',Path('source_data/Source_Data_Supplementary_Figure_2b.csv'),'descriptive non-independent similarity strata','fixed bins with n=35,103,74,8','paired structure/full errors are highest in the lowest-similarity bin','MAE kcal/mol','reproduction/make_supplementary_figures.py')
add('S2','c',Path('source_data/Source_Data_Supplementary_Figure_2c.csv'),'overlapping retrospective sensitivity subsets','n=35,28,22,23','paired average remains negative after each specified exclusion','mean paired absolute-error difference kcal/mol; no interval drawn','reproduction/make_supplementary_figures.py')
assert len(csvrows(U/'source_data/Source_Data_Figure_3b.csv'))==35
assert len(csvrows(U/'supplementary_data/Supplementary_Data_4_size_controls_205.csv'))==205
add('S3','all',Path('source_data/Source_Data_Supplementary_Figure_3.csv'),'retrospective published-comparator extension','same primary PFAS9; HenryWin group coverage7','COSMOtherm is more accurate on the same molecules; retain NA and matched coverage','absolute error kcal/mol','reproduction/integrate_corrected_inputs.py')
out={'created':'2026-12-01','sign':'full minus control in absolute error, negative favors full','panel_claims':panels,'metric_sources':{
 'frozen':{'path':'reproduction/results/frozen-claim-ledger.json','sha256':sha(L/'frozen-claim-ledger.json')},
 'direct':{'path':'reproduction/results/locked_external_results/direct_experimental_metrics.json','sha256':sha(L/'locked_external_results/direct_experimental_metrics.json')},
 'controls':{'path':'reproduction/results/locked_external_results/matched_control_metrics.json','sha256':sha(L/'locked_external_results/matched_control_metrics.json')},
 'size':{'path':'reproduction/results/size_controls_metrics.json','sha256':sha(L/'size_controls_metrics.json')},
 'learning':{'path':'reproduction/results/learning_curve/learning_curve_summary.json','sha256':sha(L/'learning_curve/learning_curve_summary.json')}}}
p=R/'reproduction/submission_claim_ledger.json';p.write_text(json.dumps(out,indent=2)+'\n');print(p,len(panels),'panels')
