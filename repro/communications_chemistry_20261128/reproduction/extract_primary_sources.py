from pathlib import Path
import csv,json,re,math,hashlib,argparse
import fitz,openpyxl

p=argparse.ArgumentParser();p.add_argument('--sources',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--arrow-deposited',type=Path,required=True);args=p.parse_args();args.out.mkdir(parents=True,exist_ok=True)
doc=fitz.open(args.sources/'endo2023_si.pdf')
lines=[s.strip() for s in doc[13].get_text().splitlines() if s.strip()]
start=lines.index('3:1 FTOH');rows=[]
cols=['experimental_log10_kaw','cosmotherm_log10_kaw','henrywin_bond_log10_kaw','henrywin_group_log10_kaw','opera_direct_log10_kaw','opera_kow_koa_log10_kaw','lser_ifsqsar_log10_kaw']
for i in range(21):
    block=lines[start+i*8:start+(i+1)*8];assert len(block)==8
    rows.append(dict(source_name=block[0],**{k:None if v=='NA' else float(v) for k,v in zip(cols,block[1:])}))
sl=[s.strip() for s in doc[10].get_text().splitlines() if s.strip()]
start=sl.index('3:1 FTOH')
for i,row in enumerate(rows):
    name,smiles=sl[start+i*2:start+i*2+2];assert name==row['source_name']
    row['source_smiles']=smiles
    row['measurement_doi']='10.1021/acs.est.3c02545'
    row['supporting_information_doi']='10.1021/acs.est.3c02545.s001'
    row['structure_location']='Table S2, SI page S11'
    row['prediction_location']='Table S5, SI page S14'
with (args.out/'endo2023_tables_s2_s5.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
factor=1.98720426e-3*298.15*math.log(10)
metrics={}
for c in cols[1:]:
    errors=[r[c]-r[cols[0]] for r in rows if r[c] is not None]
    metrics[c]=dict(n=len(errors),rmse_log=math.sqrt(sum(e*e for e in errors)/len(errors)),mae_log=sum(abs(e) for e in errors)/len(errors))
assert round(metrics['cosmotherm_log10_kaw']['rmse_log'],2)==0.42
(args.out/'endo2023_extraction_check.json').write_text(json.dumps(dict(rt_ln10_kcal_mol=factor,published_s5_summary_recomputed=metrics),indent=2)+'\n')

sheet=openpyxl.load_workbook(args.sources/'arrow2022_data.xlsx',data_only=True)['Solvation_Data']
original=[]
for n,r in enumerate(sheet.values,1):
    if all(isinstance(r[i],(int,float)) for i in [1,2,3]) and isinstance(r[0],str):
        original.append(dict(source_excel_row=n,source_name=r[0],experimental=r[1],classical=r[2],pimd8=r[3]))
deposited=list(csv.DictReader((args.arrow_deposited).open()))
assert len(original)==len(deposited)==85
matched=[]
for r in deposited:
    candidates=[s for s in original if max(abs(float(r[k])-s[l]) for k,l in [('y_true','experimental'),('delta_g_classical_arrow','classical'),('delta_g_pimd8','pimd8')])<1e-8]
    assert len(candidates)==1,(r,candidates)
    matched.append(dict(molecule_id=r['molecule_id'],**candidates[0]))
with (args.out/'arrow_published_values_crosswalk.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=matched[0]);w.writeheader();w.writerows(matched)
out=dict(n=85,all_experiment_classical_pimd8_triples_match=True,pimd8_mae=sum(abs(r['pimd8']-r['experimental']) for r in original)/85,classical_mae=sum(abs(r['classical']-r['experimental']) for r in original)/85,source='Supplementary Data 1a, Pereyaslavets et al., Nature Communications 13, 414 (2022)')
(args.out/'arrow_published_values_verification.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out));print('Endo Table S5 extracted and published COSMOtherm RMSE reproduced.')
