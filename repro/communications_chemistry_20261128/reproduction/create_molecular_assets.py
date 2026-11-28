#!/usr/bin/env python3
"""Optional RDKit 2022.09.5 preparation of validated, editable molecular depictions."""
from pathlib import Path
import csv,json,hashlib
from rdkit import Chem,rdBase
from rdkit.Chem import AllChem,rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D
R=Path(__file__).resolve().parents[1];D=R/'reproduction/assets/molecules';D.mkdir(parents=True,exist_ok=True)
def rows(name):
 with (R/'upload/supplementary_data'/name).open() as f:return list(csv.DictReader(f))
primary=[r for r in rows('Supplementary_Data_1_new_water_measurements.csv') if r['cohort']=='primary_direct_pfas_pure_water']
hist=[r for r in rows('Supplementary_Data_3_historical_external_220.csv') if r['similarity_bin']=='<0.30']
examples=[sorted([r for r in hist if r['chemical_series']==g],key=lambda r:r['name'].lower())[0] for g in ['PFAS_headspace_2022','PFBHA_derivatives_2002','other']]
manifest=[]
for i,r in enumerate(primary+examples):
 key=('primary_%02d'%(i+1)) if i<9 else ('historical_%02d'%(i-8))
 m=Chem.MolFromSmiles(r['smiles']);assert m is not None
 AllChem.Compute2DCoords(m)
 draw=rdMolDraw2D.MolDraw2DSVG(520,150)
 opt=draw.drawOptions();opt.useBWAtomPalette();opt.bondLineWidth=1.8;opt.padding=.06;opt.minFontSize=20;opt.maxFontSize=20
 rdMolDraw2D.PrepareAndDrawMolecule(draw,m);draw.FinishDrawing();svg=draw.GetDrawingText()
 # SVG primitive bonds/atom-label paths are kept intact; no generated atoms.
 (D/(key+'.svg')).write_text(svg)
 manifest.append({'asset':key+'.svg','name':r['name'],'input_smiles':r['smiles'],'canonical_smiles':Chem.MolToSmiles(m,isomericSmiles=True),'formula':rdMolDescriptors.CalcMolFormula(m),'heavy_atoms':m.GetNumHeavyAtoms(),'bonds':m.GetNumBonds(),'formal_charge':Chem.GetFormalCharge(m),'chemical_series':r.get('chemical_series',r.get('family')),'source_doi':r.get('original_measurement_doi',r.get('source_dois')),'candidate_id':r.get('candidate_id',r.get('flexisol_row')),'selection':'all nine primary molecules in deposited row order' if i<9 else 'alphabetically first name in source group; illustrative example, not selected by error','sha256':hashlib.sha256(svg.encode()).hexdigest()})
(D/'manifest.json').write_text(json.dumps({'rdkit_version':rdBase.rdkitVersion,'coordinate_method':'RDKit Compute2DCoords','records':manifest},indent=2)+'\n')
print('Prepared',len(manifest),'validated vector molecular depictions')
