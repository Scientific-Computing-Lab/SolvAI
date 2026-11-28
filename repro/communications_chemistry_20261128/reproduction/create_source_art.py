from pathlib import Path
import json,csv,math
import numpy as np
from PIL import Image,ImageDraw
from rdkit import Chem
from rdkit.Chem import AllChem
R=Path(__file__).resolve().parents[1]
A=R/'reproduction/assets/source_art';A.mkdir(parents=True,exist_ok=True)
row=next(r for r in csv.DictReader((R/'upload/supplementary_data/Supplementary_Data_1_new_water_measurements.csv').open()) if r['name']=='3-3ftoh')
m=Chem.AddHs(Chem.MolFromSmiles(row['smiles']))
assert AllChem.EmbedMolecule(m,randomSeed=20261128)==0
AllChem.MMFFOptimizeMolecule(m)
m=Chem.RemoveHs(m);xyz=np.array(m.GetConformer().GetPositions());xyz-=xyz.mean(axis=0)
_,_,v=np.linalg.svd(xyz,full_matrices=False);xyz=xyz@v.T
if xyz[next(a.GetIdx() for a in m.GetAtoms() if a.GetSymbol()=='O'),0]<0:xyz[:,0]*=-1
xyz[:,1]*=-1
record={'source_row':'137','source_smiles':row['smiles'],'canonical_smiles':Chem.MolToSmiles(m),'method':'RDKit ETKDG embedding; seed 20261128; MMFF depiction only; hydrogens omitted in rendering','atoms':[{'element':a.GetSymbol(),'xyz':xyz[a.GetIdx()].tolist()} for a in m.GetAtoms()],'bonds':[[b.GetBeginAtomIdx(),b.GetEndAtomIdx()] for b in m.GetBonds()]}
(A/'ftoh_depiction_coordinates.json').write_text(json.dumps(record,indent=2)+'\n')
w,h=1200,460;scale=95;coords=np.c_[w/2+xyz[:,0]*scale,h/2-xyz[:,1]*scale]
im=Image.new('RGBA',(w,h));d=ImageDraw.Draw(im)
for b in m.GetBonds():
 a,c=coords[b.GetBeginAtomIdx()],coords[b.GetEndAtomIdx()]
 d.line([tuple(a),tuple(c)],fill=(100,117,125,255),width=20)
 d.line([tuple(a+np.array([0,-3])),tuple(c+np.array([0,-3]))],fill=(180,191,192,255),width=8)
colors={'C':(79,94,103),'F':(101,170,167),'O':(211,117,79)}
for i in np.argsort(xyz[:,2]):
 a=m.GetAtomWithIdx(int(i));cx,cy=coords[i];radius=37 if a.GetSymbol()=='F' else 34
 patch=Image.new('RGBA',(radius*2+2,radius*2+2));pix=patch.load();base=np.array(colors[a.GetSymbol()])
 for yy in range(radius*2+2):
  for xx in range(radius*2+2):
   dx=(xx-radius)/radius;dy=(yy-radius)/radius;rr=dx*dx+dy*dy
   if rr<=1:
    z=math.sqrt(1-rr);light=max(0,-.35*dx-.45*dy+.82*z);rgb=np.clip(base*(.42+.65*light)+30*light**8,0,255).astype(int)
    pix[xx,yy]=(*map(int,rgb),255)
 im.alpha_composite(patch,(round(cx-radius),round(cy-radius)))
im.save(A/'ftoh_heavy_atoms.png')
# Attributable conceptual background: gas and a dilute aqueous environment.
im=Image.new('RGB',(1536,1024),'white');d=ImageDraw.Draw(im)
# deliberately simple source sketch, later styled by the image model.
d.ellipse((100,185,650,800),fill=(250,252,253),outline=(223,230,232),width=3)
d.rounded_rectangle((860,190,1400,800),radius=130,fill=(226,244,246),outline=(162,207,213),width=4)
# H2O glyphs stay around the periphery to leave the solute overlay clear.
pts=[(930,280),(1120,245),(1320,295),(920,465),(1340,485),(940,690),(1120,735),(1320,690)]
for i,(x,y) in enumerate(pts):
 theta=i*.8
 o=(x,y);h1=(x+42*math.cos(theta),y+42*math.sin(theta));h2=(x+42*math.cos(theta+1.824),y+42*math.sin(theta+1.824))
 for hpt in [h1,h2]:d.line([o,hpt],fill=(145,182,188),width=9)
 for hpt in [h1,h2]:d.ellipse((hpt[0]-10,hpt[1]-10,hpt[0]+10,hpt[1]+10),fill=(253,254,254),outline=(177,204,210),width=2)
 d.ellipse((x-19,y-19,x+19,y+19),fill=(116,176,188))
im.save(A/'gas_water_source.png')
print('Source art and exact molecular depiction created locally')
