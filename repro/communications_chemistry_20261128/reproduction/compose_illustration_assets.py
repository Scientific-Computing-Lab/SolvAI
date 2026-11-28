#!/usr/bin/env python3
"""Local composition: generated environment icons + exact molecular renderings."""
from pathlib import Path
import math,json,shutil
import numpy as np
from PIL import Image,ImageDraw
R=Path(__file__).resolve().parents[1];A=R/'reproduction/assets';D=A/'source_art'

def sphere(radius,color):
 im=Image.new('RGBA',(2*radius+2,2*radius+2));p=im.load();base=np.array(color)
 for y in range(2*radius+2):
  for x in range(2*radius+2):
   dx=(x-radius)/radius;dy=(y-radius)/radius;q=dx*dx+dy*dy
   if q<=1:
    z=math.sqrt(1-q);light=max(0,-.35*dx-.45*dy+.82*z);rgb=np.clip(base*(.42+.65*light)+30*light**8,0,255).astype(int);p[x,y]=(*map(int,rgb),255)
 return im

def solute():
 d=json.loads((D/'ftoh_depiction_coordinates.json').read_text());xyz=np.array([a['xyz'] for a in d['atoms']]);w,h=1200,460;xy=np.c_[w/2+xyz[:,0]*95,h/2-xyz[:,1]*95]
 im=Image.new('RGBA',(w,h));p=ImageDraw.Draw(im)
 for i,j in d['bonds']:
  a,b=xy[i],xy[j];p.line([tuple(a),tuple(b)],fill=(100,117,125,255),width=20);p.line([tuple(a+np.array([0,-3])),tuple(b+np.array([0,-3]))],fill=(180,191,192,255),width=8)
 colors={'C':(79,94,103),'F':(101,170,167),'O':(211,117,79)}
 for i in np.argsort(xyz[:,2]):
  el=d['atoms'][int(i)]['element'];rad=37 if el=='F' else 34;im.alpha_composite(sphere(rad,colors[el]),tuple(np.rint(xy[i]-rad).astype(int)))
 im.save(D/'ftoh_heavy_atoms.png');return im

def water():
 im=Image.new('RGBA',(130,115));d=ImageDraw.Draw(im);o=np.array([65.,40.]);angle=math.radians(104.5)/2
 # The 2D geometry preserves the H-O-H angle; scale is illustrative.
 hs=[o+np.array([sign*math.sin(angle),math.cos(angle)])*48 for sign in [-1,1]]
 for h in hs:d.line([tuple(o),tuple(h)],fill=(175,187,191,255),width=10)
 for h in hs:im.alpha_composite(sphere(13,(248,252,253)),tuple(np.rint(h-13).astype(int)))
 im.alpha_composite(sphere(22,(211,117,79)),tuple(np.rint(o-22).astype(int)));return im

def main():
 # Remove only the nearly neutral white surround of the illustrative water asset.
 patch=np.asarray(Image.open(A/'imagegen/v4/water_patch.png').convert('RGB'));alpha=np.clip((250-patch.min(axis=2).astype(float))*85,0,255).astype('uint8');rgba=np.dstack([patch,alpha]);Image.fromarray(rgba,'RGBA').save(D/'water_patch_cutout.png')
 raw=np.asarray(Image.open(A/'imagegen/v4/predictor_chip.png').convert('RGB'));aa=np.clip((250-raw.min(axis=2).astype(float))*85,0,255).astype('uint8');chip=Image.fromarray(np.dstack([raw,aa]),'RGBA');chip=chip.crop(chip.getbbox());chip.save(D/'predictor_chip_cutout.png')
 bg=Image.open(A/'imagegen/gas_water_environment_blank.png').convert('RGBA');mol=solute();h2o=water();h2o.save(D/'water_geometry.png')
 for name,box in [('gas',(20,115,750,880)),('water',(780,115,1510,880))]:
  im=bg.crop(box).resize((730,765),Image.Resampling.LANCZOS)
  if name=='water':
   for x,y,angle in [(105,135,-25),(310,95,5),(500,140,35),(75,330,-85),(520,340,85),(115,555,-30),(315,600,10),(505,560,35)]:
    glyph=h2o.resize((105,93),Image.Resampling.LANCZOS).rotate(angle,resample=Image.Resampling.BICUBIC,expand=True)
    im.alpha_composite(glyph,(x,y))
  item=mol.resize((650,249),Image.Resampling.LANCZOS);im.alpha_composite(item,(40,265))
  im.convert('RGB').save(D/(name+'_composite.png'))
 print('Composited two icons locally; all solute atoms and H2O geometry are deterministic.')
if __name__=='__main__':main()
