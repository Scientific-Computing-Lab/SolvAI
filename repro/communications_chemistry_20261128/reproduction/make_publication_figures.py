#!/usr/bin/env python3
"""Local publication plates: quantitative vectors, validated molecular SVGs and attributed artwork."""
import csv,json,os,io,re,copy
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Rectangle,FancyArrowPatch,Ellipse
from PIL import Image
import fitz

R=Path(__file__).resolve().parents[1]
L=Path(os.environ.get('SOLVAI_LEDGER_ROOT',R/'reproduction/results'))
O=Path(os.environ.get('SOLVAI_FIGURE_OUT',R/'reproduction/figures'))
S=Path(os.environ.get('SOLVAI_SOURCE_DATA_OUT',R/'reproduction/source_data'))
A=R/'reproduction/assets';U=R/'upload/supplementary_data'
ART_MODE=os.environ.get('SOLVAI_ART_MODE','hybrid');assert ART_MODE in ('hybrid','deterministic')
for font in sorted((A/'fonts').glob('*.ttf')):font_manager.fontManager.addfont(str(font))
BLACK='#171717';STRUCT='#477DB3';FULL='#C44E52';COMPUTED='#4C927A';COMBI='#8E77AC';GOLD='#BA8A3E';GREY='#7C858B';LIGHT='#CBD0D3'
COLORS=[STRUCT,FULL,COMPUTED,COMBI,GOLD]
plt.rcParams.update({'font.family':'Liberation Sans','font.size':7,'axes.labelsize':7,'xtick.labelsize':6.5,'ytick.labelsize':6.5,'axes.titlesize':7,'text.color':BLACK,'axes.labelcolor':BLACK,'axes.edgecolor':BLACK,'xtick.color':BLACK,'ytick.color':BLACK,'axes.linewidth':.45,'xtick.major.width':.45,'ytick.major.width':.45,'xtick.major.size':2.3,'ytick.major.size':2.3,'axes.spines.top':True,'axes.spines.right':True,'svg.fonttype':'none','svg.hashsalt':'solvai-plates-v4','pdf.fonttype':42,'lines.linewidth':.9,'lines.solid_capstyle':'round','mathtext.fontset':'custom','mathtext.rm':'Liberation Sans','mathtext.it':'Liberation Sans:italic','mathtext.bf':'Liberation Sans:bold'})

def read(p):
 with open(p,newline='') as f:return list(csv.DictReader(f))
def write(name,rows):
 S.mkdir(parents=True,exist_ok=True)
 with (S/name).open('w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def plate(height):
 f=plt.figure(figsize=(180/25.4,height/25.4));f._height=height;f._molecules=[]
 return f
def axat(f,x,y,w,h,off=False):
 a=f.add_axes([x/180,1-(y+h)/f._height,w/180,h/f._height])
 if off:a.set(xlim=(0,w),ylim=(h,0));a.axis('off')
 return a
def txt(f,x,y,s,size=7,**kw):return f.text(x/180,1-y/f._height,s,fontsize=size,va='top',**kw)
def panel(f,x,y,s):txt(f,x,y,s,9,weight='bold')
def arr(a,p,q,color=BLACK,lw=.65):a.add_patch(FancyArrowPatch(p,q,arrowstyle='-|>',mutation_scale=7,linewidth=lw,color=color,shrinkA=0,shrinkB=0))
def mol(f,key,x,y,w,h):f._molecules.append((key,x,y,w,h))
def clean(a,fullbox=True):
 a.grid(False);a.tick_params(direction='out',pad=2)
 if not fullbox:a.spines[['top','right']].set_visible(False)
def modelkey(f,x,y,small=False):
 txt(f,x,y,'■',6.7,color=STRUCT);txt(f,x+3.5,y,'Structure only',6.5)
 txt(f,x+27,y,'●',6.7,color=FULL);txt(f,x+30.5,y,'Full 15',6.5)
def predictor_icon(f,canvas,x,y,size):
 if ART_MODE=='hybrid':
  icon=axat(f,x,y,size,size,True);im=Image.open(A/'source_art/predictor_chip_cutout.png');iw,ih=im.size;dw,dh=size*iw/max(iw,ih),size*ih/max(iw,ih);xx,yy=(size-dw)/2,(size-dh)/2;icon.imshow(im,extent=(xx,xx+dw,yy+dh,yy));icon.set(xlim=(0,size),ylim=(size,0))
 else:
  # Generic table-to-prediction pictogram; the grid contains no numerical data.
  for u in [.30,.43,.56,.69]:
   for px,py,pw,ph in [(u,0,.035,.2),(u,.8,.035,.2),(0,u,.2,.035),(.8,u,.2,.035)]:canvas.add_patch(Rectangle((x+px*size,y+py*size),pw*size,ph*size,facecolor='#8996A0',edgecolor='none'))
  canvas.add_patch(Rectangle((x+.17*size,y+.17*size),.66*size,.66*size,facecolor='#E6EDF0',edgecolor='#6E818D',lw=.5))
  for i in range(3):
   for j in range(3):canvas.add_patch(Rectangle((x+(.26+j*.17)*size,y+(.26+i*.17)*size),.14*size,.14*size,facecolor=['#B9CEDD','#CBD4DF','#D5DCE0'][j],edgecolor='white',lw=.4))
def normalize_svg_math(root):
 # Some SVG importers mishandle tspan coordinate lists. Preserve editable glyphs
 # with one explicit x/y position per character, including every sub/superscript.
 ns='{http://www.w3.org/2000/svg}'
 for text in root.iter(ns+'text'):
  for span in list(text):
   if span.tag!=ns+'tspan':continue
   chars=(span.text or '').rstrip('\n');xx=span.get('x','').split();yy=span.get('y','').split()
   assert len(xx)==len(chars) and len(yy) in (1,len(chars))
   index=list(text).index(span);text.remove(span)
   for i,ch in enumerate(chars):
    glyph=ET.Element(ns+'tspan',dict(span.attrib));glyph.set('x',xx[i]);glyph.set('y',yy[i] if len(yy)>1 else yy[0]);glyph.text=ch;text.insert(index+i,glyph)
def save(f,name):
 O.mkdir(parents=True,exist_ok=True);f.canvas.draw()
 from matplotlib.text import Text
 bounds=f.bbox;renderer=f.canvas.get_renderer();clipped=[]
 for t in f.findobj(match=Text):
  if t.get_visible() and t.get_text().strip():
   b=t.get_window_extent(renderer)
   if b.width>0 and b.height>0 and (b.x0<bounds.x0-1 or b.y0<bounds.y0-1 or b.x1>bounds.x1+1 or b.y1>bounds.y1+1):clipped.append(t.get_text())
 if clipped:raise ValueError(name+': text outside canvas '+str(clipped))
 svg=io.BytesIO();pdf=io.BytesIO()
 f.savefig(svg,format='svg',dpi=600,facecolor='white',metadata={'Date':None,'Creator':'SolvAI local scientific plate builder'})
 f.savefig(pdf,format='pdf',dpi=600,facecolor='white',metadata={'CreationDate':None,'ModDate':None,'Creator':'SolvAI local scientific plate builder'})
 ET.register_namespace('','http://www.w3.org/2000/svg');ET.register_namespace('xlink','http://www.w3.org/1999/xlink')
 root=ET.fromstring(svg.getvalue());normalize_svg_math(root);base=fitz.open(stream=pdf.getvalue(),filetype='pdf');doc=fitz.open();doc.new_page(width=base[0].rect.width,height=base[0].rect.height);doc[0].show_pdf_page(doc[0].rect,base,0);doc.set_metadata(base.metadata);pt=72/25.4
 for key,x,y,w,h in f._molecules:
  source=(A/'molecules'/key).read_bytes();g=ET.fromstring(source)
  # Nested SVG preserves the aspect ratio and every original bond and label path.
  g.set('x',str(x*pt));g.set('y',str(y*pt));g.set('width',str(w*pt));g.set('height',str(h*pt));g.set('preserveAspectRatio','xMidYMid meet')
  root.append(g)
  mdoc=fitz.open(stream=fitz.open(stream=source,filetype='svg').convert_to_pdf(),filetype='pdf')
  doc[0].show_pdf_page(fitz.Rect(x*pt,y*pt,(x+w)*pt,(y+h)*pt),mdoc,0,keep_proportion=True)
 (O/(name+'.svg')).write_text('\n'.join(line.rstrip() for line in ET.tostring(root,encoding='unicode',xml_declaration=True).splitlines())+'\n')
 doc.save(O/(name+'.pdf'),deflate=True,no_new_id=True)
 doc[0].get_pixmap(matrix=fitz.Matrix(300/72,300/72),alpha=False).save(O/(name+'.png'))
 plt.close(f)
def direct_data():
 rows=read(L/'locked_external_results/direct_experimental_matched_rows.csv')
 metrics=json.loads((L/'locked_external_results/direct_experimental_metrics.json').read_text());controls=json.loads((L/'locked_external_results/matched_control_metrics.json').read_text());allm=[]
 for cohort in ['primary_direct_pfas_pure_water','secondary_direct_henry']:
  m=metrics['cohorts'][cohort]['absolute'];c=controls['cohorts'][cohort]
  for label,value in [('Structure only',m['structure_only']['mae']),('Full 15',m['solvai']['mae']),('Computed ten',c['computed_ten_prediction']['mae']),('CombiSolv only',c['combisolv_only_prediction']['mae']),('Jazzy',m['jazzy']['mae'])]:allm.append({'cohort':cohort,'model':label,'n':m['structure_only']['n'],'mae_kcal_mol':value})
 published=json.loads((L/'locked_external_results/endo_matched_metrics.json').read_text())['primary_9']
 for label,col in [('COSMOtherm','cosmotherm_prediction'),('LSER-IFSQSAR','lser_ifsqsar_prediction'),('OPERA direct','opera_direct_prediction'),('HenryWin bond','henrywin_bond_prediction')]:allm.append({'cohort':'primary_direct_pfas_pure_water','model':label,'n':9,'mae_kcal_mol':published[col]['mae']})
 return rows,allm

def fig1():
 _,allm=direct_data();scores=[r for r in allm if r['cohort']=='primary_direct_pfas_pure_water' and r['model'] in ['Structure only','Full 15','Computed ten','CombiSolv only']];write('Source_Data_Figure_1c.csv',scores)
 f=plate(109);panel(f,1.5,1.5,'a')
 txt(f,20,3,'Gas',7,ha='center');txt(f,71,3,'Pure water',7,ha='center')
 for x in [4,53]:
  a=axat(f,x,9,38,24,True)
  if x==53:
   if ART_MODE=='hybrid':a.imshow(Image.open(A/'source_art/water_patch_cutout.png'),extent=(-2,41,29,-1),aspect='auto',zorder=0)
   else:a.add_patch(Ellipse((19,15),37,15,facecolor='#E8F4F9',edgecolor='#99BACB',lw=.5))
   h2o=Image.open(A/'source_art/water_geometry.png')
   for px,py in [(2,3),(13,0),(28,3),(3,17),(17,19),(30,16)]:a.imshow(h2o,extent=(px,px+5,py+4.4,py),zorder=2)
  a.imshow(Image.open(A/'source_art/ftoh_heavy_atoms.png'),extent=(1,37,19,5),zorder=3)
  a.set(xlim=(0,38),ylim=(24,0))
 a=axat(f,0,0,180,109,True);arr(a,(43,20),(52,20));txt(f,47.5,24,r'$\Delta G_{\mathrm{hyd}}$',7,ha='center')
 txt(f,49,36,'1 M gas → 1 M aqueous · 298.15 K',6.5,ha='center')
 txt(f,133,3,'3:3 fluorotelomer alcohol',7,ha='center');mol(f,'primary_01.svg',105,8,60,23)
 txt(f,134,32,r'$\Delta G_{\mathrm{hyd}}=RT\ln K_{aw}=-2.96$ kcal mol$^{-1}$',7.5,ha='center')
 txt(f,134,38,r'Measured $\log_{10}K_{aw}=-2.17$',6.5,ha='center')
 panel(f,1.5,48,'b');txt(f,7,48,'Transferred solvent information',7)
 # A linear source table and explicit feature counts, with no dashboard cards.
 txt(f,8,66,'Molecular\ngraph',7,ha='center');arr(a,(18,71),(28,71))
 specs=[('CombiSolv-QM',1,COMPUTED),('MolSolv SMD',1,COMPUTED),('SoluteML',5,COMBI),('OpenFF',1,GOLD),('GBn2',1,GOLD),('ConfSolv',6,GREY)]
 for i,(name,n,c) in enumerate(specs):
  y=57+6*i;txt(f,31,y,name,6.5);txt(f,70,y,str(n),6.5,ha='right')
  a.plot([30,73],[y+4,y+4],lw=.3,color=LIGHT)
 txt(f,31,53,'Source surrogate',6,color=GREY);txt(f,70,53,'Outputs',6,ha='right',color=GREY)
 yy=57
 for name,n,c in specs:
  for j in range(n):a.add_patch(Rectangle((79,yy),3.5,1.6,facecolor=c,edgecolor='white',lw=.2));yy+=2
 a.plot([75,76,76,75],[57,57,87,87],color=BLACK,lw=.5)
 arr(a,(83.5,70),(94,70));txt(f,89,59,'15',7,ha='center');txt(f,89,62,'predicted',5.8,ha='center');txt(f,89,65,'descriptors',5.8,ha='center')
 predictor_icon(f,a,98,62,18);txt(f,107,82,'Tabular ML',7,ha='center')
 txt(f,107,55,'Hydration labels',6,ha='center');arr(a,(107,59),(107,62))
 a.plot([17,23,23,91,91],[74,74,96,96,76],color=BLACK,lw=.6);arr(a,(91,76),(96,74))
 txt(f,54,98,'2,265 structural features',6.5,ha='center',color=STRUCT)
 arr(a,(107,87),(107,91));txt(f,107,94,r'$\Delta G_{\mathrm{hyd}}$',8,ha='center')
 panel(f,127,48,'c');txt(f,134,48,'New PFAS (n = 9)',7)
 ax=axat(f,137,57,40,35);v=[r['mae_kcal_mol'] for r in scores]
 ax.bar(range(4),v,width=.62,color=COLORS[:4],edgecolor=BLACK,linewidth=.35)
 for i,y in enumerate(v):ax.text(i,y+.11,f'{y:.2f}',ha='center',va='bottom',fontsize=6.5)
 ax.set(ylim=(0,4),yticks=[0,1,2,3,4],xticks=range(4),xticklabels=['Structure','Full 15','Computed 10','CombiSolv']);ax.tick_params(axis='x',rotation=42,labelsize=6);ax.set_ylabel('MAE (kcal mol$^{-1}$)',labelpad=3);clean(ax,False)
 save(f,'Figure_1_overview')

def fig2():
 direct,modelrows=direct_data();primary=[r for r in direct if r['cohort']=='primary_direct_pfas_pure_water']
 write('Source_Data_Figure_2b.csv',direct);write('Source_Data_Figure_2cd.csv',modelrows)
 screen=[{'stage':s,'count':n,'branch':b} for s,n,b in [('Water rows',297,'PFAS screen'),('Neutral graphs',290,'PFAS screen'),('No audited overlap',134,'PFAS screen'),('Traced PFAS',15,'PFAS screen'),('Pure-water primary',9,'PFAS screen'),('Independent Henry',4,'separate secondary cohort')]];write('Source_Data_Figure_2a.csv',screen)
 f=plate(198);panel(f,1.5,1.5,'a');a=axat(f,0,0,180,198,True)
 for i,r in enumerate(screen[:5]):
  x=17+i*36;txt(f,x,4,str(r['count']),10,ha='center');txt(f,x,9,r['stage'].replace('No audited overlap','No audited\noverlap').replace('Pure-water primary','Pure-water\nprimary'),6.5,ha='center')
  if i<4:arr(a,(x+10,7),(x+23,7),lw=.5)
 txt(f,90,19,'Primary: one PFAS study     |     Secondary: 4 Henry measurements from two separate studies',6.5,ha='center')
 panel(f,1.5,27,'b');modelkey(f,112,27)
 molmanifest=json.loads((A/'molecules/manifest.json').read_text())['records'][:9]
 assert [r['name'] for r in primary]==[r['name'] for r in molmanifest]
 for i,r in enumerate(primary):
  row,col=divmod(i,3);x=4+col*59.5;y=34+row*26
  txt(f,x,y,r.get('published_name',r['name'].upper()),6.7,weight='bold')
  txt(f,x+53,y,'ΔG = '+f"{float(r['experimental_kcal_mol']):+.2f}",6.2,ha='right',color=GREY)
  mol(f,f'primary_{i+1:02d}.svg',x,y+3,54,14)
  ax=axat(f,x+5,y+19,46,3.5)
  st=float(r['structure_only_absolute_error']);fu=float(r['solvai_absolute_error'])
  ax.plot([st,fu],[.55,.55],color=GOLD if fu>st else '#969C9F',lw=.8,zorder=1)
  ax.scatter(st,.55,marker='s',s=15,facecolor='white',edgecolor=STRUCT,lw=.8,zorder=3)
  ax.scatter(fu,.55,marker='o',s=17,facecolor=FULL,edgecolor='white',lw=.3,zorder=4)
  ax.set(xlim=(-.18,7.2),ylim=(0,1),yticks=[],xticks=[0,2,4,6]);ax.tick_params(axis='x',labelbottom=row==2,labelsize=6,length=1.6,pad=1);ax.spines[['left','right','top']].set_visible(False)
 txt(f,90,112,'Absolute error (kcal mol$^{-1}$); identical scales for all nine molecules',6.5,ha='center')
 for j,(cohort,title) in enumerate([('primary_direct_pfas_pure_water','Primary PFAS (n = 9)'),('secondary_direct_henry','Secondary Henry (n = 4)')]):
  x=31+j*92;panel(f,x-29,120,'cd'[j]);txt(f,x+25,120,title,7,ha='center')
  rr=[r for r in modelrows if r['cohort']==cohort];vals=[r['mae_kcal_mol'] for r in rr]
  height=56 if j==0 else 31
  ax=axat(f,x,130,53,height)
  colors=COLORS+['#326B61','#718480','#94A29E','#B3BEBA']
  ax.barh(range(len(rr)),vals,color=colors[:len(rr)],height=.63,edgecolor=BLACK,linewidth=.3)
  for i,v in enumerate(vals):ax.text(v+.10,i,f'{v:.2f}',ha='left',va='center',fontsize=6.2)
  labels=[r['model'].replace('Structure only','Structure').replace('CombiSolv only','CombiSolv').replace('Computed ten','Computed 10') for r in rr]
  ax.set(xlim=(0,7.6),xticks=[0,2,4,6],ylim=(len(rr)-.6,-.6),yticks=range(len(rr)),yticklabels=labels)
  ax.tick_params(axis='y',length=0,labelsize=6.1,pad=3);ax.set_xlabel('MAE (kcal mol$^{-1}$)',labelpad=3);clean(ax,False)
  if j==0:ax.axhline(4.5,color=LIGHT,lw=.6)
 txt(f,148,171,'Published PFAS comparators',6.3,ha='center',color='#326B61')
 txt(f,148,177,'Endo et al., Table S5',6.3,ha='center')
 txt(f,148,184,'Same nine molecules; converted',6.1,ha='center')
 txt(f,148,189,r'from $\log_{10}K_{aw}$ to kcal mol$^{-1}$',6.1,ha='center')
 save(f,'Figure_2_independent_transfer')

def fig3():
 frozen=json.loads((L/'frozen-claim-ledger.json').read_text());keys=['ARROW-85','External-220','Strict-97'];rr=[next(x for x in frozen['claims'] if x['selector']==key) for key in keys]
 agg=[{'cohort':x['selector'],'n':x['n'],'structure_mae':x['mae_structure'],'full_mae':x['mae_full'],'status':x['status']} for x in rr];write('Source_Data_Figure_3a.csv',agg)
 chem=[r for r in read(L/'historical_220_chemistry_rows.csv') if r['similarity_bin']=='<0.30']
 src=[{'candidate_id':r['candidate_id'],'name':r['name'],'chemical_series':r['chemical_series'],'source_dois':r['source_dois'],'strict_response_source_disjoint':r['strict_response_source_disjoint'],'speciation_alert':r['speciation_alert'],'structure_absolute_error':r['structure_only_absolute_error'],'full_absolute_error':r['solvai_absolute_error'],'paired_difference':float(r['solvai_absolute_error'])-float(r['structure_only_absolute_error'])} for r in chem];write('Source_Data_Figure_3b.csv',src)
 examples=json.loads((A/'molecules/manifest.json').read_text())['records'][9:];write('Source_Data_Figure_3c.csv',examples)
 f=plate(111);panel(f,1.5,2,'a');panel(f,92,2,'b');txt(f,45,2,'Historical cohorts',7,ha='center');txt(f,139,2,'Low-similarity molecules (n = 35)',7,ha='center');modelkey(f,23,8)
 ax=axat(f,12,17,70,38);x=np.arange(3)
 for shift,key,c in [(-.18,'structure_mae',STRUCT),(.18,'full_mae',FULL)]:
  v=[r[key] for r in agg];ax.bar(x+shift,v,.32,color=c,edgecolor=BLACK,linewidth=.35)
  for px,py in zip(x+shift,v):ax.text(px,py+.05,f'{py:.2f}',ha='center',va='bottom',fontsize=6)
 ax.set(ylim=(0,2.6),yticks=[0,1,2],xticks=x,xticklabels=['ARROW\nn = 85','External\nn = 220','Strict\nn = 97']);ax.set_ylabel('MAE (kcal mol$^{-1}$)',labelpad=3);clean(ax,False)
 ax=axat(f,105,13,71,42);groups=[('PFAS_headspace_2022','PFAS\nheadspace',COMPUTED),('PFBHA_derivatives_2002','PFBHA\nderivatives',COMBI),('other','Other',GREY)]
 for i,(key,title,c) in enumerate(groups):
  rr=sorted([r for r in src if r['chemical_series']==key],key=lambda r:r['paired_difference']);vals=[r['paired_difference'] for r in rr]
  for k,r in enumerate(rr):ax.scatter(i+([-.20,-.10,0,.10,.20][k%5]),r['paired_difference'],marker='^' if r['speciation_alert']=='True' else 'o',s=18,facecolor=c,edgecolor='white',lw=.35,zorder=3)
  ax.plot([i-.28,i+.28],[np.mean(vals)]*2,color=BLACK,lw=.9,zorder=4);ax.text(i,1.63,'n = '+str(len(rr)),ha='center',fontsize=6.3)
 ax.axhline(0,color=BLACK,lw=.6);ax.set(xlim=(-.6,2.6),ylim=(-5.4,2),yticks=[-4,-2,0,2],xticks=range(3),xticklabels=[g[1] for g in groups]);ax.set_ylabel('Δ absolute error (kcal mol$^{-1}$)',labelpad=3);clean(ax)
 txt(f,141,65,'▲ Speciation alert     — Series mean',6.2,ha='center')
 panel(f,1.5,73,'c');txt(f,8,73,'Molecular examples from the three source groups',7)
 for i,r in enumerate(examples):
  x=5+59*i;mol(f,r['asset'],x,80,53,17)
  name=r['name']
  # Full deposited names remain in Source Data; concise IDs avoid shrinking the molecular drawings.
  labels=['PFAS headspace · 2022','PFBHA derivative · 2002','Other source record']
  names=['(Perfluorohexyl)ethene','PFBHA–1-hydroxypropanone','(E)-β-Damascenone'];txt(f,x+26.5,98,names[i],6.4,ha='center');txt(f,x+26.5,103,labels[i],6.2,ha='center',color=GREY)
 save(f,'Figure_3_chemical_domain')

def fig4():
 d=json.loads((L/'learning_curve/learning_curve_summary.json').read_text())['by_cohort'];rows=[];rep=[];cohorts=['historical_external_220','new_direct_pfas_9'];sizes=[64,256,512,1024,1365]
 for c in cohorts:
  for n in sizes:
   r=d[c][str(n)]
   for m in ['structure','full']:rows.append({'cohort':c,'training_n':n,'model':m,'mae_mean_kcal_mol':r[m+'_mae_mean'],'mae_sd_across_training_subsets':r[m+'_mae_sd'],'repeats':r['repeats']})
   for i,v in enumerate(r['repeat_values']):rep.append({'cohort':c,'training_n':n,'repeat':i+1,'paired_full_minus_structure_mae':v,'fit_type':'single all-label fit' if n==1365 else 'nested subset fit'})
 write('Source_Data_Figure_4ab.csv',rows);write('Source_Data_Figure_4cd.csv',rep)
 f=plate(106);modelkey(f,66,1.5)
 for j,(c,title) in enumerate(zip(cohorts,['Historical external (n = 220)','New pure-water PFAS (n = 9)'])):
  x=14+j*90;panel(f,x-12,8,'ab'[j]);txt(f,x+34,8,title,7,ha='center')
  ax=axat(f,x,16,70,33)
  for model,color,mark in [('structure',STRUCT,'s'),('full',FULL,'o')]:
   yy=np.array([d[c][str(n)][model+'_mae_mean'] for n in sizes]);sd=np.array([d[c][str(n)][model+'_mae_sd'] or 0 for n in sizes])
   ax.errorbar(sizes[:4],yy[:4],yerr=sd[:4],color=color,marker=mark,lw=.9,markersize=3.2,capsize=2,capthick=.7,elinewidth=.7)
   ax.plot(sizes[3:],yy[3:],ls=':',color=color,lw=.8);ax.scatter(sizes[-1],yy[-1],s=16,marker=mark,facecolors='white',edgecolors=color,lw=.8,zorder=4)
  ax.set(xscale='log',xlim=(50,1680),ylim=(0,6.2),xticks=sizes,yticks=[0,2,4,6]);ax.minorticks_off();ax.tick_params(labelbottom=False);ax.set_ylabel('MAE (kcal mol$^{-1}$)',labelpad=3);clean(ax)
  panel(f,x-12,56,'cd'[j]);ax=axat(f,x,59,70,27);ax.axhline(0,color=BLACK,lw=.55)
  for n in sizes:
   vals=d[c][str(n)]['repeat_values'];xx=n*np.exp(np.linspace(-.14,.14,len(vals)) if len(vals)>1 else np.array([0.]));ax.scatter(xx,vals,s=14,facecolors='white' if n==1365 else FULL,edgecolors=FULL,lw=.7,zorder=3)
   if n!=1365:ax.plot([n*.89,n*1.12],[np.mean(vals)]*2,color=BLACK,lw=.8)
  ax.set(xscale='log',xlim=(50,1680),ylim=(-4.1,.3),xticks=sizes,xticklabels=['64','256','512','1,024','1,365'],yticks=[-4,-2,0]);ax.minorticks_off();ax.set_ylabel('Δ MAE (kcal mol$^{-1}$)',labelpad=3);ax.set_xlabel('Experimental hydration labels',labelpad=3);ax.tick_params(axis='x',labelsize=6,rotation=35);clean(ax)
 txt(f,90,103,'Bars: training-subset SD     Open symbols: one all-label fit',6.3,ha='center')
 save(f,'Figure_4_label_efficiency')

def fig5():
 m=json.loads((L/'size_controls_metrics.json').read_text())['strata'];data=read(U/'Supplementary_Data_4_size_controls_205.csv');conditions=[('Size linear','size_linear',GREY),('Tree structure','tree_structure',STRUCT),('Tree full 15','tree_full',FULL),('Ridge structure','ridge_structure',STRUCT),('Ridge full 15','ridge_full',FULL)]
 rows=[]
 for c in ['all','within_training_size_range','above_training_max_17_heavy_atoms']:
  for label,key,color in conditions:rows.append({'stratum':c,'model':label,'n':m[c]['absolute'][key]['n'],'mae_kcal_mol':m[c]['absolute'][key]['mae']})
 write('Source_Data_Figure_5b.csv',rows);ds=[]
 for r in data:
  y=float(r['delta_g_exp']);tree=abs(float(r['tree_full_prediction'])-y);ridge=abs(float(r['ridge_full_prediction'])-y)
  ds.append({'molecule_id':r['molecule_id'],'canonical_smiles':r['canonical_smiles'],'heavy_atoms':int(r['heavy_atoms']),'experimental_kcal_mol':y,'tree_full_absolute_error':tree,'ridge_full_absolute_error':ridge,'ridge_minus_tree_absolute_error':ridge-tree})
 write('Source_Data_Figure_5ac.csv',ds)
 f=plate(108);panel(f,1.5,2,'a');panel(f,92,2,'b');txt(f,44,2,'Size holdout (n = 205)',7,ha='center');txt(f,140,2,'Model form and representation',7,ha='center')
 ax=axat(f,12,12,70,34);heavy=np.array([r['heavy_atoms'] for r in ds]);bins=np.arange(7.5,38.6,1)
 ax.hist(heavy,bins=bins,color=LIGHT,edgecolor=BLACK,lw=.3);ax.axvline(17.5,color=BLACK,ls='--',lw=.6);ax.set(xlim=(7.5,38.5),xticks=[10,17,25,35]);ax.set_xlabel('Heavy atoms',labelpad=3);ax.set_ylabel('Test molecules',labelpad=3);clean(ax)
 ax.text(.03,.95,'17 within',transform=ax.transAxes,va='top',fontsize=6.5);ax.text(.96,.95,'188 beyond',transform=ax.transAxes,va='top',ha='right',fontsize=6.5)
 ax=axat(f,104,12,71,34);xx=[0,1.1,1.7,2.9,3.5];vals=[m['all']['absolute'][key]['mae'] for _,key,_ in conditions]
 ax.bar(xx,vals,width=.48,color=[x[2] for x in conditions],edgecolor=BLACK,linewidth=.35)
 for px,v in zip(xx,vals):ax.text(px,v+.1,f'{v:.2f}',ha='center',va='bottom',fontsize=6.5)
 ax.set(xlim=(-.5,4),ylim=(0,6),yticks=[0,2,4,6],xticks=[0,1.4,3.2],xticklabels=['Size linear','ExtraTrees','Ridge']);ax.set_ylabel('MAE (kcal mol$^{-1}$)',labelpad=3);clean(ax,False);modelkey(f,115,56)
 panel(f,1.5,65,'c');txt(f,13,65,'Ridge full − tree full',7);txt(f,176,65,'Lower ridge error: 103/205 molecules',6.5,ha='right')
 ax=axat(f,15,73,160,25);ax.axvspan(7.5,17.5,color='#F0F0F0',zorder=0);ax.axhline(0,color=BLACK,lw=.55);vals=np.array([r['ridge_minus_tree_absolute_error'] for r in ds]);jitter=np.array([(i%9-4)*.038 for i in range(len(ds))])
 ax.scatter(heavy+jitter,vals,s=12,facecolor=COMBI,edgecolor='white',lw=.25,alpha=.85);ax.axvline(17.5,color=BLACK,ls='--',lw=.6);ax.set(xlim=(7.5,38.5),xticks=[10,17,25,35]);ax.set_xlabel('Heavy atoms',labelpad=3);ax.set_ylabel('Δ absolute error\n(kcal mol$^{-1}$)',labelpad=3);clean(ax)
 save(f,'Figure_5_size_boundary')

if __name__=='__main__':
 fig1();fig2();fig3();fig4();fig5();print('Built five local publication plates and eleven panel-keyed Source Data CSVs.')
