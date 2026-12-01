#!/usr/bin/env python3
"""Supplementary plates from deposited measurements and frozen predictions."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from make_publication_figures import (R, U, read, write, plate, axat, txt, panel,
                                     clean, save, STRUCT, FULL, COMPUTED, COMBI, GREY, BLACK)

MODELS = [
    ('Structure', 'structure_only_prediction'), ('Full 15', 'solvai_prediction'),
    ('Computed 10', 'computed_ten_prediction'), ('CombiSolv', 'combisolv_only_prediction'),
    ('Abraham', 'abraham_only_prediction'), ('OpenFF corr.', 'openff_corrected_only_prediction'),
    ('GBn2 corr.', 'gbn2_corrected_only_prediction'), ('SMD', 'smd_only_prediction'),
    ('ConfSolv', 'confsolv_only_prediction'), ('Shuffled', 'shuffled_full_block_prediction'),
    ('OpenFF delta', 'openff_delta_prediction'), ('Jazzy', 'jazzy_prediction')]


def molecule_label(name):
    return {'alpha-neoclovene': 'α-Neoclovene', 'gamma-neoclovene': 'γ-Neoclovene',
            'isosativene': 'Isosativene', 'trans-nonachlor': 'trans-Nonachlor'}.get(name, name.upper())


def controls():
    rows = read(U / 'Supplementary_Data_1_new_water_measurements.csv')
    f = plate(163)
    norm = Normalize(0, 13)
    cmap = plt.get_cmap('YlGnBu')
    exported = []
    for k, (cohort, title, y, height) in enumerate([
        ('primary_direct_pfas_pure_water', 'Primary PFAS · one study · n = 9', 11, 63),
        ('secondary_direct_henry', 'Secondary Henry · two studies · n = 4', 88, 28)]):
        rr = [r for r in rows if r['cohort'] == cohort]
        data = np.array([[abs(float(r[col])-float(r['experimental_kcal_mol']))
                          for _, col in MODELS] for r in rr])
        assert data.max() < 13
        panel(f, 1.5, y-8, 'ab'[k]); txt(f, 34, y-8, title, 7)
        ax = axat(f, 34, y, 142, height)
        ax.pcolormesh(np.arange(13)-.5, np.arange(len(rr)+1)-.5, data,
                      cmap=cmap, norm=norm, edgecolors='white', linewidth=.35)
        for i, r in enumerate(rr):
            for j, (model, col) in enumerate(MODELS):
                value = data[i, j]
                ax.text(j, i, f'{value:.1f}', ha='center', va='center', fontsize=6.1,
                        color='white' if value > 7.0 else BLACK)
                exported.append({'flexisol_row': r['flexisol_row'], 'name': r['name'],
                    'cohort': cohort, 'measurement_doi': r['original_measurement_doi'],
                    'model': model, 'prediction_column': col,
                    'measured_kcal_mol': r['experimental_kcal_mol'],
                    'prediction_kcal_mol': r[col], 'absolute_error_kcal_mol': value})
        ax.set(xlim=(-.5, 11.5), ylim=(len(rr)-.5, -.5), yticks=range(len(rr)),
               yticklabels=[r.get('published_name',molecule_label(r['name'])) for r in rr], xticks=range(12))
        ax.tick_params(length=0, pad=3, labelsize=6.3)
        if k:
            ax.set_xticklabels([m[0] for m in MODELS], rotation=48, ha='right', rotation_mode='anchor')
        else:
            ax.set_xticklabels([])
        ax.spines[:].set_visible(False)
    ca = axat(f, 46, 147, 112, 3)
    cb = f.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=ca, orientation='horizontal', ticks=[0, 3, 6, 9, 12])
    cb.solids.set_rasterized(False)
    cb.solids.set_edgecolor('face')
    cb.outline.set_linewidth(.4); cb.ax.tick_params(labelsize=6.5, length=2, pad=2)
    txt(f, 102, 156, 'Absolute error (kcal mol$^{-1}$)', 7, ha='center')
    write('Source_Data_Supplementary_Figure_1.csv', exported)
    save(f, 'Supplementary_Figure_1_control_errors')


def historical():
    rr = read(U / 'Supplementary_Data_3_historical_external_220.csv')
    f = plate(111)
    panel(f, 1.5, 2, 'a'); txt(f, 43, 2, 'Historical external cohort (n = 220)', 7, ha='center')
    ax = axat(f, 14, 12, 70, 45)
    src = []
    for r in rr:
        x = float(r['maximum_endpoint_training_morgan_tanimoto'])
        d = float(r['solvai_absolute_error'])-float(r['structure_only_absolute_error'])
        src.append({'candidate_id': r['candidate_id'], 'name': r['name'], 'similarity': x,
                    'similarity_bin': r['similarity_bin'], 'chemical_series': r['chemical_series'],
                    'source_dois': r['source_dois'], 'speciation_alert': r['speciation_alert'],
                    'structure_absolute_error': r['structure_only_absolute_error'],
                    'full_absolute_error': r['solvai_absolute_error'], 'paired_difference': d})
    for group, color, label in [('other', GREY, 'Other records'), ('PFBHA_derivatives_2002', COMBI, 'PFBHA series'), ('PFAS_headspace_2022', COMPUTED, 'PFAS series')]:
        rows = [r for r in src if r['chemical_series'] == group]
        ax.scatter([r['similarity'] for r in rows], [r['paired_difference'] for r in rows],
                   s=12, c=color, edgecolor='white', linewidth=.3, alpha=.9, label=label)
    ax.axhline(0, c=BLACK, lw=.6); ax.axvline(.3, c=GREY, ls='--', lw=.6)
    ax.set(xlim=(0, 1.02), ylim=(-5.5, 2.4), xticks=[0,.3,.5,.7,1], yticks=[-4,-2,0,2],
           xlabel='Maximum training-set similarity', ylabel='Δ absolute error (kcal mol$^{-1}$)')
    ax.legend(frameon=False, fontsize=6, loc='lower right', handletextpad=.3, labelspacing=.25)
    clean(ax)
    panel(f, 92, 2, 'b'); txt(f, 140, 2, 'Error within similarity bins', 7, ha='center')
    bx = axat(f, 106, 12, 70, 45)
    bins = ['<0.30', '0.30-0.50', '0.50-0.70', '>=0.70']; binsout = []
    for i, key in enumerate(bins):
        rows = [r for r in src if r['similarity_bin'] == key]
        s, u = [np.mean([float(r[col]) for r in rows]) for col in ['structure_absolute_error', 'full_absolute_error']]
        bx.plot([i,i], [s,u], c=GREY, lw=.8)
        bx.scatter(i,s,s=24,marker='s',facecolor='white',edgecolor=STRUCT,lw=.9,zorder=3)
        bx.scatter(i,u,s=24,c=FULL,edgecolor='white',lw=.3,zorder=4)
        bx.text(i,4.52,f'n = {len(rows)}',ha='center',fontsize=6)
        binsout.append({'similarity_bin':key,'n':len(rows),'structure_mae':s,'full_mae':u,'paired_difference':u-s})
    bx.set(xlim=(-.5,3.5),ylim=(0,4.9),yticks=[0,1,2,3,4],xticks=range(4),
           xticklabels=['<0.30','0.30–0.50','0.50–0.70','≥0.70'], ylabel='MAE (kcal mol$^{-1}$)')
    bx.tick_params(axis='x',labelsize=6.1)
    txt(f, 119, 63, '□ Structure only', 6.5, color=STRUCT); txt(f, 152, 63, '● Full 15', 6.5, color=FULL)
    clean(bx, False)
    panel(f, 1.5, 71, 'c'); txt(f, 8, 71, 'Low-similarity sensitivity analyses', 7)
    cx = axat(f, 57, 81, 117, 20)
    low = [r for r in src if r['similarity'] < .3]
    subsets = [('All low-similarity rows',low), ('Exclude speciation alerts',[r for r in low if r['speciation_alert']!='True']),
               ('Exclude PFAS study',[r for r in low if '10.1016/J.HAZL.2022.100070' not in r['source_dois'].upper()]),
               ('Exclude PFBHA study',[r for r in low if '10.1021/JE025545I' not in r['source_dois'].upper()])]
    sensitivity = []
    for i,(label,rows) in enumerate(subsets):
        value=np.mean([r['paired_difference'] for r in rows])
        cx.scatter(value,i,c=FULL,s=24,zorder=3)
        cx.text(value+.035,i,f'{value:.3f}',ha='left',va='center',fontsize=6.3)
        sensitivity.append({'subset':label,'n':len(rows),'paired_mean_difference':value})
    cx.axvline(0,c=BLACK,lw=.6);cx.set(xlim=(-1.8,.12),ylim=(3.6,-.6),xticks=[-1.5,-1,-.5,0],
        yticks=range(4),yticklabels=[f'{label} (n = {len(rows)})' for label,rows in subsets],
        xlabel='Mean full − structure absolute error (kcal mol$^{-1}$)')
    cx.tick_params(axis='y',labelsize=6.2,length=0);clean(cx,False)
    assert [r['n'] for r in binsout]==[35,103,74,8]
    assert [r['n'] for r in sensitivity]==[35,28,22,23]
    write('Source_Data_Supplementary_Figure_3a.csv',src)
    write('Source_Data_Supplementary_Figure_3b.csv',binsout)
    write('Source_Data_Supplementary_Figure_3c.csv',sensitivity)
    save(f,'Supplementary_Figure_3_historical_domain')


def published_comparators():
    rows=read(U/'Supplementary_Data_6_Endo_matched_comparators.csv')
    models=[('Full 15','solvai_prediction'),('COSMOtherm','cosmotherm_prediction'),
            ('LSER-IFSQSAR','lser_ifsqsar_prediction'),('OPERA direct','opera_direct_prediction'),
            ('OPERA ratio','opera_kow_koa_prediction'),('HenryWin bond','henrywin_bond_prediction'),
            ('HenryWin group','henrywin_group_prediction')]
    f=plate(115);txt(f,35,3,'Published comparators on the corrected primary PFAS structures',7)
    ax=axat(f,35,13,140,63);norm=Normalize(0,7);cmap=plt.get_cmap('YlGnBu').copy();cmap.set_bad('#EEEEEE')
    data=np.array([[abs(float(r[c])-float(r['experimental_kcal_mol'])) if r[c] else np.nan for _,c in models] for r in rows])
    ax.pcolormesh(np.arange(8)-.5,np.arange(10)-.5,np.ma.masked_invalid(data),norm=norm,cmap=cmap,edgecolors='white',linewidth=.4)
    exported=[]
    for i,r in enumerate(rows):
        for j,(label,col) in enumerate(models):
            v=data[i,j];ax.text(j,i,'NA' if np.isnan(v) else f'{v:.2f}',ha='center',va='center',fontsize=6.5,color='white' if v>4 else BLACK)
            exported.append({'flexisol_row':r['flexisol_row'],'published_name':r['published_name'],'smiles':r['smiles'],'model':label,'prediction_kcal_mol':r[col],'experimental_kcal_mol':r['experimental_kcal_mol'],'absolute_error_kcal_mol':'' if np.isnan(v) else v,'source':'This work' if col=='solvai_prediction' else 'Endo 2023 SI Table S5'})
    ax.set(xlim=(-.5,6.5),ylim=(8.5,-.5),yticks=range(9),yticklabels=[r['published_name'] for r in rows],xticks=range(7),xticklabels=[x[0].replace(' ','\n',1) for x in models])
    ax.tick_params(length=0,labelsize=6.5,pad=4);ax.spines[:].set_visible(False)
    ca=axat(f,48,97,112,3);cb=f.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),cax=ca,orientation='horizontal',ticks=[0,1,2,3,4,5,6,7]);cb.solids.set_rasterized(False);cb.solids.set_edgecolor('face');cb.outline.set_linewidth(.4);cb.ax.tick_params(labelsize=6.5,length=2)
    txt(f,104,107,'Absolute error (kcal mol$^{-1}$)',7,ha='center')
    write('Source_Data_Supplementary_Figure_2.csv',exported);save(f,'Supplementary_Figure_2_published_comparators')


if __name__ == '__main__':
    controls();historical();published_comparators()
    print('Built three supplementary vector plates and five Source Data files.')
