# Block 27 (version 12): the figures of the manuscript, remade in R from the stored tables, and the supplementary tables.
# Figures of version 12: fig121 (study design, figure_study_design.R), fig51 (the signature measures MBNL, figure_signature_validation.R), fig112 and fig113 (fusion silenced;
# other fusions, figure_fusion_silencing.R), fig22, fig23, fig24 (MBNL; tumors; all genes, figure_mbnl_and_tumors.R), fig26 (master regulators, figure_master_regulators.R), fig25 (survival,
# Figure S1, survival_median_split.R). figure_signature_validation.R and figure_mbnl_and_tumors.R also draw fig52, fig53 and fig21, of earlier drafts: they are not in version 12.
# The checks read again the tables of the figures (paper/figR) and the networks of the regulators (master_regulators/mra_*.tsv, block c18), and compare the numbers
# written in the captions and inside the figures. The images (paper/fig*_en.pdf and .png) are made by the commands and are not checked byte by byte:
# the PDF files contain the date on which they were written.
# Supplementary tables: supplementary_tables.py remakes paper/supplementary_tables.xlsx (Tables S1, S2, S3, S6, S7 and S8) and
# paper/supplementary_table_s8.tsv from the stored results of the other blocks. The xlsx file contains the date on which it was written:
# the checks read Table S8 again from the tsv file.
import os, json, pandas as pd
from scipy.stats import spearmanr
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
TITOLO = 'Manuscript: the figures, remade in R from the stored tables of the other blocks, and the supplementary tables'
DATI = ('as the blocks whose results it takes (no new data): tables of the figures in paper/figR, made by figure_data_signature.py, figure_data.py and '
        'figure_data_all_experiments.py; networks of the splicing regulators in master_regulators/mra_*.tsv (block c18); supplementary tables from the stored '
        'results of the other blocks')
COMANDI = ['python figure_data_signature.py > paper/figR5_data.log', 'python figure_data.py > paper/figR_data.log', 'python figure_data_all_experiments.py > paper/figR11_data.log',
           'Rscript figure_study_design.R', 'Rscript figure_signature_validation.R', 'Rscript figure_fusion_silencing.R', 'Rscript figure_mbnl_and_tumors.R', 'Rscript figure_master_regulators.R', 'Rscript survival_median_split.R > master_regulators/survival_runs.out',
           'python supplementary_tables.py > paper/supplementary_tables.log']
def numeri():
    N = {}; F = BASE + 'paper/figR/'
    # Figure 2 of version 12 (fig51): the signature measures MBNL
    x = pd.read_csv(F + 'known.csv'); N['fig51 A: esperimenti con perdita di MBNL'] = (len(x), 14, 0)
    d = pd.read_csv(F + 'doses18.csv'); N['fig51 B: campioni'] = (len(d), 18, 0); N['fig51 B: dosi'] = (d.dose.nunique(), 6, 0)
    N['fig51 B: repliche per dose'] = (int(d.groupby('dose').size().min()), 3, 0)
    s = pd.read_csv(F + 'specificity.csv'); g = s.groupby('ordine').size()
    N['fig51 C: esoni della firma misurati'] = (int(g.loc[1]), 29, 0); N['fig51 C: altri esoni che rispondono a MBNL'] = (int(g.loc[2]), 49, 0)
    N['fig51 C: esoni di controllo'] = (int(g.loc[3]), 1105, 0)
    # Figure 3 (fig112): fusion silenced, lost by itself or expressed
    a = pd.read_csv(F + 'asse11.csv'); n = a.groupby('ordine').size()
    for o, k, v in ((1, 'Ewing, fusione spenta, dal 2020', 37), (2, 'Ewing, fusione spenta, fino al 2019', 10), (3, 'Ewing, fusione persa da sola (cloni)', 2),
                    (4, 'DSRCT, fusione spenta', 8), (5, 'EWSR1::WT1 espressa in cellule mesoteliali', 6), (6, 'EWSR1::FLI1 espressa in cellule che non la hanno', 9)):
        N['fig112 A: ' + k] = (int(n.loc[o]), v, 0)
    q = pd.read_csv(F + 'dose11.csv'); N['fig112 B: esperimenti sul sarcoma di Ewing'] = (int((q.tumore == 'Ewing').sum()), 47, 0)
    N['fig112 B: esperimenti sul DSRCT'] = (int((q.tumore == 'DSRCT').sum()), 8, 0)
    # Figure 4 (fig113): the other fusions; number of experiments and median (vertical bar) per row
    f = pd.read_csv(F + 'specificity_fus11.csv'); g = f.groupby('ordine').S
    for o, (k, nn, med) in enumerate((('fusioni di EWSR1, sarcoma di Ewing', 47, -0.50), ('EWSR1::WT1, DSRCT', 8, -0.40), ('EWSR1::ATF1', 2, -0.39),
                                       ('ASPSCR1::TFE3', 6, -0.09), ('PAX3::FOXO1', 9, -0.21), ('SS18::SSX', 6, -0.27), ('FUS::DDIT3', 4, -0.04),
                                       ('RUNX1::RUNX1T1', 9, -0.13), ('PML::RARA', 2, -0.47), ('KMT2A::AFF1', 1, -0.01), ('TMPRSS2::ERG', 4, 0.07),
                                       ('linee senza fusione, stessa guida', 2, -0.03)), start=1):
        N['fig113: %s, esperimenti' % k] = (int(g.size().loc[o]), nn, 0); N['fig113: %s, mediana di S' % k] = (g.median().loc[o], med, 2)
    # Figure 5 (fig22): MBNL1 and MBNL2; calibration
    m = pd.read_csv(F + 'mbnl.csv'); n = m[m.gene == 'MBNL2'].groupby('ordine').size()
    for o, k, v in ((1, 'Ewing, RNA-seq', 14), (2, 'Ewing, linee dell\'atlante (microarray)', 16), (3, 'DSRCT, fusione spenta', 8), (4, 'cellule mesoteliali, fusione espressa', 6)):
        N['fig22 A: ' + k] = (int(n.loc[o]), v, 0)
    N['fig22 B: dosi indotte'] = (len(pd.read_csv(F + 'tar_doses.csv')), 5, 0)
    N['fig22 B: pendenza della taratura'] = (float(pd.read_csv(F + 'tar_par.csv').k.iloc[0]), -0.59, 2)
    t = pd.read_csv(F + 'tar_comparisons.csv').groupby('gruppo').quota_spiegata.median()
    N['fig22 B: quota spiegata da MBNL1, Ewing (percento)'] = (100 * t.loc['Ewing'], 28, 0); N['fig22 B: quota spiegata da MBNL1, DSRCT (percento)'] = (100 * t.loc['DSRCT'], 85, 0)
    # Figure 6 (fig26): networks of the splicing regulators (corto); position of MBNL1, MBNL2 and CELF1 written in the figure
    for k, (nn, p1, p2, p3) in (('Ewing_spento', (414, 4, 26, 143)), ('DSRCT_spento', (422, 1, 2, 416)), ('DSRCT_acceso', (422, 422, 421, 16))):
        T = pd.read_csv(BASE + 'master_regulators/mra_' + k + '.tsv', sep='\t').sort_values('z', ascending=False).reset_index(drop=True)
        N['fig26 %s: regolatori con una rete' % k] = (len(T), nn, 0)
        for gg, v in (('MBNL1', p1), ('MBNL2', p2), ('CELF1', p3)): N['fig26 %s: posizione di %s' % (k, gg)] = (int(T.index[T.regolatore == gg][0]) + 1, v, 0)
    # Figure 7 (fig23): signature score against MBNL1 in five collections of tumors
    x = pd.read_csv(F + 'tumors.csv')
    for o, k, nn, r in ((1, 'tumori DSRCT', 57, -0.74), (2, 'biopsie di sarcoma di Ewing', 13, -0.62), (3, 'rabdomiosarcomi', 17, -0.70),
                        (4, 'sarcomi pediatrici nel topo', 37, -0.88), (5, 'sarcomi degli adulti (TCGA)', 224, -0.73)):
        v = x[x.ordine == o]; N['fig23 %s: campioni' % k] = (len(v), nn, 0); N['fig23 %s: rho' % k] = (spearmanr(v.MBNL1, v.punteggio)[0], r, 2)
    # Figure 8 (fig24): all genes against the score; position of MBNL1 and MBNL2 (from the gene with the most negative correlation)
    G = pd.read_csv(F + 'genes.csv', index_col=0)
    for c, k, nn, p1, p2 in (('A_DSRCT', 'tumori DSRCT', 15090, 14, 86), ('B_topo', 'sarcomi pediatrici nel topo', 15193, 1, 810),
                             ('C_TCGA', 'sarcomi degli adulti', 12094, 1, 426), ('D_linee', 'linee cellulari', 11480, 1, 965)):
        v = G[c].dropna(); r = v.rank(); N['fig24 %s: geni' % k] = (len(v), nn, 0)
        N['fig24 %s: posizione di MBNL1' % k] = (int(r.loc['MBNL1']), p1, 0); N['fig24 %s: posizione di MBNL2' % k] = (int(r.loc['MBNL2']), p2, 0)
    # Table S8: criteria written before the measurements and outcomes (read from the tsv file made by supplementary_tables.py)
    S8 = pd.read_csv(BASE + 'paper/supplementary_table_s8.tsv', sep='\t'); e = S8.Outcome.value_counts()
    N['Tabella S8: criteri scritti prima delle misure'] = (int((S8.Outcome != 'No criterion (descriptive)').sum()), 51, 0)
    N['Tabella S8: criteri rispettati'] = (int(e.get('Met', 0)), 32, 0)
    N['Tabella S8: criteri non rispettati'] = (int(e.get('Not met', 0)), 18, 0)
    N['Tabella S8: criteri rispettati in parte'] = (int(e.get('Met in part', 0)), 1, 0)
    return N
