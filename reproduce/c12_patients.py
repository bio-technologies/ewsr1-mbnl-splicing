# Basic calculations used by the following blocks (the numbers are checked there).
TITOLO = 'Patients: activity of the fusion against MBNL in the tumors (DSRCT and Ewing sarcoma, whole tumors and single cells); chemotherapy in DSRCT; survival in four Ewing sarcoma cohorts'
MISURE = ['python single_cell_fusion_activity.py stjude',
 'python single_cell_fusion_activity.py us',
 'python single_cell_fusion_activity.py gr',
 'python single_cell_fusion_activity.py esito > single_nucleus_atlas/v4.log',
 'python single_cell_fusion_activity.py ewing_sj',
 'python single_cell_fusion_activity.py ewing_co',
 'python single_cell_fusion_activity.py ewing_esito > single_nucleus_atlas/ewing4.log',
 'python reads_measure_signature.py trabectedin_biopsies trabectedin_biopsies/reads.tsv 4 1000000000000']
COMANDI = ['python survival_prepare_icgc_dedup.py',
 'python survival_prepare_icgc.py',
 'python dsrct_fusion_activity.py > dsrct_tumors/test_v.log',
 'python dsrct_second_cohort.py corretta > dsrct_cohorts/gr_bulk/test_v3b.log',
 'python dsrct_small_cohorts.py > dsrct_tumors/test_v_r16.log',
 'python ewing_fusion_activity.py > ewing14/test_ewing.log',
 'python dsrct_chemotherapy.py > results/chemotherapy.log',
 'Rscript survival_cox.R > survival/result.log',
 'Rscript survival_cox_icgc.R > survival/result_icgc.log']
DATI = ('DSRCT tumors: GEO GSE264741 (gene counts of the authors), GSE267805 (second cohort: gene table of the authors and sample descriptions), Treehouse '
        '25.01 and St. Jude Cloud (two small cohorts). Ewing sarcoma tumors, seven cohorts: GEO GSE17679, GSE63155 and GSE63156 (series matrices of GSE17679 '
        'and GSE63157, in survival/), GSE68776 (array/), ICGC BOCA-FR (open-access files, group icgc), Treehouse 25.01 (group treehouse), St. Jude Cloud '
        '(open-access counts, not distributed here: see SOURCES.md). Survival: the four cohorts with outcome (GSE17679, GSE63155, GSE63156, ICGC). With '
        '--from-scratch the single-cell analysis is made again from the GEO matrices: GSE293805, GSE310924 and GSE263521 for DSRCT, GSE293805 and GSE277083 for '
        'Ewing sarcoma (group geo, sources)')
def numeri(): return {}
