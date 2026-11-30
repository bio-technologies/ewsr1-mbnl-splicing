# Basic calculations used by the following blocks (the numbers are checked there).
TITOLO = 'Single cells: tumor cells with the fusion almost silent (tumors grown in mice, single-nucleus atlas, DSRCT patient samples)'
MISURE = ['python fusion_low_cells.py ewing ES',
 'python fusion_low_cells.py dsrct DSRCT',
 'python fusion_low_cells.py ewing OS',
 'python fusion_low_cells.py curie',
 'python fusion_low_cells.py sj ewing EWS',
 'python fusion_low_cells.py sj dsrct DSRCT',
 'python fusion_low_cells.py sj ewing OS',
 'python fusion_low_cells.py esito_sj > single_nucleus_atlas/q_result.log',
 'python fusion_low_cells.py gr',
 'python fusion_low_cells.py esito_gr > dsrct_cohorts/q_gr_result.log']
COMANDI = ['python fusion_low_cells.py esito > dsrct_cohorts/q_result.log']
DATI = ('Single-cell and single-nucleus count matrices from GEO, in the data list as sources (group geo): GSE200529 (tumors of patients grown in mice, '
        'dsrct_cohorts/mda_pdx/), GSE130024 (tumors grown in mice, curie_pdx/), GSE293805 (single-nucleus atlas, single_nucleus_atlas/mtx/; samples in '
        'single_nucleus_atlas/samples.tsv), GSE263521 (DSRCT patient samples, dsrct_cohorts/gr_sc/). The command reads the stored results of each sample '
        '(dsrct_cohorts/q_ewing_ES.json, dsrct_cohorts/q_dsrct_DSRCT.json, dsrct_cohorts/q_ewing_OS.json) and the gene lengths (GENCODE 23, group espr); with '
        '--from-scratch the samples are measured again from the matrices')
def numeri(): return {}
