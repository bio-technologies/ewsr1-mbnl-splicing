# Basic calculations used by the following blocks (the numbers are checked there).
TITOLO = 'MBNL1 and MBNL2 expression when the fusion is silenced or expressed: first 14 Ewing sarcoma experiments, DSRCT, atlas of 18 Ewing sarcoma cell lines, degradable fusion protein'
COMANDI = ['python ewing14_mbnl_expression.py > ewing14/evaluate.log',
 'python dsrct_mbnl_expression.py > dsrct/mbnl.log',
 'python escla_mbnl_response.py > escla/result.log',
 'python degron_timecourse.py > degron/result.log']
DATI = ('ARCHS4 v2.6 gene counts (group base) for the first 14 Ewing sarcoma experiments (samples in ewing14/groups_gsm.csv; the count table ewing14/counts.npy '
        'is made by a preparation) and for the 14 DSRCT experiments (dsrct/groups.csv; GEO sample of each run in dsrct/alias.tsv, group ena). GEO GSE176190 '
        '(atlas of 18 Ewing sarcoma cell lines, microarray: series matrix and platform GPL23126, in escla/). GEO GSE291060 (degradable fusion protein: gene '
        'counts of the authors, in degron/)')
def numeri(): return {}
