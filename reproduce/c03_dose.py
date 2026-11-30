# Basic calculations used by the following blocks (the numbers are checked there).
TITOLO = 'Dose and effect: fusion transcript measured directly in the Ewing sarcoma and DSRCT experiments in culture'
MISURE = ['python ewing_dose_measure.py', 'python dsrct_dose_measure.py']
COMANDI = ['python ewing_dose_effect.py > results/dose.log', 'python dsrct_dose_effect.py > results/dsrct_dose.log']
DATI = ('Stored measurements of the fusion transcript, made from the Logan unitigs: 115 runs of the Ewing sarcoma experiments and of the CCLE cell lines '
        '(fusion_rna/dose/) and 65 runs of the DSRCT experiments (dsrct_fusion_rna/colt/). With --from-scratch they are made again by ewing_dose_measure.py and '
        'dsrct_dose_measure.py (unitigs in groups c01 and c03 of the data list). Groups of samples, shift of the signature and MBNL changes come from stored '
        'tables (ewing_groups.csv, ewing14/result_comparisons.csv, ccle_scores.csv, dsrct/groups.csv, dsrct/mbnl.csv)')
def numeri(): return {}
