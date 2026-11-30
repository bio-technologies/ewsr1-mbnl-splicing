# Basic calculations used by the following blocks (the numbers are checked there).
TITOLO = 'Signature exons against control exons; silencing of the other fusion oncogenes, with MBNL expression in the same experiments'
MISURE = ['python logan_events_measure.py']
COMANDI = ['python signature_vs_control_exons.py > test_e.log', 'python other_fusions_confirm.py valuta > other_fusions/confirm_evaluate.log', 'python other_fusions_mbnl_expression.py > other_fusions/mbnl.log']
DATI = ('Stored measurements made from the Logan unitigs: signature (logan/) and control exons (logan_events/) in the runs of the Ewing sarcoma and DSRCT '
        'experiments (unitigs in group c01), signature in the 168 runs of the experiments on the other fusion oncogenes (logan/; groups in '
        'other_fusions/groups.csv; unitigs in group c04; with --from-scratch these 168 runs are measured again). MBNL expression in the experiments on the other '
        'fusion oncogenes: ARCHS4 v2.6 gene counts (group base)')
def numeri(): return {}
