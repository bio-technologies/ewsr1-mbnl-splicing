# Basic calculations used by the following blocks (the numbers are checked there).
TITOLO = 'Insulin receptor exon 11 (isoform A): Ewing sarcoma and DSRCT in culture, DSRCT patient tumors'
MISURE = ['python logan_events_measure.py']
COMANDI = ['python insr_exon11_evaluate.py w1 > insr_w1.log', 'python insr_exon11_evaluate.py w2 > insr_w2.log', 'python insr_exon11_evaluate.py w3 > insr_w3.log']
DATI = ('Stored measurements of exon 11 of the insulin receptor, made from the Logan unitigs (logan_events/: 293 runs, of which 104 of the Ewing sarcoma '
        'experiments, 65 of the DSRCT experiments, 124 of the 57 DSRCT patient tumors and five normal tissues; with --from-scratch logan_events_measure.py makes '
        'them again; unitigs in groups c01 and c09). Gene counts of the authors of GEO GSE264741 (dsrct_tumors/matrix.txt.gz) and run table from ENA '
        '(dsrct_tumors/ena.tsv)')
def numeri(): return {}
