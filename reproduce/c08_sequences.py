# Basic calculations used by the following blocks (the numbers are checked there).
TITOLO = 'Sequence motifs around the exons that shift when the fusion is silenced (YGCY, GCATG): experiments up to 2019 and cell lines other than A673'
MISURE = ['python logan_psi4.py 4 logan_all_exons/runs_nonA673.csv']
COMANDI = ['python motifs_archive.py > test_mot.log', 'python motifs_other_lines.py > test_mot2.log']
DATI = ('Human genome hg38 (UCSC, genomi/hg38.2bit, group base). Experiments up to 2019: recount3 junction files of the silencing studies (r3/, group r3), with '
        'the comparisons of contrasts.pkl. Cell lines other than A673: stored measurements of all the cassette exons in 44 runs, made from the Logan unitigs '
        '(logan_all_exons/; with --from-scratch logan_psi4.py makes them again; unitigs in group c01). Cassette exons from signature_all_exons.parquet')
def numeri(): return {}
