# Basic calculations used by the following blocks (the numbers are checked there).
TITOLO = 'Loss of STAG2 in Ewing sarcoma cells: program of the fusion and MBNL2 (the fusion itself is not silenced)'
COMANDI = ['python stag2_experiments.py > results/stag.log']
DATI = ('ARCHS4 v2.6 gene counts and sample descriptions (group base; the table of the descriptions, nat/archs4_meta.parquet, is made by a preparation): '
        'GSE116495, GSE132966, GSE267223, GSE150783 (cells with and without STAG2) and GSE171948 (29 Ewing sarcoma cell lines). Target genes of the fusion from '
        'ewing14/signature_ewing.json')
def numeri(): return {}
