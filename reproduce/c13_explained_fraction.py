# Basic calculations used by the following blocks (the numbers are checked there).
TITOLO = 'Checks on the explained fraction: slopes in the archive, residual per exon, imprints of the splicing regulators, specificity of the signature'
MISURE = ['python imprints_all_regulators.py impronte', 'python logan_mbnl2_exon_measure.py']
COMANDI = ['python archive_slopes.py > results/estimate.log',
 'python residual_per_exon.py > results/residual.log',
 'python imprints_all_regulators.py valuta > results/imprints.log',
 'python signature_specificity.py > results/specificity.log']
DATI = ('Stored tables of the signature in the Snaptron archive (signature_results.pkl, archive_mbnl_changes.csv, contrasts.pkl, signature_all_exons.parquet). '
        'GEO GSE221838: rMATS tables of the authors (results/cal_rmats/, group geo). recount3 junction files (r3/, group r3): 17 studies for the residual per '
        'exon and 104 studies for the imprints of the splicing regulators; with --from-scratch the stored table of the imprints (results/imprints.parquet) is made '
        'again from them. Measurements of the MBNL2 exon made from the Logan unitigs (logan_mbnl2_exon/; with --from-scratch logan_mbnl2_exon_measure.py makes them '
        'again)')
def numeri(): return {}
