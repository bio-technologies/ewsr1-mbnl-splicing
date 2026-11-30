# Basic calculations used by the following blocks (the numbers are checked there).
TITOLO = 'Calibration on the MBNL1 dose curve and fraction of the shift explained by the amount of MBNL1'
MISURE = ['python logan_psi5.py SRR22906069 SRR22906068 SRR22906067 SRR22906066 SRR22906065 SRR22906064 SRR22906063 SRR22906062 SRR22906061 SRR22906060 SRR22906059 '
 'SRR22906058 SRR22906057 SRR22906056 SRR22906055 SRR22906054 SRR22906053 SRR22906052',
 'python logan_events_measure.py']
COMANDI = ['python calibration_rmats.py > results/calibration_rmats.log',
 'python calibration_dose_curve.py > results/calibration.log',
 'python calibration_saturation.py > results/saturation.log',
 'python calibration_explained_fraction.py > results/calibration_fraction.log',
 'python calibration_second_panel.py > results/second_panel.log']
DATI = ('GEO GSE221838 (MBNL1 induced at six doses in HEK293 cells): rMATS tables of the authors (results/cal_rmats/, group geo of the data list) and the 18 '
        'runs measured from the Logan unitigs (logan_calibration/; unitigs in group c02). Stored tables of this repository: the signature in the archive '
        '(signature_results.pkl, archive_mbnl_changes.csv, known_mbnl_loss.csv), the second set of exons (logan_events/, signature_all_exons.parquet), the '
        'shift and the MBNL1 change of the 22 experiments in culture (ewing14/result_comparisons.csv, dsrct/mbnl.csv)')
def numeri(): return {}
