import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test AUT-b: exons of MBNL1 and MBNL2 of logan_mbnl2_exon/events.csv, measured from the Logan unitigs (logan_psi6.quantifica) in the runs
# of the experiments on Ewing sarcoma (ewing_groups.csv) and on DSRCT (dsrct/groups.csv), and in the 18 samples of the MBNL1 dose curve
# (GSE221838, results/calibration_samples.json). Results in logan_mbnl2_exon/<run>.json.
# A measurement that is already stored is not made again, except with FMS_FROM_SCRATCH. usage: python logan_mbnl2_exon_measure.py [processes]
import sys, json, pandas as pd
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, RADICE[:-1]); sys.stdout.reconfigure(encoding='utf-8')
import logan_psi6 as L
runs = list(dict.fromkeys(list(pd.read_csv(RADICE + 'ewing_groups.csv').run) + list(pd.read_csv(RADICE + 'dsrct/groups.csv').run)
                           + [x['run'] for x in json.load(open(RADICE + 'results/calibration_samples.json'))]))
def uno(r): q = L.quantifica(r); return r, ('ERRORE ' + str(q['errore'])) if 'errore' in q else '%.0f MB' % (q['byte'] / 1e6)
print('corse', len(runs), flush=True); err = 0
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as ex:
    for r, e in ex.map(uno, runs): print(r, e, flush=True); err += e.startswith('ERRORE')
print('FINITO', len(runs), '| corse con errore:', err, flush=True); sys.exit(1 if err else 0)
