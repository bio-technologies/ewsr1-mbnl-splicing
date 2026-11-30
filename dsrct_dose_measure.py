import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test DOSE-D: EWSR1-WT1 junctions from Logan in the DSRCT samples in culture; results in dsrct_fusion_rna/colt/<run>.json.
# A measurement that is already stored is not made again, except with FMS_FROM_SCRATCH. usage: python dsrct_dose_measure.py
import sys, json, os, pandas as pd
from concurrent.futures import ThreadPoolExecutor
D = RADICE + ''; sys.path.insert(0, D); sys.stdout.reconfigure(encoding='utf-8'); import logan_km
L = logan_km.Lettore(json.load(open(D + 'dsrct_fusion_rna/targets.json'))); G = pd.read_csv(D + 'dsrct/groups.csv'); os.makedirs(D + 'dsrct_fusion_rna/colt', exist_ok=True)
runs = sorted(set(G[[c for c in G.columns if c.lower() in ('run', 'run_accession')][0]]))
def uno(r): q = L.quantifica(r, D + 'dsrct_fusion_rna/colt'); print(r, q.get('errore') or 'ok', flush=True); return 'errore' in q
with ThreadPoolExecutor(6) as ex: err = sum(ex.map(uno, runs))
print('FINITO', len(runs), '| corse con errore:', err); sys.exit(1 if err else 0)
