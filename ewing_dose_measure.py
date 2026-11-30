import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test DOSE: EWSR1-FLI1/ERG junctions and normal junctions (fusion_rna/targets.json) from the Logan unitigs, in the runs of the 14
# experiments on Ewing sarcoma cells in culture (ewing_groups.csv) and in the 11 Ewing sarcoma lines of the CCLE (ccle_scores.csv).
# Results in fusion_rna/dose/<run>.json, read by ewing_dose_effect.py. A measurement that is already stored is not made again, except with FMS_FROM_SCRATCH.
# usage: python ewing_dose_measure.py [processes]
import sys, json, pandas as pd
from concurrent.futures import ThreadPoolExecutor
D = RADICE; sys.path.insert(0, D[:-1]); sys.stdout.reconfigure(encoding='utf-8'); import logan_km
L = logan_km.Lettore(json.load(open(D + 'fusion_rna/targets.json'))); _os.makedirs(D + 'fusion_rna/dose', exist_ok=True)
C = pd.read_csv(D + 'ccle_scores.csv'); C = C[C.malattia.astype(str).str.contains('Ewing', case=False)]
runs = list(dict.fromkeys(list(pd.read_csv(D + 'ewing_groups.csv').run) + list(C.external_id)))
def uno(r): q = L.quantifica(r, D + 'fusion_rna/dose'); return r, q.get('errore') or 'ok'
print('corse', len(runs), flush=True); err = 0
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as ex:
    for r, e in ex.map(uno, runs): print(r, e, flush=True); err += e != 'ok'
print('FINITO', len(runs), '| corse con errore:', err, flush=True); sys.exit(1 if err else 0)
