import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test APL: reading from Logan with the generic reader and apl/targets.json; results in apl/incoming/results/<run>.json.
# usage: python apl_measure.py (all the 523 runs of apl/groups.csv and apl/patients.csv) | python apl_measure.py <run> [run...] | python apl_measure.py @file [processes]
import sys, json, time
from concurrent.futures import ThreadPoolExecutor
sys.path.insert(0, RADICE[:-1]); sys.stdout.reconfigure(encoding='utf-8'); import logan_km
L = logan_km.Lettore(json.load(open(RADICE + 'apl/targets.json'))); _os.makedirs(RADICE + 'apl/incoming/results', exist_ok=True)
def uno(r):
    t = time.time(); q = L.quantifica(r, RADICE + 'apl/incoming/results'); return r, q.get('errore') or f"{q['byte'] / 1e6:.0f} MB, {time.time() - t:.0f} s, bersagli con segnale {len(q['c'])}"
if __name__ == '__main__':
    a = sys.argv[1:]; n = 4
    if not a:
        import pandas as pd
        R = list(dict.fromkeys(list(pd.read_csv(RADICE + 'apl/groups.csv').run) + list(pd.read_csv(RADICE + 'apl/patients.csv').run)))
    elif a[0].startswith('@'): R = [x.strip() for x in open(a[0][1:]) if x.strip()]; n = int(a[1]) if len(a) > 1 else 4
    else: R = a
    print('corse', len(R), flush=True); err = 0
    with ThreadPoolExecutor(n) as ex:
        for r, e in ex.map(uno, R): print(r, e, flush=True); err += ' MB, ' not in e
    print('FINITO | corse con errore:', err, flush=True); sys.exit(1 if err else 0)
