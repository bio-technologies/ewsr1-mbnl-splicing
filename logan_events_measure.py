import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Measures from Logan the events of logan_events/events.csv in: Ewing sarcoma (14 experiments), DSRCT in culture, DSRCT tumors (293 runs); results in logan_events/<run>.json.
# A measurement that is already stored is not made again, except with FMS_FROM_SCRATCH. usage: python logan_events_measure.py [part n_parts]   (without arguments: all the runs)
import sys, time, pandas as pd
sys.path.insert(0, RADICE[:-1]); sys.stdout.reconfigure(encoding='utf-8')
import logan_psi2 as L
D = RADICE + ''; part, npart = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (0, 1)
runs = list(dict.fromkeys(list(pd.read_csv(D + 'ewing_groups.csv').run) + list(pd.read_csv(D + 'dsrct/groups.csv').run)
                           + ['SRR%d' % i for i in range(28789137, 28789261)]))      # the 124 runs of the 57 DSRCT tumors (GSE264741), as in block c09
miei = [r for i, r in enumerate(runs) if i % npart == part]
err = 0
for r in miei:
    t = time.time(); q = L.quantifica(r); err += 'errore' in q
    print(r, 'ERRORE ' + str(q.get('errore')) if 'errore' in q else '%.0f MB %.0f s INSR %.1f/%.1f' % (q['byte'] / 1e6, time.time() - t, *q['INSR11']), flush=True)
print('FINITO', part, '| corse', len(miei), '| corse con errore:', err); sys.exit(1 if err else 0)
