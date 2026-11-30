import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test E (rule in the work log, 19/11/2026): magnitude of the shift in MBNL exons versus alternative control exons.
# usage: python signature_vs_control_exons.py > test_e.log
import sys, json, os, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''; EV = pd.read_csv(D + 'logan_events/events.csv', dtype={'id': str}).set_index('id'); B = list(EV.index[EV.gruppo == 'panB']); C = list(EV.index[EV.gruppo == 'ctrl'])
def somma(runs, chiavi, cart):
    i = np.zeros(len(chiavi)); k = np.zeros(len(chiavi))
    for r in runs:
        f = D + f'{cart}/{r}.json'
        if not os.path.exists(f): return None
        q = json.load(open(f))
        if 'errore' in q: return None
        i += [q[c][0] for c in chiavi]; k += [q[c][1] for c in chiavi]
    return i, k
def amp(a, b):
    if a is None or b is None: return np.nan, 0
    ok = (a[0] + a[1] >= 10) & (b[0] + b[1] >= 10); d = np.abs(a[0][ok] / (a[0][ok] + a[1][ok]) - b[0][ok] / (b[0][ok] + b[1][ok])); return (float(np.median(d)) if ok.sum() >= 8 else np.nan), int(ok.sum())
R = []
for nome, f, lato1 in [('Ewing', 'ewing_groups.csv', 'perdita'), ('DSRCT', 'dsrct/groups.csv', None)]:
    G = pd.read_csv(D + f)
    for (st, cf), g in G.groupby(['studio', 'confronto'], sort=False):
        l1 = [x for x in g.lato.unique() if x != 'controllo'][0]; tipo = g.tipo.iloc[0] if 'tipo' in g else 'perdita'; t = list(g[g.lato == l1].run); c = list(g[g.lato == 'controllo'].run); P32 = [str(n) for n in range(32)]
        a1, n1 = amp(somma(t, P32, 'logan'), somma(c, P32, 'logan')); a2, n2 = amp(somma(t, B, 'logan_events'), somma(c, B, 'logan_events')); a0, n0 = amp(somma(t, C, 'logan_events'), somma(c, C, 'logan_events'))
        R.append(dict(tumore=nome, tipo=tipo, confronto=(st + ' ' + cf)[:42], pannello=a1, n1=n1, secondo=a2, n2=n2, controlli=a0, n0=n0))
R = pd.DataFrame(R).dropna(subset=['controlli']); R['rapporto'] = R.pannello / R.controlli; R['rapporto2'] = R.secondo / R.controlli; pd.set_option('display.width', 220); print(R.round(3).to_string(index=False)); R.to_csv(D + 'signature_vs_control_exons.csv', index=False)
for nome, q, soglia in [('Ewing spento', R[R.tumore == 'Ewing'], 11), ('DSRCT spento', R[(R.tumore == 'DSRCT') & (R.tipo == 'perdita')], 6), ('DSRCT acceso', R[(R.tumore == 'DSRCT') & (R.tipo != 'perdita')], 5)]:
    print(f'\n{nome} ({len(q)}): ampiezza mediana pannello {q.pannello.median():.3f}, secondo {q.secondo.median():.3f}, controlli {q.controlli.median():.3f} | rapporto mediano {q.rapporto.median():.2f} (secondo pannello {q.rapporto2.median():.2f}) | rapporto >= 2 in {int((q.rapporto >= 2).sum())} su {len(q)} (secondo: {int((q.rapporto2 >= 2).sum())})')
