import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Confirmation of candidate 2 (EWS-FLI1): measurement from Logan and verdict according to the rule written in the work log.
import sys, json, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from scipy import stats
sys.path.insert(0, RADICE[:-1]); sys.stdout.reconfigure(encoding='utf-8')
import logan_psi as L
D = RADICE + ''; G = pd.read_csv(D + 'ewing_groups.csv'); P = L.P; seg = P.segno.values; n_ev = len(P)
with ThreadPoolExecutor(4) as ex: R = dict(zip(G.run, ex.map(L.quantifica, G.run)))
print('run con errore:', [r for r, q in R.items() if 'errore' in q])
def somma(runs):
    i = np.zeros(n_ev); s = np.zeros(n_ev)
    for r in runs:
        q = R[r]
        if 'errore' in q: continue
        for n in range(n_ev): i[n] += q[str(n)][0]; s[n] += q[str(n)][1]
    return i, s
out = []
for (st, lab, nome), g in G.groupby(['studio', 'lab', 'confronto'], sort=False):
    ti, ts = somma(g[g.lato == 'perdita'].run); ci, cs = somma(g[g.lato == 'controllo'].run)
    ok = (ti + ts >= 10) & (ci + cs >= 10); n = int(ok.sum()); npd, nc = int((g.lato == 'perdita').sum()), int((g.lato == 'controllo').sum())
    if n < 10: out.append((st, lab, nome, n, np.nan, np.nan, np.nan, npd, nc)); continue
    d = ti[ok] / (ti[ok] + ts[ok]) - ci[ok] / (ci[ok] + cs[ok]); o = d * seg[ok]; T = o.mean() / (o.std(ddof=1) / np.sqrt(n))
    r = np.abs(P.dKD.values[ok]) * seg[ok]; S = (d * r).sum() / (r ** 2).sum()
    out.append((st, lab, nome, n, T, S, stats.t.cdf(T, n - 1), npd, nc))
O = pd.DataFrame(out, columns=['studio', 'lab', 'confronto', 'eventi', 'T', 'S', 'p_neg', 'n_perdita', 'n_ctrl'])
print(O.round(3).to_string(index=False))
v = O[O['T'].notna()].copy(); v['z'] = stats.norm.ppf(v.p_neg.clip(1e-12, 1 - 1e-12))
zc = v.z.sum() / np.sqrt(len(v)); zs = v.groupby('studio').z.mean(); zst = zs.sum() / np.sqrt(len(zs)); zl = v.groupby('lab').z.mean()
a = stats.norm.cdf(zc) < .01; b = (v['T'] < 0).mean() >= .7; c = len(v) >= 3 and v.studio.nunique() >= 3; d_ = v.S.median() <= -.25
print(f"\nconfronti valutabili {len(v)} da {v.studio.nunique()} studi | negativi {int((v['T'] < 0).sum())} ({(v['T'] < 0).mean():.0%}) | S mediano {v.S.median():+.2f}")
print(f"z combinato sui confronti {zc:+.2f} (p {stats.norm.cdf(zc):.2g}) | per studio (uno z per studio) {zst:+.2f} (p {stats.norm.cdf(zst):.2g}) | studi negativi {int((zs < 0).sum())} su {len(zs)}")
print('per laboratorio (z medio):', {k: round(float(x), 2) for k, x in zl.items()})
print(f"condizioni: (a) z combinato p<0,01: {a} | (b) >=70% negativi: {b} | (c) >=3 confronti da >=3 studi: {c} | (d) S mediano <= -0,25: {d_}")
print('ESITO:', 'CONFERMATA' if (a and b and c and d_) else 'NON CONFERMATA')
json.dump({'tabella': O.to_dict('records'), 'z_confronti': float(zc), 'z_studi': float(zst), 'confermata': bool(a and b and c and d_)}, open(D + 'ew_result.json', 'w'), indent=1, default=float)
