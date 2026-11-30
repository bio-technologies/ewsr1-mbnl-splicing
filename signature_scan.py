import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Pilot 22b, step 2: Snaptron counts for the events of the panel and statistic for every comparison.
# usage: python signature_scan.py <panel.csv> <output prefix>
import sys, os, csv, io, json, time, urllib.request, numpy as np, pandas as pd
from concurrent.futures import ThreadPoolExecutor
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); csv.field_size_limit(10**9)
D = RADICE + ''; B = 'https://snaptron.cs.jhu.edu/srav3h/snaptron?'
P = pd.read_csv(D + sys.argv[1]); pref = sys.argv[2]
M = pd.read_parquet(D + 'meta.parquet'); ridx = {r: i for i, r in enumerate(M.rail_id.values)}; N = len(M)
os.makedirs(D + 'jx', exist_ok=True)
def prendi(ch, a, b, sd):
    f = D + f'jx/{ch}_{a}_{b}.tsv'
    if not os.path.exists(f):
        for k in range(5):
            try:
                t = urllib.request.urlopen(B + f'regions={ch}:{a}-{b}&exact=1', timeout=300).read(); open(f, 'wb').write(t); break
            except Exception as e: time.sleep(3 + 3 * k)
        else: return np.zeros(N, np.float32)
    v = np.zeros(N, np.float32)
    rows = list(csv.reader(open(f, encoding='utf-8'), delimiter='\t'))
    if len(rows) < 2: return v
    h = {c: j for j, c in enumerate(rows[0])}
    for r in rows[1:]:
        if r[h['strand']] != sd or int(r[h['start']]) != a or int(r[h['end']]) != b: continue
        for x in r[h['samples']].strip(',').split(','):
            s, c = x.split(':'); j = ridx.get(s)
            if j is not None: v[j] += int(c)
    return v
jobs = []
for r in P.itertuples(): jobs += [(r.chr, r.a, r.b, r.strand), (r.chr, r.c, r.d, r.strand), (r.chr, r.a, r.d, r.strand)]
with ThreadPoolExecutor(4) as ex: R = list(ex.map(lambda j: prendi(*j), jobs))
INC = np.stack([(R[3 * i] + R[3 * i + 1]) / 2 for i in range(len(P))]); SK = np.stack([R[3 * i + 2] for i in range(len(P))])
tot = INC + SK; print('eventi', len(P), '| campioni con almeno 10 eventi valutabili (>=15 letture):', int(((tot >= 15).sum(0) >= 10).sum()), 'su', N)
np.save(D + pref + '_inc.npy', INC); np.save(D + pref + '_sk.npy', SK)
seg = P.segno.values.astype(float); r = np.abs(P.dKD.values) * seg                       # direction "loss of MBNL", size from the silencing
loc = sorted(P.locus.unique()); meta_a = P.locus.map({l: i % 2 == 0 for i, l in enumerate(loc)}).values
C = pd.read_pickle(D + 'contrasts.pkl'); C = C[~C.study.isin(['SRP089788', 'SRP019989'])]
out = []
def tt(o):
    n = len(o)
    if n < 3: return np.nan
    s = o.std(ddof=1); return o.mean() / (s / np.sqrt(n)) if s > 0 else np.nan
for i, c in zip(C.index, C.itertuples()):
    it = [ridx[x] for x in c.ids_t if x in ridx]; ic = [ridx[x] for x in c.ids_c if x in ridx]
    a_i = INC[:, it].sum(1); a_s = SK[:, it].sum(1); b_i = INC[:, ic].sum(1); b_s = SK[:, ic].sum(1)
    ok = (a_i + a_s >= 20) & (b_i + b_s >= 20); n = int(ok.sum())
    if n < 10: continue
    d = a_i[ok] / (a_i[ok] + a_s[ok]) - b_i[ok] / (b_i[ok] + b_s[ok]); o = d * seg[ok]
    T = tt(o); S = float((d * r[ok]).sum() / (r[ok] ** 2).sum())
    ha = meta_a[ok]; Ta = tt(o[ha]) if ha.sum() >= 5 else np.nan; Tb = tt(o[~ha]) if (~ha).sum() >= 5 else np.nan
    out.append((i, n, T, S, Ta, Tb, float(np.mean(o > 0))))
O = pd.DataFrame(out, columns=['idx', 'n_ev', 'T', 'S', 'Ta', 'Tb', 'quota_concordi']).set_index('idx')
O['p'] = 2 * stats.t.sf(np.abs(O['T']), O.n_ev - 1); O = O[O.p.notna()]
o = np.argsort(O.p.values); q = np.empty(len(O)); q[o] = np.minimum.accumulate((O.p.values[o] * len(O) / np.arange(1, len(O) + 1))[::-1])[::-1]; O['q'] = q
O = O.join(C[['study', 'modo', 'chiavi', 'tessuto', 'orientato', 'trattato', 'controllo', 'nt', 'nc']])
O.to_pickle(D + pref + '_results.pkl')
print('confronti valutabili', len(O), 'in', O.study.nunique(), 'studi | q<0,05:', int((O.q < .05).sum()), f'({(O.q < .05).mean():.2%})', '| q<0,05 non di tessuto:', int(((O.q < .05) & ~O.tessuto).sum()))
