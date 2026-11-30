import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test ANA (rule in the work log, 29/11/2026, 08:26): do MYCN and MYC maintain the "MBNL-loss" splicing state?
# usage: python myc_mycn_archive.py elenco > myc_mycn/labels.txt ; (write myc_mycn/groups.csv from the texts alone) ; python myc_mycn_archive.py valuta > myc_mycn/result.log
import sys, re, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE; pd.set_option('display.width', 250)
O = pd.read_pickle(D + 'signature_results.pkl'); O = O[(O.orientato == 1) & ~O.tessuto].copy()
M = pd.read_parquet(D + 'meta.parquet'); tit = M.drop_duplicates('study').set_index('study').study_title.fillna(''); O['titolo'] = O.study.map(tit).fillna('')
if sys.argv[1] == 'elenco':
    for nome, rx in (('MYCN', r'MYCN|N[- ]?MYC'), ('MYC', r'(?<![A-Za-z-])c?[- ]?MYC(?!N|[A-Za-z])')):
        r = re.compile(rx, re.I); m = O.trattato.astype(str).str.contains(r) | O.controllo.astype(str).str.contains(r)
        q = O[m]; print(f'\n\n######## {nome}: {len(q)} confronti orientati in {q.study.nunique()} studi')
        for st, g in q.groupby('study', sort=False):
            print(f'\n## {st} | {str(tit.get(st, ""))[:110]}')
            for i, x in g.sort_values('nt', ascending=False).head(6).iterrows():
                print(f"   id {i} n={int(x.nt)}v{int(x.nc)} ev={int(x.n_ev)} | {str(x.trattato)[:80]} || {str(x.controllo)[:80]}")
    raise SystemExit
G = pd.read_csv(D + 'myc_mycn/groups.csv'); Lm = pd.read_csv(D + 'archive_mbnl_changes.csv')
print(Lm.columns.tolist()[:12])
R = G.join(O[['study', 'T', 'S', 'n_ev', 'nt', 'nc', 'trattato', 'controllo']], on='id')
k = [c for c in Lm.columns if c in ('id', 'idx', 'cid')]
if k: R = R.merge(Lm[[k[0], 'MBNL1', 'MBNL2']].rename(columns={k[0]: 'id'}), on='id', how='left')
else:
    Lm2 = Lm.set_index(Lm.columns[0]); R['MBNL1'] = R.id.map(Lm2.MBNL1) if 'MBNL1' in Lm2 else np.nan; R['MBNL2'] = R.id.map(Lm2.MBNL2) if 'MBNL2' in Lm2 else np.nan
for (gene, tipo), g in R.groupby(['gene', 'tipo']):
    print(f'\n== {gene}, {tipo}: {len(g)} confronti, {g.study.nunique()} studi')
    print(g[['study', 'linea', 'nt', 'nc', 'n_ev', 'T', 'S', 'MBNL1', 'MBNL2', 'trattato']].assign(trattato=g.trattato.astype(str).str[:50]).round(2).to_string(index=False))
    z = g.assign(z=stats.norm.ppf(np.clip(stats.t.cdf(g['T'], g.n_ev - 1), 1e-12, 1 - 1e-12))).groupby('study').z.mean(); Z = z.sum() / np.sqrt(len(z))
    print(f'   T<0 in {int((g["T"] < 0).sum())} su {len(g)} | S mediano {g.S.median():+.2f} | z per studio {Z:+.2f} (p a una coda verso il basso {stats.norm.cdf(Z):.4f}) | MBNL1 mediana {g.MBNL1.median():+.2f}, MBNL2 {g.MBNL2.median():+.2f}')
    if tipo == 'perdita': print('   VALE' if (len(g) >= 3 and g.study.nunique() >= 2 and stats.norm.cdf(Z) < .01 and (g['T'] < 0).mean() >= .7 and g.S.median() <= -.25) else '   non vale / insufficiente')
