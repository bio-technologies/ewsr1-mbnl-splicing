import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test ISOM (rule in the work log, 23:19 of 23/11/2026): the other MBNL1 isoforms (exons of 93, 204, 36, 95 bases) in the
# experiments with the fusion gene silenced, inside and outside A673. usage: python mbnl1_isoforms.py > results/isoforms.log
import sys, os, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE; pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
E = pd.read_csv(D + 'logan_mbnl2_exon/events.csv', dtype={'id': str})
ev = [i for i in E.id if i.startswith('MBNL1_')] + [i for i in E.id if i.startswith('MBNL2_')]
G = pd.read_csv(D + 'ewing_groups.csv')
Gd = pd.read_csv(D + 'dsrct/groups.csv')
DED = json.load(open(D + 'ew_result_dedup.json'))
C3 = pd.read_csv(D + 'results/calibration_fraction.csv')
print('colonne dei gruppi Ewing:', list(G.columns)); print('colonne cal3:', list(C3.columns))


def conta(runs, iid):
    a = b = 0.0
    for run in runs:
        f = D + f'logan_mbnl2_exon/{run}.json'
        if not os.path.exists(f): continue
        r = json.load(open(f))
        if 'errore' in r: continue
        inc, sk = r.get(iid, (0, 0)); a += inc; b += sk
    return a, b


def tabella(Gx, chiave, nome):
    R = []
    for k, g in Gx.groupby(chiave, sort=False):
        d = dict(zip(chiave, k)) if isinstance(k, tuple) else {chiave[0]: k}
        for iid in ev:
            a, b = conta(g[g.lato == 'perdita'].run, iid); c, e = conta(g[g.lato == 'controllo'].run, iid)
            d[iid] = a / (a + b) - c / (c + e) if a + b >= 10 and c + e >= 10 else np.nan
            d['ctrl_' + iid] = c / (c + e) if c + e >= 10 else np.nan
        R.append(d)
    return pd.DataFrame(R)


ch = [c for c in ('studio', 'confronto') if c in G.columns]
TE = tabella(G, ch, 'Ewing')
# the ASP14 duplicate (SRP300739) excluded, as in ewing_remove_duplicates.py
if 'confronto' in TE: TE = TE[~((TE.studio == 'SRP300739') & TE.confronto.str.contains('ASP14'))].reset_index(drop=True)
TE['a673'] = TE.confronto.str.contains('A673|ASP14')
print(f'\nEwing: {len(TE)} confronti, A673 {int(TE.a673.sum())}, altre linee {int((~TE.a673).sum())}')
print(TE[ch + ['a673'] + ev].round(3).to_string())
print('\ninclusione nei controlli (gene di fusione acceso), mediana:'); print(TE[['ctrl_' + i for i in ev]].median().round(3).to_string())


def riassunto(x):
    x = x.dropna()
    if len(x) == 0: return 'nessun confronto valutabile'
    m = x.median(); conc = (np.sign(x) == np.sign(m)).mean() if m != 0 else 0
    return f'valutabili {len(x)} | mediana {m:+.3f} | stesso segno {int(round(conc * len(x)))} su {len(x)}'


print('\n== criterio: "cambia fuori da A673" = almeno 5 valutabili, stesso segno in >= 80%, |mediana| >= 0,05')
esito = {}
for iid in ev:
    x = TE.loc[~TE.a673, iid].dropna(); m = x.median() if len(x) else np.nan
    ok = len(x) >= 5 and abs(m) >= .05 and (np.sign(x) == np.sign(m)).mean() >= .8
    esito[iid] = ok
    print(f'  {iid:14s} fuori da A673: {riassunto(TE.loc[~TE.a673, iid])} -> {"CAMBIA" if ok else "no"}')
    print(f'  {"":14s} A673:          {riassunto(TE.loc[TE.a673, iid])}')

chd = [c for c in ('studio', 'confronto', 'tipo') if c in Gd.columns]
Gd2 = Gd.copy(); Gd2['lato'] = Gd2.lato.replace({'inversa': 'perdita'})
TD = tabella(Gd2, chd, 'DSRCT')
print('\nDSRCT:'); print(TD[chd + ev].round(3).to_string())
if 'tipo' in TD:
    for t, g in TD.groupby('tipo'):
        print(f' {t}:'); [print(f'   {iid:14s} {riassunto(g[iid])}') for iid in ev]

# descriptive: difference versus the rest of the shift
k = [c for c in C3.columns if c.lower() in ('resto', 'residuo')]
if k and 'tumore' in C3.columns:
    ce = C3[C3.tumore.str.contains('Ewing')].reset_index(drop=True)
    print('\ndescrittivo: differenza di inclusione contro il resto dello spostamento (confronti Ewing, per studio e confronto)')
    M = TE.merge(ce, on=[c for c in ch if c in ce.columns], how='inner')
    for iid in ev:
        v = M[[iid, k[0]]].dropna()
        if len(v) >= 6: print(f'  {iid:14s} n {len(v)} Spearman {spearmanr(v[iid], v[k[0]])[0]:+.2f}')
print('\nesito:', {i: ('cambia' if v else 'no') for i, v in esito.items()})
