import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Tests AR2 and AR1 (rule in the work log, 29/11/2026, 01:13): all Ewing cell samples in ARCHS4.
# usage: python archs4_ewing_lines.py estrai ; python archs4_ewing_lines.py ar2 ; python archs4_ewing_lines.py ar1
import sys, re, json, h5py, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); A = RADICE + 'archs4_lines/'; pd.set_option('display.width', 250); pd.set_option('display.max_colwidth', 70)
M = pd.read_csv(A + 'ewing_meta.tsv', sep='\t')
if sys.argv[1] == 'estrai':
    with h5py.File(DATI + 'archs4/human_gene_v2.6.h5', 'r') as f:
        sym = np.array([x.decode() for x in f['meta/genes/symbol'][:]]); m = f['data/expression']; idx = np.sort(M.i.values)
        X = (m[:, idx].T if m.shape[0] == len(sym) else m[idx, :]).astype(np.float32)
    o = np.argsort(M.i.values); assert (M.i.values[o] == idx).all(); X = X[np.argsort(o)]   # rows in the order of M
    np.save(A + 'ewing_counts.npy', X); open(A + 'genes.txt', 'w').write('\n'.join(sym)); print(X.shape, 'conteggi mediani', np.median(X.sum(1))); raise SystemExit
X = np.load(A + 'ewing_counts.npy'); sym = np.array(open(A + 'genes.txt').read().split('\n')); tot = X.sum(1)
ok = tot >= 5e6; M = M[ok].reset_index(drop=True); X = X[ok]; L = np.log2(X / X.sum(1, keepdims=True) * 1e6 + 1); gi = {g: i for i, g in enumerate(sym)}
espr = np.median(L, 0) >= np.log2(6)   # expressed genes (median CPM >= 5)
acc = [g for g in json.load(open(RADICE + 'ewing14/signature_ewing.json'))['accesi'] if g in gi]; pro = [g for g in json.load(open(RADICE + 'stjude_cloud/signature_h.json'))['pro'] if g in gi]
txt = (M.title.astype(str) + ' | ' + M.source_name_ch1.astype(str) + ' | ' + M.characteristics_ch1.astype(str))
noti = set(pd.read_csv(RADICE + 'ewing14/samples.tsv', sep='\t').gsm); st_noti = set(M.series_id[M.geo_accession.isin(noti)])
toc = txt.str.contains(r'EWS|FLI1|\bEF\b|shEF|siEF|iEF|EWSR1|\bERG\b|dTAG|degron|E/F', case=False, regex=True)
st_toc = set(M.series_id[toc]) | st_noti
print('campioni con almeno 5 milioni di conteggi:', len(M), '| studi', M.series_id.nunique(), '| studi dove la fusione e stata toccata (o nostri):', len(st_toc), '| bersagli', len(acc), '| proliferazione', len(pro))
if sys.argv[1] == 'ar2':
    n = M.groupby('series_id').size(); S = M.series_id.isin(n[n >= 6].index).values; st = M.series_id.values
    def cen(v):   # center within the study
        v = np.asarray(v, float); return v - pd.Series(v).groupby(st).transform('mean').values
    Z = (L - L[S].mean(0)) / (L[S].std(0) + 1e-9)
    att = Z[:, [gi[g] for g in acc]].mean(1); pr = Z[:, [gi[g] for g in pro]].mean(1)
    def parz(a, b, c, k):
        a, b, c = stats.rankdata(cen(a)[k]), stats.rankdata(cen(b)[k]), stats.rankdata(cen(c)[k]); Cm = np.column_stack([np.ones(len(a)), c])
        ra = a - Cm @ np.linalg.lstsq(Cm, a, rcond=None)[0]; rb = b - Cm @ np.linalg.lstsq(Cm, b, rcond=None)[0]; return float(np.corrcoef(ra, rb)[0, 1])
    rg = np.random.default_rng(0); pool = np.where(espr)[0]; lv = np.median(L, 0); escl = {gi[g] for g in acc + pro + ['MBNL1', 'MBNL2', 'MBNL3'] if g in gi}
    ter = np.digitize(lv, np.quantile(lv[pool], [1 / 3, 2 / 3])); per_ter = {t: np.array([j for j in pool if ter[j] == t and j not in escl]) for t in (0, 1, 2)}; tacc = [ter[gi[g]] for g in acc]
    def caso(g, k, n=1000):
        out = []
        for _ in range(n):
            ii = [rg.choice(per_ter[t]) for t in tacc]; out.append(parz(Z[:, ii].mean(1), L[:, gi[g]], pr, k))
        return np.array(out)
    for nome, k in (('tutti gli studi', S), ('solo studi in cui la fusione NON e stata toccata', S & ~M.series_id.isin(st_toc).values)):
        print(f'\n== {nome}: campioni {int(k.sum())}, studi {len(set(st[k]))}')
        for g in ('MBNL2', 'MBNL1'):
            r = parz(att, L[:, gi[g]], pr, k); c = caso(g, k); sem = float(stats.spearmanr(cen(att)[k], cen(L[:, gi[g]])[k])[0])
            # per study
            ps = [stats.spearmanr(att[(st == s) & k], L[(st == s) & k, gi[g]])[0] for s in set(st[k]) if ((st == s) & k).sum() >= 8]; ps = np.array([x for x in ps if np.isfinite(x)])
            print(f'   {g}: parziale (proliferazione ferma) {r:+.3f} | semplice {sem:+.3f} | insiemi a caso: mediana {np.median(c):+.3f}, 2,5 percentile {np.percentile(c, 2.5):+.3f}, quota sotto l osservato {np.mean(c <= r):.3f}'
                  f' | per studio (>= 8 campioni): negativi {int((ps < 0).sum())} su {len(ps)} ({100 * np.mean(ps < 0):.0f}%), mediana {np.median(ps):+.2f}')
        print(f'   attivita contro proliferazione {stats.spearmanr(cen(att)[k], cen(pr)[k])[0]:+.2f} | NR0B1 contro attivita {stats.spearmanr(cen(att)[k], cen(L[:, gi["NR0B1"]])[k])[0]:+.2f}')
    raise SystemExit
if sys.argv[1] == 'ar1':
    def base(t): return re.sub(r'[\s_\-\.,#]*(rep(licate)?|r|n|bio|exp|batch|sample|s)?[\s_\-\.#]*\d{1,2}\s*$', '', str(t).strip(), flags=re.I).strip(' _-.,')
    M['grp'] = [base(t) for t in M.title]; CT = re.compile(r'control|ctrl|dmso|vehicle|untreat|mock|scramble|\bscr\b|non[- ]?target|\bNT\b|\bNC\b|shGFP|siGFP|sgGFP|\bluc|empty|parental|\bWT\b|wild[- ]?type|\bEV\b|shCtl|siCtl|shNS|siNS|\bcon\b|^-dox|no dox|shSCR|sgNT|sgCtrl', re.I)
    Z = (L - L.mean(0)) / (L.std(0) + 1e-9); att = Z[:, [gi[g] for g in acc]].mean(1); pr = Z[:, [gi[g] for g in pro]].mean(1); R = []
    for (s, lin), d in M.groupby(['series_id', 'linea']):
        g = d.groupby('grp').indices; g = {k: d.index[v].values for k, v in g.items() if len(v) >= 2}; ctr = [k for k in g if CT.search(k)]
        if not ctr or len(g) < 2: continue
        for k in g:
            if k in ctr: continue
            # control most similar in name (shared words), otherwise all controls
            par = lambda x: set(re.split(r'[\s_\-\.,/]+', x.lower())); c = max(ctr, key=lambda x: len(par(x) & par(k))); a, b = g[k], g[c]
            f = lambda j: float(L[a, j].mean() - L[b, j].mean())
            R.append(dict(studio=s, linea=lin, trattato=k, controllo=c, n=f'{len(a)}v{len(b)}', MBNL2=f(gi['MBNL2']), MBNL1=f(gi['MBNL1']), NR0B1=f(gi['NR0B1']), att=float(att[a].mean() - att[b].mean()), pro=float(pr[a].mean() - pr[b].mean()),
                          fusione=bool(re.search(r'EWS|FLI1|\bEF\b|shEF|siEF|iEF|EWSR1|\bERG\b|dTAG|E/F', k + ' ' + c, re.I)) or s in st_noti))
    R = pd.DataFrame(R); R.to_csv(A + 'ar1.csv', index=False); print('confronti', len(R), '| studi', R.studio.nunique(), '| di cui sulla fusione', int(R.fusione.sum()))
    print('controllo di buon senso, confronti sulla fusione: MBNL2 mediana %+.2f (su in %d su %d), NR0B1 %+.2f' % (R[R.fusione].MBNL2.median(), (R[R.fusione].MBNL2 > 0).sum(), R.fusione.sum(), R[R.fusione].NR0B1.median()))
    N = R[~R.fusione]; print('confronti non sulla fusione:', len(N), '| studi', N.studio.nunique(), '| MBNL2 mediana %+.2f, MBNL1 %+.2f' % (N.MBNL2.median(), N.MBNL1.median()))
    for g, soglia in (('MBNL2', .8), ('MBNL1', .5)):
        c = N[(N[g] >= soglia) & (N.NR0B1 > -1)].sort_values(g, ascending=False)
        print(f'\n== {g} >= +{soglia} con NR0B1 sopra -1: {len(c)} confronti in {c.studio.nunique()} studi')
        print(c[['studio', 'linea', 'trattato', 'controllo', 'n', 'MBNL2', 'MBNL1', 'NR0B1', 'att', 'pro']].head(60).round(2).to_string(index=False))
