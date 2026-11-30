import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test RES (rule in the work log, 20:57 of 21/11/2026): the remainder of the shift, exon by exon, after removing the
# part expected from the amount of MBNL1 (per-exon yardstick from the dose curve), and what it resembles.
# usage: python residual_per_exon.py > results/residual.log     (IMP=1 also uses the imprints in results/imprints.parquet)
import sys, os, gzip, pickle, re, numpy as np, pandas as pd
from scipy.io import mmread
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''; pd.set_option('display.width', 250)
T = pd.read_parquet(D + 'signature_all_exons.parquet').reset_index(drop=True)
key = list(zip(T.chr, T.b, T.c - 1, T.a - 1, T.d)); kix = {}
for i, k in enumerate(key): kix.setdefault(k, i)
cur = pd.read_csv(D + 'results/saturation_curve.csv'); mb = cur.groupby('dose').MBNL1_usata.mean(); dm = (mb - mb.loc[0.0]).to_dict()
def med(s):
    v = [np.nan if x in ('NA', '') else float(x) for x in str(s).split(',')]
    return np.nan if any(np.isnan(v)) else float(np.mean(v))
DP = {}
for dose in (100, 170, 250, 280, 1000):
    t = pd.read_csv(D + 'results/cal_rmats/GSE221838_d0_' + ('vs' if str(dose) == '280' else 'v') + f'_d{dose}_SE.MATS.JCEC.txt.gz', sep='\t'); v = np.full(len(T), np.nan)
    for r in t.itertuples():
        i = kix.get((r.chr, r.exonStart_0base, r.exonEnd, r.upstreamEE, r.downstreamES))
        if i is None or np.isfinite(v[i]): continue
        a, b = med(r.IncLevel1), med(r.IncLevel2)
        if np.isfinite(a) and np.isfinite(b): v[i] = b - a
    DP[dose] = v
M = np.column_stack([DP[d] for d in DP]); x = np.array([dm[float(d)] for d in DP]); ok = np.isfinite(M)
num = np.nansum(M * x, axis=1); den = (ok * x ** 2).sum(axis=1); b = np.where(ok.sum(1) >= 3, num / np.maximum(den, 1e-9), np.nan)
print(f'variazione di MBNL1 per dose (log2): {{k: round(v, 2) for k, v in dm.items()}}'.replace('{{', '{').replace('}}', '}'))
print('esoni con righello (almeno 3 dosi):', int(np.isfinite(b).sum()), 'su', len(T), '| rispondono (|dPSI| a dose 1000 >= 0,10):', int((np.abs(DP[1000]) >= .10).sum()))
# sign of the yardstick: adding MBNL1 is the opposite of removing it
m = np.isfinite(b) & T.dKD.notna().values; print(f'controllo: righello contro impronta di MBNL spenta, Spearman {stats.spearmanr(b[m], T.dKD.values[m])[0]:+.2f} (atteso negativo), n {m.sum()}')
# Ewing sets
N = pd.read_csv(D + 'motifs_other_lines_exons.csv', index_col=0); A = pd.read_csv(D + 'motifs_archive_exons.csv', index_col=0)
c = pd.read_csv(D + 'ewing14/result_comparisons.csv'); dN = float(c[~c.confronto.str.contains('A673')].MBNL1.mean())
L = pd.read_csv(D + 'archive_mbnl_changes.csv').set_index('id'); EW = [27776, 34706, 35762, 85939, 85938, 107190, 130471, 155394, 155404, 155396]
dA = float(L.reindex(EW).MBNL1.mean())
OSS = {'N (fuori da A673)': (N.media.reindex(range(len(T))).values, N.n.reindex(range(len(T))).fillna(0).values >= 3, dN),
       'A (archivio, prevalenza A673)': (A.media.reindex(range(len(T))).values, A.n.reindex(range(len(T))).fillna(0).values >= 4, dA)}
RES = {}
print('\n== (a) osservato contro atteso dalla sola quantita\' di MBNL1, sugli esoni che rispondono alla curva')
for nome, (o, va, d) in OSS.items():
    att = b * d; res = o - att; RES[nome] = np.where(va, res, np.nan)
    m = va & np.isfinite(o) & np.isfinite(att) & (np.abs(DP[1000]) >= .10)
    pend = float((o[m] * att[m]).sum() / (att[m] ** 2).sum()); rg = np.random.default_rng(0); ix = np.flatnonzero(m)
    bs = [float((o[j] * att[j]).sum() / (att[j] ** 2).sum()) for j in (rg.choice(ix, len(ix)) for _ in range(2000))]
    print(f'   {nome}: variazione media di MBNL1 {d:+.2f} | esoni {m.sum()} | Spearman osservato-atteso {stats.spearmanr(o[m], att[m])[0]:+.2f} | '
          f'pendenza {pend:.2f} [IC95 {np.percentile(bs, 2.5):.2f}; {np.percentile(bs, 97.5):.2f}] -> quota spiegata {1 / pend if pend > 0 else float("nan"):.2f}')
    m2 = va & np.isfinite(o) & np.isfinite(att)
    print(f'      su tutti gli esoni con righello ({m2.sum()}): Spearman osservato-atteso {stats.spearmanr(o[m2], att[m2])[0]:+.3f}')
# ---------- footprints (same code as test F)
C = pickle.load(open(D + 'contrasts.pkl', 'rb'))
ALTRI = {'MBNL2 (A-498)': 'SRP077885', 'HNRNPC a': 'ERP001458', 'HNRNPC b': 'SRP049607', 'HNRNPC c': 'SRP065825', 'HNRNPA1': 'SRP149970', 'HNRNPF': 'SRP010280',
         'HNRNPK': 'SRP111756', 'HNRNPL': 'SRP063510', 'HNRNPM': 'SRP041962', 'PTBP1': 'SRP124244', 'QKI': 'SRP038702', 'RBM17': 'SRP126064', 'RBM25': 'SRP144520',
         'SF3B1': 'SRP126849', 'SRSF1 a': 'SRP126849', 'SRSF1 b': 'SRP005342', 'SRSF3': 'SRP104405', 'U2AF1': 'SRP160510'}
cache = {}
def carica(s):
    if s not in cache:
        rr = pd.read_csv(D + f'r3/{s}.RR.gz', sep='\t', usecols=['chromosome', 'start', 'end', 'strand']); mm = mmread(gzip.open(D + f'r3/{s}.MM.gz', 'rb')).tocsr(); ids = gzip.open(D + f'r3/{s}.ID.gz', 'rt').read().split()[1:]
        pos = {(c_, a_, b_, sd): i for i, (c_, a_, b_, sd) in enumerate(zip(rr.chromosome, rr.start, rr.end, rr.strand))}; col = {str(x_): j for j, x_ in enumerate(ids)}
        ix = np.array([[pos.get((r.chr, r.a, r.b, r.strand), -1), pos.get((r.chr, r.c, r.d, r.strand), -1), pos.get((r.chr, r.a, r.d, r.strand), -1)] for r in T.itertuples()]); cache[s] = (mm, col, ix)
    return cache[s]
def delta(cid):
    r = C.loc[cid]; mm, col, ix = carica(r.study); out = []
    for ids in (r.ids_t, r.ids_c):
        j = [col[str(x_)] for x_ in ids if str(x_) in col]
        if not j: return None
        v = np.asarray(mm[:, j].sum(1)).ravel(); g = lambda k: np.where(ix[:, k] >= 0, v[np.maximum(ix[:, k], 0)], 0.0); out.append(((g(0) + g(1)) / 2, g(2)))
    (it, kt), (ic, kc) = out; okk = (it + kt >= 20) & (ic + kc >= 20); d = np.full(len(T), np.nan); d[okk] = it[okk] / (it[okk] + kt[okk]) - ic[okk] / (ic[okk] + kc[okk]); return d
F = {'MBNL1+2 (riferimento)': T.dKD.where(T[['dKD_293T', 'dKD_HeLa']].notna().all(axis=1)).values}
if os.environ.get('IMP'):
    I = pd.read_parquet(D + 'results/imprints.parquet')
    for cc in I.columns: F[cc] = I[cc].values
else:
    for nome, studio in ALTRI.items():
        g = re.sub(r' .*', '', nome); q = C[(C.study == studio) & C.orientato & C.trattato.astype(str).str.contains(g, case=False)]
        if not len(q): continue
        d = delta((q.nt + q.nc).idxmax())
        if d is not None and np.isfinite(d).sum() >= 300: F[nome] = d
G = pd.read_csv(D + 'splicing_regulators.csv').set_index('gene').ewing
print(f'\n== (b) a chi somiglia il resto ({len(F)} impronte): Spearman con il resto [con lo spostamento intero], nei due insiemi')
R = []
for nome, f in F.items():
    r = dict(impronta=nome, gene=re.sub(r'[ |].*', '', nome).replace('MBNL1+2', 'MBNL1'))
    for k, tag in zip(OSS, 'NA'):
        o = OSS[k][0]; mk = np.isfinite(RES[k]) & np.isfinite(f)
        r['n_' + tag] = int(mk.sum()); r['resto_' + tag] = stats.spearmanr(RES[k][mk], f[mk])[0] if mk.sum() >= 150 else np.nan
        r['intero_' + tag] = stats.spearmanr(o[mk], f[mk])[0] if mk.sum() >= 150 else np.nan
    r['rna'] = G.get(r['gene'], np.nan); R.append(r)
R = pd.DataFrame(R)
R['coerente'] = np.where(R.rna.isna(), '?', np.where(np.sign(R.resto_N) == -np.sign(R.rna), 'si', 'no'))
R['nome'] = (R.resto_N.abs() >= .10) & (R.resto_A.abs() >= .10) & (np.sign(R.resto_N) == np.sign(R.resto_A)) & (R.coerente == 'si') & ~R.gene.str.startswith('MBNL')
R = R.sort_values('resto_N', key=lambda s: -s.abs()); R.to_csv(D + ('results/imprints_residual.csv' if os.environ.get('IMP') else 'results/residual.csv'), index=False)
print(R.head(45).round(3).to_string(index=False))
print('\nUN NOME PER IL RESTO:', R[R.nome].impronta.tolist() or 'nessuno')
m0 = R[R.impronta.str.startswith('MBNL1+2')].iloc[0]; print(f'controllo: impronta di MBNL, intero {m0.intero_N:+.3f} / {m0.intero_A:+.3f} -> resto {m0.resto_N:+.3f} / {m0.resto_A:+.3f}')
np.save(D + 'results/residual_N.npy', RES['N (fuori da A673)']); np.save(D + 'results/residual_A.npy', RES['A (archivio, prevalenza A673)'])
