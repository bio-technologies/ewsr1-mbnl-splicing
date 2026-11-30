import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Check on the main result (19/11/2026, after the outcomes): one of the 32 panel exons lies inside the MBNL1 gene itself
# (54-base exon, index 2). The ranking "MBNL1 among all genes" is redone removing that exon from the score, in three tumor collections:
# Patient DSRCT (GSE264741), pediatric sarcomas in mice (GSE318841), adult TCGA sarcomas. usage: python ranking_without_mbnl1_exon.py > ranking_without_mbnl1_exon.log
import sys, os, re, csv, json, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, RADICE[:-1]); sys.stdout.reconfigure(encoding='utf-8'); csv.field_size_limit(10**9); rk = stats.rankdata
import logan_psi as L
D = RADICE + ''; P = L.P; seg = P.segno.values; ne = len(P); FUORI = [2]; assert P.iloc[2].chr == 'chr3' and 152_400_000 < P.iloc[2].a < 152_500_000
def tutti(Mx, y, cov):
    Z = np.column_stack([np.ones(len(Mx))] + cov) if cov else np.ones((len(Mx), 1)); Rg = Mx.rank().values; Rg = Rg - Z @ np.linalg.lstsq(Z, Rg, rcond=None)[0]; ry = rk(y); ry = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    return pd.Series((Rg * ry[:, None]).sum(0) / np.sqrt((Rg ** 2).sum(0) * (ry ** 2).sum()), index=Mx.columns)
def riga(nome, c): print(f'   {nome}: MBNL1 {c["MBNL1"]:+.3f}, posizione {int((c <= c["MBNL1"]).sum())} su {len(c)} ({(c <= c["MBNL1"]).mean() * 100:.2f}%) | primi: ' + ', '.join(f'{a} {b:+.2f}' for a, b in c.sort_values().head(6).items()))
def punteggi(I, K, soglia, quota, minimo, base=None):
    cov = (I + K) >= soglia; ev = (cov[base] if base is not None else cov).mean(0) >= quota; out = {}
    for nome, tolti in [('con tutti gli esoni', []), ('senza l\'esone di MBNL1', FUORI)]:
        e2 = ev.copy(); e2[tolti] = False; psi = np.where(cov, I / np.maximum(I + K, 1e-9), np.nan); ori = np.where(seg > 0, psi, 1 - psi)[:, e2]; n = (~np.isnan(ori)).sum(1)
        with np.errstate(all='ignore'): out[nome] = (np.where(n >= minimo(e2.sum()), np.nanmean(ori, 1), np.nan), int(e2.sum()))
    return out, bool(ev[FUORI[0]])
# 1. DSRCT of patients
e = pd.read_csv(D + 'dsrct_tumors/ena.tsv', sep='\t'); e['camp'] = e.sample_title.str.replace(r'_R\d$', '', regex=True); R = pd.read_csv(D + 'insr_exon11_tumors.csv', index_col=0); t = R[R.tessuto == 'DSRCT']
I = np.zeros((len(R), ne)); K = np.zeros((len(R), ne))
for i, c in enumerate(R.index):
    for r in e[e.camp == c].run_accession:
        q = json.load(open(D + f'logan/{r}.json')); I[i] += [q[str(n)][0] for n in range(ne)]; K[i] += [q[str(n)][1] for n in range(ne)]
tum = (R.tessuto == 'DSRCT').values; sc, dentro = punteggi(I, K, 10, .9, lambda n: 1, tum)
X = pd.read_csv(D + 'dsrct_tumors/matrix.txt.gz', sep='\t', index_col=0); X = X.loc[:, ~X.columns.str.startswith('Unnamed')]; X.index = X.index.str.split('_', n=1).str[1]; X = X.groupby(level=0).sum(); X.columns = X.columns.str.replace(r'_R\d$', '', regex=True); X = X.T.groupby(level=0).sum().T
lc = np.log2(X / X.sum() * 1e6 + 1); M = lc[list(t.index)].T; M = M.loc[:, (M.std() > 0) & (M.median() >= 1)]; SMg = [x for x in ['ACTA2', 'TAGLN', 'MYH11', 'CNN1', 'MYL9', 'LMOD1', 'ACTG2', 'MYLK', 'CALD1', 'SMTN'] if x in M.columns]; sm = ((M[SMg] - M[SMg].mean()) / M[SMg].std()).mean(axis=1).values
print(f'1. DSRCT dei malati (57 tumori) | l\'esone di MBNL1 era nell\'insieme fisso: {dentro}')
for nome, (s, n) in sc.items():
    y = s[tum]; assert np.isfinite(y).all(); print(f'  {nome} ({n} esoni): contro il punteggio registrato {stats.spearmanr(y, t.punteggio)[0]:+.3f}'); riga('semplice', tutti(M, y, [])); riga('cellule normali, proliferazione, contenuto tumorale e stroma muscolare fermi', tutti(M, y, [rk(t.norm.values), rk(t.pro.values), rk(t.pur.values), rk(sm)]))
# 2. pediatric sarcomas in mouse
S = pd.read_csv(D + 'stjude/splicing_samples.tsv', sep='\t'); inc = {}; sk = {}; tipo = {}
for r in S.itertuples():
    f = D + f'stjude/psi/{r.run_accession}.json'
    if not os.path.exists(f): continue
    q = json.load(open(f))
    if 'errore' in q: continue
    inc[r.paz] = inc.get(r.paz, 0) + np.array([q[str(n)][0] for n in range(ne)]); sk[r.paz] = sk.get(r.paz, 0) + np.array([q[str(n)][1] for n in range(ne)]); tipo[r.paz] = r._2
paz = sorted(inc); I = np.array([inc[p] for p in paz]); K = np.array([sk[p] for p in paz]); tt = np.array([tipo[p] for p in paz]); sc, dentro = punteggi(I, K, 5, .9, lambda n: 8 if n >= 12 else 7)
C = pd.read_csv(D + 'stjude/paz_Tumor.tsv', sep='\t', index_col=0); sym = C.pop('symbol'); C = C[[c for c in C.columns if not (c.startswith('SJOS') and c.endswith('|EWS'))]]; cpm = np.log2(C / C.sum(0) * 1e6 + 1); cpm.columns = [c.split('|')[0] for c in cpm.columns]
print(f'\n2. sarcomi pediatrici nel topo | l\'esone di MBNL1 era nell\'insieme fisso: {dentro}')
for nome, (s, n) in sc.items():
    ok = np.isfinite(s); pz = [p for p, o in zip(paz, ok) if o]; M = cpm[pz].T; M.columns = sym.reindex(M.columns).values; M = M.loc[:, ~M.columns.duplicated()]; M = M.loc[:, (M.std() > 0) & (M.median() >= 1)]; y = s[ok]; t2 = tt[ok]
    print(f'  {nome} ({n} esoni, {int(ok.sum())} pazienti):'); riga('tipo di tumore fermo', tutti(M, y, [(t2 == 'RMS').astype(float), (t2 == 'EWS').astype(float)])); r = t2 == 'RMS'; Mr = M[r]; Mr = Mr.loc[:, Mr.std() > 0]; riga('solo rabdomiosarcomi', tutti(Mr, y[r], []))
# 3. TCGA adult sarcomas
Mt = pd.read_csv(D + 'samples_tcga.tsv', sep='\t', dtype=str, usecols=['rail_id', 'tcga_barcode', 'gdc_cases.project.project_id', 'gdc_cases.samples.sample_type'], quoting=3, on_bad_lines='skip'); Mt.columns = ['rail_id', 'barcode', 'prog', 'tipo']; ridx = {r: i for i, r in enumerate(Mt.rail_id)}; N = len(Mt)
def jx(ch, a, b, sd):
    v = np.zeros(N); rows = list(csv.reader(open(D + f'jx_tcga/{ch}_{a}_{b}.tsv', encoding='utf-8'), delimiter='\t'))
    if len(rows) < 2: return v
    h = {c: j for j, c in enumerate(rows[0])}
    for r in rows[1:]:
        if r[h['strand']] != sd or int(r[h['start']]) != a or int(r[h['end']]) != b: continue
        for x in r[h['samples']].strip(',').split(','):
            s_, c = x.split(':'); j = ridx.get(s_)
            if j is not None: v[j] += int(c)
    return v
Rj = []
for r in P.itertuples(): Rj += [jx(r.chr, int(r.a), int(r.b), r.strand), jx(r.chr, int(r.c), int(r.d), r.strand), jx(r.chr, int(r.a), int(r.d), r.strand)]
INC = np.stack([(Rj[3 * i] + Rj[3 * i + 1]) / 2 for i in range(ne)]).T; SK = np.stack([Rj[3 * i + 2] for i in range(ne)]).T; prim = (Mt.tipo == 'Primary Tumor').values
sc, dentro = punteggi(INC, SK, 15, .8, lambda n: int(np.ceil(.8 * n)), prim); Xt = pd.read_parquet(DATI + 'trascrittomica/tcga.parquet'); Mt['id'] = Mt.barcode.str[:15]
print(f'\n3. sarcomi di adulti TCGA | l\'esone di MBNL1 era nell\'insieme fisso: {dentro}')
for nome, (s, n) in sc.items():
    Mt['s'] = s; T = Mt[(Mt.prog == 'TCGA-SARC') & prim & Mt.s.notna() & Mt.id.isin(Xt.index)].drop_duplicates('id'); Mx = Xt.loc[T.id]; Mx = Mx.loc[:, Mx.std() > 0]; print(f'  {nome} ({n} esoni, {len(T)} sarcomi):'); riga('semplice', tutti(Mx, T.s.values, []))
    Ta = Mt[prim & Mt.s.notna() & Mt.id.isin(Xt.index)].drop_duplicates('id'); Ma = Xt.loc[Ta.id]; Ma = Ma.loc[:, Ma.std() > 0]; tip = Ta.prog.value_counts(); riga(f'tutti i tipi di tumore ({len(Ta)}), tipo fermo', tutti(Ma, Ta.s.values, [(Ta.prog == k).astype(float).values for k in tip.index[1:]]))
