import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test IMP (rule in the work log, 20:57 of 21/11/2026): footprints of all splicing regulators silenced in the archive
# (without choosing the names), to be compared with the residual of test RES.
# usage: python imprints_all_regulators.py elenco | scarica | impronte | valuta > results/imprints.log
import sys, os, gzip, pickle, re, subprocess, numpy as np, pandas as pd
from scipy.io import mmread
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE + ''; pd.set_option('display.width', 250)
C = pickle.load(open(D + 'contrasts.pkl', 'rb')); G = pd.read_csv(D + 'splicing_regulators.csv').set_index('gene')
q = C[C.orientato == 1]; t = q.trattato.astype(str); m = t.str.contains(r'(?i)\b(?:si|sh|kd|knock|ko|crispr|sg)')
SEL = {}
for i, x in t[m].items():
    for w in sorted(set(re.findall(r'[A-Z0-9]{3,10}', x.upper()))):      # sorted: the order of the columns of the table does not depend on the run
        if w in G.index:
            k = (w, q.study[i]); n = q.nt[i] + q.nc[i]
            if k not in SEL or n > SEL[k][1]: SEL[k] = (i, n)
studi = sorted({s for _, s in SEL})
if sys.argv[1] == 'elenco':
    print(len(SEL), 'coppie regolatore-studio,', len({g for g, _ in SEL}), 'regolatori,', len(studi), 'studi; gia\' su disco', sum(os.path.exists(D + f'r3/{s}.MM.gz') for s in studi)); raise SystemExit
if sys.argv[1] == 'scarica':
    for s in studi:
        for e in ('MM', 'RR', 'ID'):
            f = D + f'r3/{s}.{e}.gz'
            if not os.path.exists(f) or os.path.getsize(f) < 100:
                subprocess.run(['curl', '-s', '-L', '-f', '-m', '900', '--max-filesize', '400000000', '-o', f, f'https://duffel.rail.bio/recount3/human/data_sources/sra/junctions/{s[-2:]}/{s}/sra.junctions.{s}.ALL.{e}.gz'])
        print(s, {e: (os.path.getsize(D + f'r3/{s}.{e}.gz') // 1024 if os.path.exists(D + f'r3/{s}.{e}.gz') else -1) for e in ('MM', 'RR', 'ID')}, 'KB', flush=True)
    raise SystemExit
T = pd.read_parquet(D + 'signature_all_exons.parquet').reset_index(drop=True)
if sys.argv[1] == 'impronte':
    ASSENTI = {'SRP168237'}      # a study without junction files in recount3 (21 November 2026): it was skipped then, it is skipped now
    _manca = [s for s in studi if s not in ASSENTI and not all(os.path.exists(D + f'r3/{s}.{e}.gz') for e in ('MM', 'RR', 'ID'))]
    if _manca: sys.exit('ERRORE: mancano i file di giunzioni recount3 di %d studi su %d (gruppo r3 dell elenco dei dati): %s' % (len(_manca), len(studi), ' '.join(_manca[:8])))      # a missing study would silently change the table
    cache = {}
    def carica(s):
        if s not in cache:
            cache.clear()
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
    F = {}
    for (g, s), (cid, n) in sorted(SEL.items(), key=lambda z: z[0][1]):
        try: d = delta(cid)
        except Exception as e: print('errore', g, s, str(e)[:70], flush=True); continue
        if d is not None and np.isfinite(d).sum() >= 300: F[f'{g}|{s}'] = d; print(f'{g} {s} confronto {cid} ({C.loc[cid, "nt"]}v{C.loc[cid, "nc"]}) esoni {int(np.isfinite(d).sum())} | {str(C.loc[cid, "trattato"])[:60]}', flush=True)
        else: print('non usabile', g, s, flush=True)
    pd.DataFrame(F).to_parquet(D + 'results/imprints.parquet'); print('impronte usabili', len(F)); raise SystemExit
# ---------- evaluate: residual of test RES against all footprints
I = pd.read_parquet(D + 'results/imprints.parquet'); RN = np.load(D + 'results/residual_N.npy'); RA = np.load(D + 'results/residual_A.npy')
def sp(a, b):
    k = np.isfinite(a) & np.isfinite(b); return stats.spearmanr(a[k], b[k])[0] if k.sum() >= 150 else np.nan
R = pd.DataFrame([dict(impronta=c, gene=c.split('|')[0], studio=c.split('|')[1], n=int(np.isfinite(I[c]).sum()), resto_N=sp(RN, I[c].values), resto_A=sp(RA, I[c].values)) for c in I.columns])
R['rna'] = G.ewing.reindex(R.gene).values; R['coerente'] = np.sign(R.resto_N) == -np.sign(R.rna)
R['passa'] = (R.resto_N.abs() >= .10) & (R.resto_A.abs() >= .10) & (np.sign(R.resto_N) == np.sign(R.resto_A)) & R.coerente & ~R.gene.str.startswith('MBNL')
print(len(R), 'impronte di', R.gene.nunique(), 'regolatori in', R.studio.nunique(), 'studi')
print(R.sort_values('resto_N', key=lambda s: -s.abs()).head(30).round(3).to_string(index=False))
P = R[R.passa]; print('\nimpronte che passano la regola:', len(P)); print(P.round(3).to_string(index=False))
nomi = []
for g, s in P.groupby('gene'):
    tutte = R[R.gene == g]; conc = (np.sign(tutte.resto_N) == np.sign(s.resto_N.iloc[0])).sum()
    nomi.append((g, len(s), len(tutte), int(conc)))
print('\nper regolatore (impronte che passano, impronte totali, concordi nel segno):', nomi)
print('UN NOME CON DUE STUDI:', [g for g, k, n, c in nomi if c >= 2 and n >= 2] or 'nessuno', '| da uno studio solo:', [g for g, k, n, c in nomi if n < 2])
rg = np.random.default_rng(0); nul = []
for _ in range(500):
    pn = rg.permutation(len(RN)); a = RN[pn]; b = RA[pn]; k = 0
    for c in I.columns:
        x = sp(a, I[c].values); y = sp(b, I[c].values)
        if abs(x) >= .10 and abs(y) >= .10 and np.sign(x) == np.sign(y): k += 1
    nul.append(k)
oss = int(((R.resto_N.abs() >= .10) & (R.resto_A.abs() >= .10) & (np.sign(R.resto_N) == np.sign(R.resto_A))).sum())
print(f'\nimpronte sopra soglia in entrambi gli insiemi (senza la condizione di coerenza): {oss} | attese per caso: media {np.mean(nul):.2f}, massimo {max(nul)}')
R.to_csv(D + 'results/imprints.csv', index=False)
