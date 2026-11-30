import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Systematic search (rule in the work log, 29/11/2026, written before measurements): new experiments found by the search.
# Groups: <cartella>/groups.csv (written from descriptions only). Measurements: 32-exon signature and fusion transcript from Logan
# (<cartella>/results/, logan_measure_runs.py N <cartella>); for the runs that are not in Logan, from the reads (<cartella>/ena/results/<corsa>_1.json and _2.json).
# Same formulas as ewing_extension_evaluate.py. Expression, if present: <cartella>/expression.csv (ARCHS4) and <cartella>/expression_authors.csv (authors' tables).
# Validity: fusion transcript reduced (K < 0); in protein degradation experiments NR0B1 or NKX2-2 down by at least 1 log2.
# For the Ewing folder (all_experiments/ewing) it also prints the complete set of experiments after 2019: the 14 fixed beforehand,
# the 4 from the two studies, those of test EST and the new ones. Reading fixed beforehand: "holds on all public experiments" if, on the valid ones,
# T < 0 in at least 80%, median S <= -0,25 and p per study (Stouffer, one value per study) < 0,01.
# usage: python all_experiments_evaluate.py <cartella> -> stdout, <cartella>/result.csv, <cartella>/combined.csv
import sys, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 290); pd.set_option('display.max_columns', 40); pd.set_option('display.max_colwidth', 64)
CART = RADICE + sys.argv[1].strip('/') + '/'
P = pd.read_csv(RADICE + 'signature_panel.csv'); seg = P.segno.values; n_ev = len(P); dKD = P.dKD.values
G = pd.read_csv(CART + 'groups.csv')
if _os.path.exists(CART + 'runs_excluded.tsv'):      # runs not measured by a rule written beforehand (e.g. not in Logan and too large): list with the reason
    X_ = pd.read_csv(CART + 'runs_excluded.tsv', sep='	'); print('corse escluse per regola:', len(X_)); G = G[~G.run.isin(X_.run)]
def misura(run):
    f = CART + f'ris/{run}.json'
    if _os.path.exists(f):
        x = json.load(open(f))
        if 'errore' not in x: return x['c']
    c = {}
    for m in ('_1', '_2'):
        f = CART + f'ena/results/{run}{m}.json'
        if _os.path.exists(f):
            for k, v in json.load(open(f))['c'].items(): c[k] = c.get(k, 0) + v
    return c or None
Q = {r: misura(r) for r in G.run.unique()}
manc = [r for r, v in Q.items() if v is None]; print('corse', len(Q), '| senza misura:', len(manc), manc[:12])
def somma(runs):
    i = np.zeros(n_ev); s = np.zeros(n_ev); a = {}
    for r in runs:
        c = Q[r]
        for n in range(n_ev): i[n] += c.get(f'P|{n}|inc', 0); s[n] += c.get(f'P|{n}|sk', 0)
        for k, v in c.items():
            if k[0] in 'NF': a[k] = a.get(k, 0) + v
    return i, s, a
ew5 = lambda a: np.mean([a.get(f'N|EWSR1|{i}-{i + 1}', 0) for i in range(1, 7)])
E = [pd.read_csv(CART + f) for f in ('expression.csv', 'expression_authors.csv') if _os.path.exists(CART + f)]
E = pd.concat(E, ignore_index=True).dropna(subset=['MBNL1']).drop_duplicates(['studio', 'esperimento']).set_index(['studio', 'esperimento']) if E else pd.DataFrame()
L1 = {'spento', 'espressa', 'X'}; out = []
for (st, esp, tipo), g in G.groupby(['studio', 'esperimento', 'tipo'], sort=False):
    r1 = g[g.lato.isin(L1)]; r2 = g[~g.lato.isin(L1)]
    if any(Q[r] is None for r in g.run): print('  misura incompleta:', st, esp); continue
    ti, ts, ap = somma(r1.run.unique()); ci, cs, ac = somma(r2.run.unique())
    ok = (ti + ts >= 10) & (ci + cs >= 10); n = int(ok.sum())
    d = ti[ok] / (ti[ok] + ts[ok]) - ci[ok] / (ci[ok] + cs[ok]); o = d * seg[ok]
    T = o.mean() / (o.std(ddof=1) / np.sqrt(n)) if n >= 10 else np.nan; rr = np.abs(dKD[ok]) * seg[ok]; S = (d * rr).sum() / (rr ** 2).sum() if n >= 10 else np.nan
    tot = {k: ac.get(k, 0) + ap.get(k, 0) for k in set(ac) | set(ap) if k[0] == 'F'}; j = max(tot, key=tot.get) if tot and max(tot.values()) > 0 else None
    F2 = ac.get(j, 0) / max(ew5(ac), 1e-9) if j else np.nan; F1 = ap.get(j, 0) / max(ew5(ap), 1e-9) if j else np.nan
    K = np.log2((F1 + .005) / (F2 + .005)) if j else np.nan
    e = E.loc[(st, esp)] if len(E) and (st, esp) in E.index else None
    gv = lambda k: (float(e[k]) if e is not None and k in e and pd.notna(e[k]) else np.nan)
    x = dict(studio=st, geo=g.geo.iloc[0], esperimento=esp, tipo=tipo, linea=g.linea.iloc[0], n=f'{max(r1.sample_alias.nunique(), r1.run.nunique() if r1.sample_alias.nunique() == 1 else 0)} contro {max(r2.sample_alias.nunique(), r2.run.nunique() if r2.sample_alias.nunique() == 1 else 0)}', corse=g.run.nunique(), esoni=n, T=T, S=S,
             verso_adulto=int((o < 0).sum()), giunzione=(j or '')[2:], cop_lato2=round(ac.get(j, 0), 1) if j else 0, cop_lato1=round(ap.get(j, 0), 1) if j else 0, F_lato1=F1, F_lato2=F2, K=K,
             NR0B1=gv('NR0B1'), NKX2_2=gv('NKX2_2'), MBNL1=gv('MBNL1'), MBNL2=gv('MBNL2'), divisione=gv('divisione'))
    x['p_neg'] = stats.t.cdf(T, n - 1) if n >= 10 else np.nan
    out.append(x)
R = pd.DataFrame(out)
degr = R.esperimento.str.contains('degradazione'); bers = (R.NR0B1 <= -1) | (R.NKX2_2 <= -1)
R['valido'] = np.where(degr, bers, R.K < 0) & R['T'].notna()
R['validita'] = np.where(R['T'].isna(), 'meno di 10 esoni leggibili', np.where(degr & R.NR0B1.isna() & R.NKX2_2.isna(), 'non verificabile (degradazione, espressione non disponibile)',
                         np.where(R.valido, 'valido', np.where(degr, 'non valido: bersagli noti non ridotti', 'non valido: trascritto di fusione non ridotto'))))
R['quota_MBNL1'] = -0.591 * R.MBNL1 / R.S
R.round(6).to_csv(CART + 'result.csv', index=False)
c = ['studio', 'esperimento', 'n', 'esoni', 'T', 'p_neg', 'S', 'verso_adulto', 'giunzione', 'cop_lato2', 'K', 'NR0B1', 'NKX2_2', 'MBNL1', 'MBNL2', 'validita']
V = R[R.tipo == 'verdetto']; A = R[R.tipo != 'verdetto']
print('\nESPERIMENTI NUOVI DI SPEGNIMENTO (lato 1 = fusione spenta, lato 2 = fusione attiva; T e S negativi = verso il pattern adulto)'); print(V[c].round(3).to_string(index=False))
print('\nA PARTE (senza verdetto; dove la fusione è espressa in cellule che non la hanno, lato 1 = fusione espressa: atteso T > 0)'); print(A[['tipo'] + c].round(3).to_string(index=False) if len(A) else '   nessuno')
v = V[V.valido]
if len(v): print(f'\nnuovi validi: {len(v)} su {len(V)} | studi {v.studio.nunique()} | T < 0 in {int((v["T"] < 0).sum())} | S mediano {v.S.median():+.3f}')
esp = A[A.tipo.str.contains('espressa') & A['T'].notna()]
if len(esp): print(f'fusione espressa: {len(esp)} esperimenti di {esp.studio.nunique()} studi | T > 0 in {int((esp["T"] > 0).sum())} | S mediano {esp.S.median():+.3f}')

if sys.argv[1].strip('/').endswith('ewing'):
    # complete set of experiments after 2019
    e14 = pd.DataFrame(json.load(open(RADICE + 'ew_result_dedup.json'))['tabella']); ds = pd.read_csv(RADICE + 'results/dose.csv').drop_duplicates(['studio', 'confronto']).set_index(['studio', 'confronto']).K
    e14['K'] = [ds.get((a, b), np.nan) for a, b in zip(e14.studio, e14.confronto)]
    i4 = pd.read_csv(RADICE + 'study2024/combined.csv'); es = pd.read_csv(RADICE + 'ewing_extension/result.csv'); es = es[es.tipo == 'verdetto']
    tutti = pd.concat([
        pd.DataFrame(dict(gruppo='i 14 fissati prima', studio=e14.studio, esperimento=e14.confronto, T=e14['T'], S=e14.S, p_neg=e14.p_neg, K=e14.K, valido=e14.K < 0)),
        pd.DataFrame(dict(gruppo='i 4 dei due studi', studio=i4.studio, esperimento=i4.linea, T=i4['T'], S=i4.S, p_neg=i4.p_neg, K=i4.K, valido=i4.valido)),
        pd.DataFrame(dict(gruppo='prova EST', studio=es.studio, esperimento=es.esperimento, T=es['T'], S=es.S, p_neg=es.p_neg, K=es.K, valido=es.valido)),
        pd.DataFrame(dict(gruppo='ricerca a tappeto', studio=V.studio, esperimento=V.esperimento, T=V['T'], S=V.S, p_neg=V.p_neg, K=V.K, valido=V.valido))], ignore_index=True)
    tutti = tutti[tutti['T'].notna()].copy(); tutti['z'] = stats.norm.ppf(tutti.p_neg.clip(1e-12, 1 - 1e-12)); tutti.round(6).to_csv(CART + 'combined.csv', index=False)
    def conto(t, nome):
        zs = t.groupby('studio').z.mean(); zst = zs.sum() / np.sqrt(len(zs)); neg = int((t['T'] < 0).sum()); q = neg / len(t)
        print(f'{nome}: {len(t)} esperimenti di {t.studio.nunique()} studi | T < 0 in {neg} ({100 * q:.0f}%) | S mediano {t.S.median():+.3f} | z per studio {zst:+.2f} (p a una coda {stats.norm.cdf(zst):.2g})')
        return q, t.S.median(), stats.norm.cdf(zst)
    print('\nINSIEME COMPLETO DEGLI ESPERIMENTI SUCCESSIVI AL 2019')
    conto(tutti, 'tutti i leggibili'); q, med, p = conto(tutti[tutti.valido], 'solo i validi')
    print('   ->', 'VALE SU TUTTI GLI ESPERIMENTI PUBBLICI' if (q >= .8 and med <= -.25 and p < .01) else 'NON VALE COME SCRITTO: si riporta la quota vera',
          "(attesi sui validi: T < 0 in almeno l'80%, S mediano <= -0,25, p per studio < 0,01)")
    print(tutti.groupby('gruppo', sort=False).agg(esperimenti=('S', 'size'), studi=('studio', 'nunique'), validi=('valido', 'sum'), negativi=('T', lambda t: int((t < 0).sum())), S_mediano=('S', 'median')).round(3).to_string())
    nv = tutti[~tutti.valido]
    print('non validi:', '; '.join(f'{x.studio} {str(x.esperimento)[:34]} (K {x.K:+.2f}, S {x.S:+.2f})' for x in nv.itertuples()) or 'nessuno')

if sys.argv[1].strip('/').endswith('ewing_before2020'):
    # set of experiments up to 2019 (rule of 01:24 on 30/11/2026) and, if all_experiments/ewing/combined.csv exists, all experiments together
    t19 = pd.DataFrame(dict(gruppo='fino al 2019', studio=V.studio, esperimento=V.esperimento, T=V['T'], S=V.S, p_neg=V.p_neg, K=V.K, valido=V.valido))
    t19 = t19[t19['T'].notna()].copy(); t19['z'] = stats.norm.ppf(t19.p_neg.clip(1e-12, 1 - 1e-12)); t19.round(6).to_csv(CART + 'combined.csv', index=False)
    def conto(t, nome):
        zs = t.groupby('studio').z.mean(); zst = zs.sum() / np.sqrt(len(zs)); neg = int((t['T'] < 0).sum()); q = neg / len(t)
        print(f'{nome}: {len(t)} esperimenti di {t.studio.nunique()} studi | T < 0 in {neg} ({100 * q:.0f}%) | S mediano {t.S.median():+.3f} | z per studio {zst:+.2f} (p a una coda {stats.norm.cdf(zst):.2g})')
        return q, t.S.median(), stats.norm.cdf(zst)
    print('\nINSIEME DEGLI ESPERIMENTI FINO AL 2019')
    conto(t19, 'tutti i leggibili'); q, med, p = conto(t19[t19.valido], 'solo i validi')
    print('   ->', 'VALE' if (q >= .8 and med <= -.25 and p < .01) else 'NON VALE COME SCRITTO: si riporta la quota vera', "(attesi sui validi: T < 0 in almeno l'80%, S mediano <= -0,25, p per studio < 0,01)")
    nv = t19[~t19.valido]; print('non validi:', '; '.join(f'{x.studio} {str(x.esperimento)[:34]} (K {x.K:+.2f}, S {x.S:+.2f})' for x in nv.itertuples()) or 'nessuno')
    f20 = RADICE + 'all_experiments/ewing/combined.csv'
    if _os.path.exists(f20):
        tt = pd.concat([pd.read_csv(f20), t19], ignore_index=True); tt.round(6).to_csv(CART + 'combined_all.csv', index=False)
        print('\nTUTTI GLI ESPERIMENTI PUBBLICI DI SPEGNIMENTO (fino al 2019 e dopo)')
        conto(tt, 'tutti i leggibili'); q, med, p = conto(tt[tt.valido.astype(bool)], 'solo i validi')
        print('   ->', 'VALE SU TUTTI GLI ESPERIMENTI PUBBLICI' if (q >= .8 and med <= -.25 and p < .01) else 'NON VALE COME SCRITTO: si riporta la quota vera')
