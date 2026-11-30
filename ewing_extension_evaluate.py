import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test EST (rule in the work log, 29/11/2026, written before the measurements): extension of the Ewing sarcoma collection to the public studies
# left out of the ten. Groups: ewing_extension/groups.csv (written from the descriptions alone). Measurements: 32-exon signature and fusion transcript from Logan
# (ewing_extension/results/, logan_measure_runs.py N est); for SRP665172 (3 runs out of 6 are not in Logan) all six runs from the ENA reads (ewing_extension/ena6/results/,
# the two files of each run summed). Same formulas as study2025_evaluate.py. Expression: ewing_extension/expression.csv (ARCHS4) and ewing_extension/expression_authors.csv (authors' tables).
# Criterion (only valid "verdict"-type experiments): "confirms" if at least 6 experiments from at least 4 studies, T < 0 in at least 80%,
# median S <= -0,25 and z per study (Stouffer, one value per study) with one-sided p < 0,01; "does not confirm" if median S > -0,10 or
# T < 0 in less than 60%; in between "partial"; below 6 experiments or 4 studies "insufficient data".
# usage: python ewing_extension_evaluate.py -> ewing_extension/result.log (stdout), ewing_extension/result.csv
import sys, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 280); pd.set_option('display.max_columns', 40); pd.set_option('display.max_colwidth', 60)
P = pd.read_csv(RADICE + 'signature_panel.csv'); seg = P.segno.values; n_ev = len(P); dKD = P.dKD.values
G = pd.read_csv(RADICE + 'ewing_extension/groups.csv')
def misura(run, studio):
    if studio == 'SRP665172':
        c = {}
        for m in ('_1', '_2'):
            f = RADICE + f'ewing_extension/ena6/results/{run}{m}.json'
            if not _os.path.exists(f): return None
            for k, v in json.load(open(f))['c'].items(): c[k] = c.get(k, 0) + v
        return c
    f = RADICE + f'ewing_extension/results/{run}.json'
    if not _os.path.exists(f): return None
    x = json.load(open(f)); return None if 'errore' in x else x['c']
Q = {r.run: misura(r.run, r.studio) for r in G.drop_duplicates('run').itertuples()}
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
E = pd.concat([pd.read_csv(RADICE + 'ewing_extension/expression.csv'), pd.read_csv(RADICE + 'ewing_extension/expression_authors.csv')], ignore_index=True)
E = E.dropna(subset=['NR0B1']).drop_duplicates(['studio', 'esperimento']).set_index(['studio', 'esperimento'])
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
    e = E.loc[(st, esp)] if (st, esp) in E.index else None
    x = dict(studio=st, esperimento=esp, tipo=tipo, linea=g.linea.iloc[0], n=f'{r1.sample_alias.nunique()} contro {r2.sample_alias.nunique()}', corse=g.run.nunique(), esoni=n, T=T, S=S,
             verso_adulto=int((o < 0).sum()), giunzione=(j or '')[2:], cop_lato2=round(ac.get(j, 0), 1) if j else 0, F_lato1=F1, F_lato2=F2, K=K,
             NR0B1=e.NR0B1 if e is not None else np.nan, NKX2_2=e.NKX2_2 if e is not None else np.nan, MBNL1=e.MBNL1 if e is not None else np.nan, MBNL2=e.MBNL2 if e is not None else np.nan,
             divisione=e.divisione if e is not None else np.nan, fonte_espr=(e.fonte if e is not None and isinstance(e.get('fonte'), str) else ('ARCHS4 v2.6' if e is not None else '')))
    if set(g.lato) == {'X', 'Y'}:          # contradictory labels: the "silenced" side is the one with less fusion transcript
        x['lato_spento'] = 'X (titolo knockdown)' if K < -0.3 else ('Y (titolo control)' if K > 0.3 else 'non deciso')
        if K > 0.3:
            for k in ('T', 'S', 'K', 'NR0B1', 'NKX2_2', 'MBNL1', 'MBNL2', 'divisione'): x[k] = -x[k]
            x['verso_adulto'] = n - x['verso_adulto']
    x['p_neg'] = stats.t.cdf(x['T'], n - 1) if n >= 10 else np.nan
    out.append(x)
R = pd.DataFrame(out)
degr = R.esperimento.str.contains('degradazione'); bers = (R.NR0B1 <= -1) | (R.NKX2_2 <= -1)
R['valido'] = np.where(degr, bers, R.K < 0) & R['T'].notna()
if 'lato_spento' in R: R.loc[R.lato_spento == 'non deciso', 'valido'] = False
R['bersagli_giu'] = bers; R['quota_MBNL1'] = -0.591 * R.MBNL1 / R.S
R.round(6).to_csv(RADICE + 'ewing_extension/result.csv', index=False)
c = ['studio', 'esperimento', 'n', 'esoni', 'T', 'p_neg', 'S', 'verso_adulto', 'giunzione', 'K', 'NR0B1', 'NKX2_2', 'MBNL1', 'MBNL2', 'divisione', 'valido']
V = R[R.tipo == 'verdetto']; A = R[R.tipo != 'verdetto']
print('\nESPERIMENTI DEL VERDETTO (lato 1 = fusione spenta, lato 2 = fusione accesa; T e S negativi = verso la forma adulta)'); print(V[c].round(3).to_string(index=False))
if 'lato_spento' in R: print('   SRP665172, lato spento secondo il trascritto di fusione:', R.loc[R.studio == 'SRP665172', 'lato_spento'].iloc[0])
print('\nA PARTE (senza verdetto; nelle accensioni lato 1 = fusione espressa: atteso T > 0)'); print(A[['tipo'] + c].round(3).to_string(index=False))
v = V[V.valido].copy(); v['z'] = stats.norm.ppf(v.p_neg.clip(1e-12, 1 - 1e-12)); zs = v.groupby('studio').z.mean(); zst = zs.sum() / np.sqrt(len(zs)) if len(zs) else np.nan
neg = int((v['T'] < 0).sum()); med = v.S.median(); q = neg / len(v) if len(v) else np.nan
print(f'\nVERDETTO: esperimenti validi {len(v)} su {len(V)} | studi {v.studio.nunique()} | T < 0 in {neg} su {len(v)} ({100 * q:.0f}%) | S mediano {med:+.3f} | z per studio {zst:+.2f} (p a una coda {stats.norm.cdf(zst):.2g})')
if len(v) < 6 or v.studio.nunique() < 4: esito = 'DATI INSUFFICIENTI'
elif q >= .8 and med <= -.25 and stats.norm.cdf(zst) < .01: esito = 'CONFERMA'
elif med > -.10 or q < .6: esito = 'NON CONFERMA'
else: esito = 'IN PARTE'
print('   ->', esito, '(attesi: almeno 6 esperimenti di 4 studi, T < 0 in almeno l\'80%, S mediano <= -0,25, p < 0,01)')
print('   non validi:', '; '.join(f'{x.studio} {x.esperimento[:40]} (K {x.K:+.2f}, NR0B1 {x.NR0B1:+.2f}, S {x.S:+.2f})' for x in V[~V.valido].itertuples()) or 'nessuno')
# overall count: the 14 experiments of the collection fixed beforehand, the 4 from the two studies measured later, these
e14 = pd.DataFrame(json.load(open(RADICE + 'ew_result_dedup.json'))['tabella']); i4 = pd.read_csv(RADICE + 'study2024/combined.csv')
tutti = pd.concat([pd.DataFrame(dict(gruppo='i 14', studio=e14.studio, T=e14['T'], S=e14.S)), pd.DataFrame(dict(gruppo='i 4 dei due studi', studio=i4.studio, T=i4['T'], S=i4.S)),
                   pd.DataFrame(dict(gruppo='prova EST', studio=v.studio, T=v['T'], S=v.S))], ignore_index=True)
print(f'\nCONTO COMPLESSIVO (i 14 della raccolta fissata prima, i 4 dei due studi misurati dopo, gli esperimenti validi di questa prova): {len(tutti)} esperimenti di {tutti.studio.nunique()} studi | T < 0 in {int((tutti["T"] < 0).sum())} | S mediano {tutti.S.median():+.3f}')
print(tutti.groupby('gruppo', sort=False).agg(esperimenti=('S', 'size'), negativi=('T', lambda t: int((t < 0).sum())), S_mediano=('S', 'median')).round(3).to_string())
w = V[V.valido & V.MBNL1.notna()]
if len(w) >= 4:
    print(f'\ndescrittivo ({len(w)} esperimenti validi con espressione): S contro variazione di MBNL1, Spearman {stats.spearmanr(w.S, w.MBNL1)[0]:+.2f} | contro MBNL2 {stats.spearmanr(w.S, w.MBNL2)[0]:+.2f}')
    print(f'   MBNL2 aumenta in {int((w.MBNL2 > 0).sum())} su {len(w)} (mediana {w.MBNL2.median():+.2f}) | MBNL1 aumenta in {int((w.MBNL1 > 0).sum())} su {len(w)} (mediana {w.MBNL1.median():+.2f})')
    print('   quota di S spiegata dalla quantita\' di MBNL1 (pendenza -0,591):', ', '.join(f'{x.linea} {x.quota_MBNL1:.2f}' for x in w.itertuples()))
# duplicates: runs with the same number of reads as a run of another study from the 16/11 search
try:
    ee = pd.read_csv(RADICE + 'ena_ewing.tsv', sep='\t', usecols=['run_accession', 'secondary_study_accession', 'read_count']).dropna()
    mie = G.drop_duplicates('run')[['studio', 'run', 'letture']]; altri = ee[~ee.run_accession.isin(mie.run)]
    dd = mie.merge(altri, left_on='letture', right_on='read_count'); dd = dd[dd.studio != dd.secondary_study_accession]
    fra = mie.merge(mie, on='letture'); fra = fra[fra.studio_x < fra.studio_y]; print('doppioni fra gli studi di questa prova:', len(fra), '' if fra.empty else fra.to_string(index=False))
    print('\ndoppioni (stesso numero di letture di una corsa di un altro studio):', len(dd), '' if dd.empty else dd[['studio', 'run', 'secondary_study_accession', 'run_accession', 'letture']].to_string(index=False))
except Exception as ex: print('\ndoppioni: controllo non riuscito', str(ex)[:80])
