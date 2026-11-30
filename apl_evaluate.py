import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test APL (rule in the work log, 22:54 of 27/11/2026): acute promyelocytic leukemia, PML-RARA and ATRA.
# usage: python apl_evaluate.py coltura  > apl/culture.log     (A1-A6: splicing in the culture comparisons; after apl_deseq.R for A5)
#      python apl_evaluate.py pazienti > apl/patients.log    (P1, P2: 323 patients at diagnosis)
import sys, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE; pd.set_option('display.width', 260); pd.set_option('display.max_rows', 200)
P = pd.read_csv(D + 'signature_panel.csv'); Q = pd.read_csv(D + 'logan_events/events.csv'); B = Q[Q.gruppo == 'panB']; Cc = Q[Q.gruppo == 'ctrl']
RIF = ['ACTB', 'GAPDH', 'RPLP0', 'PPIA', 'TBP', 'HPRT1', 'PGK1', 'GUSB', 'YWHAZ', 'UBC']; K = -0.591
_c = {}
def leggi(run):
    if run not in _c:
        q = None
        for cart in ('apl/incoming/results/', 'apl/results/'):
            f = D + cart + run + '.json'
            if _os.path.exists(f): q = json.load(open(f)); break
        _c[run] = None if (q is None or 'errore' in q) else q['c']
    return _c[run]
def somma(runs, nomi):
    v = np.zeros(len(nomi))
    for r in runs:
        c = leggi(r)
        if c is not None: v += np.array([c.get(n, 0.0) for n in nomi])
    return v
def spost(rt, rc, pref, ids, seg, dkd):
    ti = somma(rt, [f'{pref}|{i}|inc' for i in ids]); ts = somma(rt, [f'{pref}|{i}|sk' for i in ids]); ci = somma(rc, [f'{pref}|{i}|inc' for i in ids]); cs = somma(rc, [f'{pref}|{i}|sk' for i in ids])
    ok = (ti + ts >= 10) & (ci + cs >= 10); n = int(ok.sum())
    if n < 10: return dict(n=n, T=np.nan, S=np.nan, p=np.nan, ma=np.nan)
    d = ti[ok] / (ti[ok] + ts[ok]) - ci[ok] / (ci[ok] + cs[ok]); o = d * seg[ok]; T = o.mean() / (o.std(ddof=1) / np.sqrt(n)); r = np.abs(dkd[ok]) * seg[ok]
    return dict(n=n, T=T, S=(d * r).sum() / (r ** 2).sum(), p=stats.t.cdf(T, n - 1), ma=float(np.median(np.abs(d))))
def stima(runs, g):                      # expression from junctions: log2 relative to the geometric mean of the reference genes
    def st(x): return somma(runs, [f'E|{x}_{j}' for j in range(4)]).mean()
    r = np.array([st(x) for x in RIF]); r = r[r > 0]
    return np.log2((st(g) + .5) / (np.exp(np.mean(np.log(r))) + .5)) if len(r) >= 5 else np.nan
FN = None
def fusione(runs):
    global FN
    if FN is None: FN = sorted({k for r in _c.values() if r for k in r if k[0] == 'F'} | {k for r in [leggi(x) for x in runs] if r for k in r if k[0] == 'F'})
    nomi = sorted({k for x in runs for k in (leggi(x) or {}) if k[0] == 'F'})
    if not nomi: return '', 0.0, np.nan
    v = somma(runs, nomi); j = int(np.argmax(v)); rara = somma(runs, [f'N|RARA|{a}-{a + 1}' for a in range(3, 9)]).mean()
    return nomi[j][2:], float(v[j]), float(np.log2((v[j] + .1) / (rara + .1)))

if sys.argv[1] == 'coltura':
    G = pd.read_csv(D + 'apl/groups.csv'); man = sorted(r for r in set(G.run) if leggi(r) is None); print('corse senza misura:', man)
    out = []
    for (pa, ve, st, un, li, cf), g in G.groupby(['parte', 'verdetto', 'studio', 'unita', 'linea', 'confronto'], sort=False):
        rt = list(g[g.lato == 'trattato'].run); rc = list(g[g.lato == 'controllo'].run)
        a = spost(rt, rc, 'P', list(range(len(P))), P.segno.values, P.dKD.values); b = spost(rt, rc, 'Q', list(B.id), B.segno.values, B.dKD.values); c = spost(rt, rc, 'Q', list(Cc.id), Cc.segno.values, Cc.dKD.values)
        ft, vt, lt = fusione(rt); fc, vc, lc = fusione(rc)
        out.append(dict(parte=pa, verdetto=ve, studio=st, unita=un, linea=li, confronto=cf, nt=g[g.lato == 'trattato'].campione.nunique(), nc=g[g.lato == 'controllo'].campione.nunique(), eventi=a['n'], T=a['T'], S=a['S'], p_neg=a['p'],
                        ma_pan=a['ma'], ma_ctrl=c['ma'], rapporto=a['ma'] / c['ma'] if c['ma'] and c['ma'] > 0 else np.nan, evB=b['n'], T_B=b['T'], S_B=b['S'],
                        dMBNL1_giunz=stima(rt, 'MBNL1') - stima(rc, 'MBNL1'), dMBNL2_giunz=stima(rt, 'MBNL2') - stima(rc, 'MBNL2'), fus_ctrl=fc, cov_fus_ctrl=vc, cov_fus_tratt=vt, dlogF=lt - lc))
    O = pd.DataFrame(out)
    if _os.path.exists(D + 'apl/validity.csv'):     # validity (rule added at 23:11 on 27/11/2026): no copies between treated and controls, and ATRA has acted
        V = pd.read_csv(D + 'apl/validity.csv')[['parte', 'studio', 'confronto', 'valido']]; O = O.merge(V, how='left', on=['parte', 'studio', 'confronto']); O['valido'] = O.valido.map({True: 'si', False: 'NO'}).fillna('non controllabile')
    else: O['valido'] = 'non controllabile'
    O.to_csv(D + 'apl/culture.csv', index=False)
    print(O[['parte', 'verdetto', 'valido', 'studio', 'confronto', 'nt', 'nc', 'eventi', 'T', 'S', 'p_neg', 'rapporto', 'S_B', 'dMBNL1_giunz', 'dMBNL2_giunz', 'fus_ctrl', 'cov_fus_ctrl', 'cov_fus_tratt']].round(3).to_string(index=False))
    si = O[(O.verdetto == 'si') & O['T'].notna() & (O.valido != 'NO')].copy(); print(); print('confronti non validi (fuori dai verdetti):', O[O.valido == 'NO'][['studio', 'confronto']].values.tolist()); si['z'] = stats.norm.ppf(si.p_neg.clip(1e-12, 1 - 1e-12))
    def stouffer(v): zs = v.groupby('unita').z.mean(); return zs.sum() / np.sqrt(len(zs)), len(zs)
    a1 = si[si.parte == 'A1']; z, k = stouffer(a1); p = stats.norm.cdf(z); neg = (a1['T'] < 0).mean(); Sm = a1.S.median()
    vale = len(a1) >= 3 and k >= 3 and p < .01 and neg >= .7 and Sm <= -.25
    print(f"\n== A1, ATRA in NB4: confronti {len(a1)} da {k} studi | T<0 in {int((a1['T'] < 0).sum())} ({neg:.0%}; atteso >= 70%) | S mediano {Sm:+.3f} (atteso <= -0,25) | z per studio {z:+.2f}, p {p:.2g} (atteso < 0,01) -> {'VALE' if vale else 'NON VALE'}")
    a2 = si[si.parte == 'A2']
    for r in a2.itertuples(): print(f"== A2, {r.confronto}: T {r.T:+.2f} (p {r.p_neg:.3g}), S {r.S:+.3f}" + (f" -> {'CONCORDA' if (r.T < 0 and r.p_neg < .05 and r.S <= -.25) else 'NON CONCORDA'} (attesi T<0, p<0,05, S<=-0,25)" if 'arsenico' in r.confronto else ' (gia\' visto)'))
    hl = si[si.parte == 'A3-HL60']; Sh = hl.S.median()
    mw = stats.mannwhitneyu(hl.S, a1.S, alternative='greater').pvalue if len(hl) and len(a1) else np.nan
    if Sh > -.10 or (Sm < 0 and Sh > .5 * Sm and mw < .05): let = 'PROPRIO DELLA RIMOZIONE DELLA FUSIONE'
    elif Sh <= -.25 and mw > .05: let = 'E\' LA MATURAZIONE INDOTTA DALL\'ATRA, NON LA FUSIONE'
    else: let = 'NON SEPARABILE'
    zh, kh = stouffer(hl) if len(hl) else (np.nan, 0)
    print(f"== A3, ATRA in HL-60 (senza fusione): confronti {len(hl)} da {kh} studi | T<0 in {int((hl['T'] < 0).sum())} | S mediano {Sh:+.3f} (NB4 {Sm:+.3f}) | z per studio {zh:+.2f} | Mann-Whitney HL-60 meno spostato di NB4, una coda: p {mw:.3g} -> {let}")
    for r in si[si.parte.isin(['A3-T', 'A3-AP1060'])].itertuples(): print(f"   {r.confronto}: T {r.T:+.2f}, S {r.S:+.3f} (atteso |S| < 0,15: {'si' if abs(r.S) < .15 else 'no'})")
    a4 = si[si.parte == 'A4']
    if len(a4):
        z4 = a4.z.sum() / np.sqrt(len(a4)); p4 = 1 - stats.norm.cdf(z4); print(f"== A4, accensione di PML-RARA: confronti {len(a4)} | T>0 in {int((a4['T'] > 0).sum())} | T {[round(x, 2) for x in a4['T']]} | S {[round(x, 2) for x in a4.S]} | Stouffer p (una coda, verso T>0) {p4:.3g} -> {'SOSTENUTA' if ((a4['T'] > 0).all() and len(a4) >= 2 and p4 < .05) else 'NON SOSTENUTA'}")
    q = a1.rapporto.dropna(); print(f"== A6, esoni del pannello contro esoni di controllo (|differenza| mediana): rapporto >= 2 in {int((q >= 2).sum())} confronti su {len(q)} (atteso >= 70%) | rapporto mediano {q.median():.2f} | pannello {a1.ma_pan.median():.3f}, controlli {a1.ma_ctrl.median():.3f} -> {'PROPRI DI MBNL' if (q >= 2).mean() >= .7 else 'NON SPECIFICI'}")
    print(f"   secondo pannello (55 esoni) nei confronti A1: S mediano {a1.S_B.median():+.3f}, negativo in {int((a1.S_B < 0).sum())} su {int(a1.S_B.notna().sum())}; in HL-60: {hl.S_B.median():+.3f}")
    print('\n== a parte (un solo campione per lato o descrittivi)'); print(O[O.verdetto == 'a_parte'][['parte', 'studio', 'confronto', 'nt', 'nc', 'eventi', 'T', 'S', 'S_B', 'dMBNL1_giunz', 'dMBNL2_giunz']].round(3).to_string(index=False))
    f = D + 'apl/deseq_mbnl.tsv'
    if _os.path.exists(f):
        R = pd.read_csv(f, sep='\t'); W = R.pivot_table(index=['parte', 'studio', 'confronto'], columns='gene', values='log2FC'); Wp = R.pivot_table(index=['parte', 'studio', 'confronto'], columns='gene', values='padj')
        M = O.merge(W.reset_index(), on=['parte', 'studio', 'confronto'], how='left')
        for g in ('MBNL1', 'MBNL2'): M[g + '_usato'] = M[g].where(M[g].notna(), M[f'd{g}_giunz']); M[g + '_fonte'] = np.where(M[g].notna(), 'DESeq2', 'giunzioni')
        M['S_da_MBNL1'] = K * M.MBNL1_usato; M['quota'] = M.S_da_MBNL1 / M.S; M.to_csv(D + 'apl/culture_mbnl.csv', index=False)
        print('\n== A5, MBNL negli stessi confronti (log2FC di DESeq2 dove i campioni sono in ARCHS4; altrimenti stima dalle giunzioni)')
        cols = ['parte', 'verdetto', 'studio', 'confronto', 'S', 'MBNL1_usato', 'MBNL1_fonte', 'MBNL2_usato', 'quota'] + [c for c in ('MBNL3', 'MKI67', 'ITGAM', 'CEBPE', 'RARB', 'CD44') if c in M.columns]
        print(M[cols].round(2).to_string(index=False))
        m1 = M[(M.parte == 'A1') & (M.verdetto == 'si')]
        for g in ('MBNL1', 'MBNL2'):
            v = m1[g + '_usato'].dropna(); ok = (v > 0).mean() >= .8 and v.median() >= .5
            print(f"   {g} in A1: su in {int((v > 0).sum())} confronti su {len(v)} (atteso >= 80%) | mediana {v.median():+.2f} (atteso >= +0,5) | solo DESeq2: {m1[g].dropna().round(2).tolist()} -> {'SOSTENUTA' if ok else 'NON SOSTENUTA'}")
            h = M[(M.parte == 'A3-HL60') & (M.verdetto == 'si')][g + '_usato'].dropna(); print(f"   {g} in HL-60: su in {int((h > 0).sum())} su {len(h)} | mediana {h.median():+.2f}")
        print(f"   quota di S spiegata dalla quantita' di MBNL1 (pendenza {K}): A1 mediana {m1.quota.median():.2f}; HL-60 {M[(M.parte == 'A3-HL60') & (M.verdetto == 'si')].quota.median():.2f}")
        v = M[(M.verdetto == 'si') & M.S.notna() & M.MBNL1_usato.notna()]; print(f"   fra tutti i {len(v)} confronti con verdetto: Spearman S contro variazione di MBNL1 {stats.spearmanr(v.S, v.MBNL1_usato)[0]:+.2f}, di MBNL2 {stats.spearmanr(v.S, v.MBNL2_usato)[0]:+.2f}")
    raise SystemExit

if sys.argv[1] == 'pazienti':
    Z = pd.read_csv(D + 'apl/patients.csv'); runs = [r for r in Z.run if leggi(r) is not None]; print('pazienti con misura:', len(runs), 'su', len(Z))
    ids = list(range(len(P))); INC = np.array([[leggi(r).get(f'P|{i}|inc', 0.0) for i in ids] for r in runs]); SK = np.array([[leggi(r).get(f'P|{i}|sk', 0.0) for i in ids] for r in runs]); cov = INC + SK
    fisso = np.flatnonzero((cov >= 10).mean(axis=0) >= .9); print('insieme fisso: esoni con copertura >= 10 in almeno il 90% dei pazienti:', len(fisso), 'su', len(P), '(ne servono 10)')
    if len(fisso) < 10: print('NON VALUTABILE'); raise SystemExit
    psi = np.where(cov >= 10, INC / np.where(cov > 0, cov, 1), np.nan)[:, fisso]; ori = np.where(P.segno.values[fisso] > 0, psi, 1 - psi)
    nok = np.isfinite(ori).sum(axis=1); sc = np.where(nok >= .8 * len(fisso), np.nanmean(ori, axis=1), np.nan)
    T = pd.DataFrame({'run': runs, 'esoni': nok, 'punteggio': sc}).merge(Z[['run', 'sample_alias', 'sample_title']], on='run'); T = T.rename(columns={'sample_alias': 'gsm'})
    T['MBNL1_giunz'] = [stima([r], 'MBNL1') for r in runs]; T['MBNL2_giunz'] = [stima([r], 'MBNL2') for r in runs]
    ff = [fusione([r]) for r in runs]; T['fusione'] = [x[0] for x in ff]; T['cov_fus'] = [x[1] for x in ff]; T['logF'] = [x[2] if x[1] >= 3 else np.nan for x in ff]
    T['tipo'] = ['lunga (bcr1)' if 'PMLe6' in x[0] and x[1] >= 3 else 'corta (bcr3)' if 'PMLe3' in x[0] and x[1] >= 3 else 'altra' if x[1] >= 3 else 'non trovata' for x in ff]
    X = pd.read_parquet(D + 'apl/expression_patients.parquet'); X = X.loc[:, [g for g in T.gsm if g in X.columns]]; cpm = X / X.sum() * 1e6; cpm = cpm[cpm.median(axis=1) >= 5]; L = np.log2(cpm + 1)
    T = T[T.gsm.isin(L.columns) & T.punteggio.notna()].reset_index(drop=True); L = L[T.gsm]; print('pazienti con punteggio ed espressione:', len(T), '| geni espressi (CPM mediano >= 5):', len(L))
    for g in ('MBNL1', 'MBNL2', 'MBNL3', 'MKI67'): T[g] = L.loc[g].values if g in L.index else np.nan
    def comp(geni): g = [x for x in geni if x in L.index]; z = L.loc[g]; z = z.sub(z.mean(axis=1), axis=0).div(z.std(axis=1), axis=0); return z.mean().values
    T['non_leucemiche'] = comp(['CD3E', 'CD3D', 'CD2', 'CD79A', 'MS4A1', 'NKG7', 'HBB', 'HBA1', 'GYPA', 'ALAS2'])
    rk = L.rank(axis=1).values; rs = stats.rankdata(T.punteggio.values); rk = rk - rk.mean(axis=1, keepdims=True); rs = rs - rs.mean()
    rho = (rk @ rs) / np.sqrt((rk ** 2).sum(axis=1) * (rs ** 2).sum()); RHO = pd.Series(rho, index=L.index).sort_values()
    rng = np.random.default_rng(0)
    def perm(x, y, B_=20000, coda='neg'):
        r0 = stats.spearmanr(x, y)[0]; rx = stats.rankdata(x); ry = stats.rankdata(y); rx = rx - rx.mean(); ry = ry - ry.mean(); den = np.sqrt((rx ** 2).sum() * (ry ** 2).sum())
        rp = np.array([(rx @ rng.permutation(ry)) / den for _ in range(B_)]); return r0, ((rp <= r0).sum() + 1) / (B_ + 1) if coda == 'neg' else ((rp >= r0).sum() + 1) / (B_ + 1)
    print(f"\n== P1: punteggio del pannello ({len(fisso)} esoni) contro MBNL1")
    for g in ('MBNL1', 'MBNL2'):
        r0, p0 = perm(T.punteggio.values, T[g].values); pos = int(RHO.index.get_loc(g)) + 1
        print(f"   {g}: Spearman {r0:+.3f}, p di permutazione a una coda {p0:.2g} | posizione {pos} su {len(RHO)} ({100 * pos / len(RHO):.2f}% dal lato negativo)")
    r0, p0 = perm(T.punteggio.values, T.MBNL1.values); pos = int(RHO.index.get_loc('MBNL1')) + 1
    print(f"   regola: Spearman <= -0,30 con p < 0,01 e MBNL1 nel 2% piu' estremo -> {'PASSA' if (r0 <= -.30 and p0 < .01 and pos / len(RHO) <= .02) else 'NON PASSA'}")
    print('   primi 15 geni (legame negativo):', ', '.join(f'{g} {v:+.2f}' for g, v in RHO.head(15).items())); print('   ultimi 15 (positivo):', ', '.join(f'{g} {v:+.2f}' for g, v in RHO.tail(15).items()))
    def parz(x, y, cov_):
        A = np.column_stack([np.ones(len(x))] + [stats.rankdata(c) for c in cov_]); rx = stats.rankdata(x); ry = stats.rankdata(y)
        ex = rx - A @ np.linalg.lstsq(A, rx, rcond=None)[0]; ey = ry - A @ np.linalg.lstsq(A, ry, rcond=None)[0]; return np.corrcoef(ex, ey)[0, 1]
    print(f"   descrittivo: MBNL1 stimata dalle giunzioni contro MBNL1 di ARCHS4: Spearman {stats.spearmanr(T.MBNL1_giunz, T.MBNL1)[0]:+.2f}; punteggio contro MBNL1 dalle giunzioni {stats.spearmanr(T.punteggio, T.MBNL1_giunz)[0]:+.2f}")
    print(f"   descrittivo: a cellule non leucemiche ferme {parz(T.punteggio, T.MBNL1, [T.non_leucemiche]):+.3f}; con anche MKI67 {parz(T.punteggio, T.MBNL1, [T.non_leucemiche, T.MKI67]):+.3f} | MBNL1 contro cellule non leucemiche {stats.spearmanr(T.MBNL1, T.non_leucemiche)[0]:+.2f}; punteggio contro cellule non leucemiche {stats.spearmanr(T.punteggio, T.non_leucemiche)[0]:+.2f}")
    print(f"   punteggio: mediana {T.punteggio.median():.3f} (dal 10° al 90° percentile {T.punteggio.quantile(.1):.3f}-{T.punteggio.quantile(.9):.3f}) | MBNL1 varia di {2 ** (T.MBNL1.quantile(.9) - T.MBNL1.quantile(.1)):.1f} volte fra 10° e 90° percentile")
    print('\n== P2 (descrittivo): RNA di fusione misurato direttamente'); print('   tipo di giunzione:', T.tipo.value_counts().to_dict(), '| giunzioni:', T[T.cov_fus >= 3].fusione.value_counts().head(6).to_dict())
    F_ = T[T.logF.notna()]
    for g in ('MBNL1', 'MBNL2', 'punteggio', 'non_leucemiche'): print(f"   log F contro {g}: Spearman {stats.spearmanr(F_.logF, F_[g])[0]:+.3f}" + (f"; a cellule non leucemiche ferme {parz(F_.logF, F_[g], [F_.non_leucemiche]):+.3f}" if g != 'non_leucemiche' else ''))
    a = T[T.tipo == 'lunga (bcr1)']; b = T[T.tipo == 'corta (bcr3)']
    for g in ('punteggio', 'MBNL1', 'MBNL2'): print(f"   forma lunga ({len(a)}) contro corta ({len(b)}), {g}: mediane {a[g].median():.3f} e {b[g].median():.3f}, Mann-Whitney p {stats.mannwhitneyu(a[g], b[g]).pvalue:.3g}")
    T.to_csv(D + 'apl/patients_result.csv', index=False); RHO.rename('rho').to_csv(D + 'apl/patients_genes.csv')
