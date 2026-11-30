import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test W: insulin receptor isoform A (exon 11). Rule in the work log (18/11/2026). usage: python insr_exon11_evaluate.py w1 | w2 | w3
import sys, os, re, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250)
D = RADICE + ''; E = pd.read_csv(D + 'logan_events/events.csv', dtype={'id': str}).set_index('id'); modo = sys.argv[1]
def leggi(run):
    f = D + f'logan_events/{run}.json'
    if not os.path.exists(f): return None
    q = json.load(open(f)); return None if 'errore' in q else q
def somma(runs, ids):
    i = np.zeros(len(ids)); s = np.zeros(len(ids)); manca = 0
    for r in runs:
        q = leggi(r)
        if q is None: manca += 1; continue
        i += [q[k][0] for k in ids]; s += [q[k][1] for k in ids]
    return i, s, manca
def TS(ti, ts, ci, cs, ids):               # as in pilot 22b
    seg = E.loc[ids, 'segno'].values; dk = E.loc[ids, 'dKD'].values; ok = (ti + ts >= 10) & (ci + cs >= 10); n = int(ok.sum())
    if n < 10: return n, np.nan, np.nan
    d = ti[ok] / (ti[ok] + ts[ok]) - ci[ok] / (ci[ok] + cs[ok]); o = d * seg[ok]; r = np.abs(dk[ok]) * seg[ok]
    return n, o.mean() / (o.std(ddof=1) / np.sqrt(n)), (d * r).sum() / (r ** 2).sum()
B = list(E.index[E.gruppo == 'panB']); C = list(E.index[E.gruppo == 'ctrl'])
def confronti(G, chiavi):
    out = []
    for k, g in G.groupby(chiavi, sort=False):
        rt = g[g.lato == 'perdita'].run; rc_ = g[g.lato == 'controllo'].run
        ti, ts, m1 = somma(rt, ['INSR11']); ci, cs, m2 = somma(rc_, ['INSR11']); ok = (ti[0] + ts[0] >= 10) and (ci[0] + cs[0] >= 10)
        pt = ti[0] / (ti[0] + ts[0]) if ti[0] + ts[0] > 0 else np.nan; pc = ci[0] / (ci[0] + cs[0]) if ci[0] + cs[0] > 0 else np.nan
        riga = dict(zip(chiavi, k if isinstance(k, tuple) else (k,))); riga.update(n=f'{len(rt)}v{len(rc_)}', mancanti=m1 + m2, cop_lato1=round(ti[0] + ts[0], 1), cop_ctrl=round(ci[0] + cs[0], 1), psi_lato1=round(pt, 3), psi_ctrl=round(pc, 3), delta=(pt - pc) if ok else np.nan)
        for nome, ids in [('B', B), ('C', C)]:
            a, b_, _ = somma(rt, ids); c, d, _ = somma(rc_, ids); n, T, S = TS(a, b_, c, d, ids); riga.update({f'ev_{nome}': n, f'T_{nome}': T, f'S_{nome}': S})
        out.append(riga)
    return pd.DataFrame(out)

if modo == 'w1':
    G = pd.read_csv(D + 'ewing_groups.csv'); G = G[~((G.studio == 'SRP300739') & G.confronto.str.startswith('A673 (ASP14)'))]      # duplicate of SRP185614, already removed on 16/11
    R = confronti(G, ['studio', 'lab', 'confronto']); M = pd.read_csv(D + 'ewing14/result_comparisons.csv')[['studio', 'confronto', 'S', 'MBNL1', 'MBNL2', 'div']].rename(columns={'S': 'S_pannello'})
    R = R.merge(M, on=['studio', 'confronto'], how='left'); print(R.round(3).to_string(index=False)); R.to_csv(D + 'insr_w1.csv', index=False)
    v = R[R.delta.notna()]; st = v.groupby('studio').delta.mean(); pw = stats.wilcoxon(st, alternative='greater').pvalue if len(st) >= 5 else np.nan
    a = len(v) >= 8 and v.studio.nunique() >= 6; b = (v.delta > 0).mean() >= .8; c = pw < .01; d = v.delta.median() >= .05
    print(f'\nW1: valutabili {len(v)} confronti da {v.studio.nunique()} studi | positivi {(v.delta > 0).sum()} ({100 * (v.delta > 0).mean():.0f}%) | mediana {v.delta.median():+.3f} | per studio positivi {(st > 0).sum()} su {len(st)}, Wilcoxon a una coda p {pw:.4f}')
    print('quota di inclusione mediana: controllo %.3f, gene di fusione spento %.3f' % (v.psi_ctrl.median(), v.psi_lato1.median()))
    print(f'condizioni: valutabili {a} | >=80% positivi {b} | Wilcoxon < 0,01 {c} | mediana >= +0,05 {d} -> W1', 'CONFERMATA' if (a and b and c and d) else ('NON VALUTABILE' if not a else 'NON CONFERMATA'))
    for g in ['MBNL1', 'MBNL2', 'div', 'S_pannello']: print(f'descrittivo: differenza contro {g}: Spearman {stats.spearmanr(v.delta, v[g])[0]:+.2f} (p {stats.spearmanr(v.delta, v[g])[1]:.3f})')
    print('secondo pannello (55 esoni): T mediano %+.2f, S mediano %+.2f, negativi %d su %d | pannello di controllo: T mediano %+.2f, S mediano %+.2f, negativi %d su %d' % (R.T_B.median(), R.S_B.median(), (R.T_B < 0).sum(), R.T_B.notna().sum(), R.T_C.median(), R.S_C.median(), (R.T_C < 0).sum(), R.T_C.notna().sum()))
    print('secondo pannello contro primo pannello (S, tra confronti): Spearman %+.2f' % stats.spearmanr(R.S_B, R.S_pannello, nan_policy='omit')[0])

if modo == 'w2':
    G = pd.read_csv(D + 'dsrct/groups.csv'); R = confronti(G, ['studio', 'tipo', 'confronto']); print(R.round(3).to_string(index=False)); R.to_csv(D + 'insr_w2.csv', index=False)
    v = R[(R.tipo == 'perdita') & R.delta.notna()]; pos = int((v.delta > 0).sum()); need = 7 if len(v) == 8 else len(v)
    print(f'\nW2 spegnimenti: valutabili {len(v)} | positivi {pos} | mediana {v.delta.median():+.3f} -> W2', 'NON VALUTABILE' if len(v) < 6 else ('SOSTENUTA' if (pos >= need and v.delta.median() >= .05) else 'NON SOSTENUTA'))
    w = R[(R.tipo == 'inversa') & R.delta.notna()]; print(f'inversa (gene acceso): valutabili {len(w)} | negativi {(w.delta < 0).sum()} | mediana {w.delta.median():+.3f} ->', 'sostenuta' if (len(w) == 6 and (w.delta < 0).sum() >= 5) else 'non sostenuta')
    for t in ['perdita', 'inversa']:
        q = R[R.tipo == t]; print(f'{t}: secondo pannello T mediano {q.T_B.median():+.2f}, S mediano {q.S_B.median():+.2f}, negativi {(q.T_B < 0).sum()} su {q.T_B.notna().sum()} | controllo T mediano {q.T_C.median():+.2f}, S {q.S_C.median():+.2f}')

if modo == 'w3':
    e = pd.read_csv(D + 'dsrct_tumors/ena.tsv', sep='\t'); e['camp'] = e.sample_title.str.replace(r'_R\d$', '', regex=True)
    R = pd.read_csv(D + 'dsrct_tumors/result.csv', index_col=0); R['paz'] = R.paz.astype(str); ids = list(E.index); camp = sorted(e.camp.unique()); I = {}; S = {}; manc = 0
    for c in camp:
        i, s, m = somma(e[e.camp == c].run_accession, ids); I[c] = i; S[c] = s; manc += m
    I = pd.DataFrame(I, index=ids).T; S = pd.DataFrame(S, index=ids).T; cov = I + S; print('campioni', len(camp), '| corse mancanti', manc)
    X = pd.read_csv(D + 'dsrct_tumors/matrix.txt.gz', sep='\t', index_col=0); X = X.loc[:, ~X.columns.str.startswith('Unnamed')]
    X.index = X.index.str.split('_', n=1).str[1]; X = X.groupby(level=0).sum(); X.columns = X.columns.str.replace(r'_R\d$', '', regex=True); X = X.T.groupby(level=0).sum().T; lc = np.log2(X / X.sum() * 1e6 + 1)
    tum = R.index[R.tessuto == 'DSRCT']; J = json.load(open(D + 'stjude_cloud/signature_h.json'))
    g = [x for x in J['stroma'] if x in lc.index and lc.loc[x, tum].std() > 0]; z = lc.loc[g, tum]; R.loc[tum, 'norm'] = z.sub(z.mean(1), axis=0).div(z.std(1), axis=0).mean().values
    FV = json.load(open(D + 'dsrct_tumors/signature_v.json'))['accesi']; FER = json.load(open(D + 'dsrct_tumors/signature_v_stable.json'))['fermi_tumorali']
    def zm(gs):
        g = [x for x in gs if x in lc.index and lc.loc[x, tum].std() > 0]; z = lc.loc[g, tum]; return z.sub(z.mean(1), axis=0).div(z.std(1), axis=0).mean().values
    R.loc[tum, 'att'] = zm(FV); R.loc[tum, 'pro'] = zm(J['pro']); R.loc[tum, 'pur'] = zm(FER)
    for g_ in ['IGF2', 'IGF1R']: R[g_] = lc.loc[g_, R.index].values
    R['INSR'] = lc.loc['INSR', R.index].values; R['insr_cop'] = cov.loc[R.index, 'INSR11'].values; R['insr_psi'] = (I.loc[R.index, 'INSR11'] / cov.loc[R.index, 'INSR11']).values
    def perm(x, y, n=20000, verso=+1):
        rx = stats.rankdata(x); ry = stats.rankdata(y); r = np.corrcoef(rx, ry)[0, 1]; rng = np.random.default_rng(0)
        return r, float((np.sum([verso * np.corrcoef(rx, rng.permutation(ry))[0, 1] >= verso * r for _ in range(n)]) + 1) / (n + 1))
    def parz(df, y, x, cv):
        rk = df[[y, x] + cv].rank(); Z = np.c_[np.ones(len(rk)), rk[cv].values]; res = lambda v: v - Z @ np.linalg.lstsq(Z, v, rcond=None)[0]
        return np.corrcoef(res(rk[y].values), res(rk[x].values))[0, 1]
    t = R[(R.tessuto == 'DSRCT') & (R.insr_cop >= 10)]; nor = R[R.tessuto != 'DSRCT']
    print(f'tumori valutabili (copertura >= 10): {len(t)} su {int((R.tessuto == "DSRCT").sum())} | pazienti {t.paz.nunique()} | copertura mediana {t.insr_cop.median():.0f} | quota di inclusione: mediana {t.insr_psi.median():.3f}, 10°-90° percentile {t.insr_psi.quantile(.1):.3f}-{t.insr_psi.quantile(.9):.3f}')
    r1, p1 = perm(t.insr_psi.values, t.MBNL1.values); m = t.groupby('paz')[['insr_psi', 'MBNL1', 'MBNL2', 'norm']].mean(); r2, p2 = perm(m.insr_psi.values, m.MBNL1.values)
    print(f'\nW3 CRITERIO: inclusione contro MBNL1 tra i tumori: Spearman {r1:+.3f}, p a una coda {p1:.5f} (attesi >= +0,30 e < 0,01) | per paziente ({len(m)}): {r2:+.3f}, p {p2:.5f} (attesi >= +0,30 e < 0,05) -> W3', 'PASSA' if (r1 >= .30 and p1 < .01 and r2 >= .30 and p2 < .05) else 'NON PASSA')
    print('descrittivi: contro MBNL2 %+.2f | contro punteggio di montaggio (32 esoni) %+.2f | contro cellule normali %+.2f | contro espressione di INSR %+.2f | contro MKI67 %+.2f' % tuple(stats.spearmanr(t.insr_psi, t[c_])[0] for c_ in ['MBNL2', 'punteggio', 'norm', 'INSR', 'MKI67']))
    print('parziale inclusione-MBNL1 con cellule normali ferme: %+.2f | con cellule normali, PTPRC, COL1A1: %+.2f' % (parz(t, 'insr_psi', 'MBNL1', ['norm']), parz(t, 'insr_psi', 'MBNL1', ['norm', 'PTPRC', 'COL1A1'])))
    # W3b (addition written at 02:12 on 19/11, before the end of the measurement): inclusion versus fusion gene activity
    def resr(v, cov):
        Z = np.column_stack([np.ones(len(v))] + [stats.rankdata(c) for c in cov]); r = stats.rankdata(v); return r - Z @ np.linalg.lstsq(Z, r, rcond=None)[0]
    def parzp(y, x, cov, verso, n=20000):
        a = resr(y, cov); b = resr(x, cov); r = np.corrcoef(a, b)[0, 1]; rng = np.random.default_rng(0); return float(r), float((np.sum([verso * np.corrcoef(a, rng.permutation(b))[0, 1] >= verso * r for _ in range(n)]) + 1) / (n + 1))
    mp = t.groupby('paz')[['insr_psi', 'att', 'norm', 'pro', 'pur', 'MBNL1']].mean()
    rb1, pb1 = parzp(t.insr_psi.values, t.att.values, [t.norm.values, t.pro.values], -1); rb2, pb2 = parzp(mp.insr_psi.values, mp.att.values, [mp.norm.values, mp.pro.values], -1)
    print(f'\nW3b: inclusione contro attività del gene di fusione (cellule normali e proliferazione ferme): tra i tumori {rb1:+.3f}, p a una coda {pb1:.5f} (attesi <= -0,30 e < 0,01) | per paziente ({len(mp)}) {rb2:+.3f}, p {pb2:.5f} (attesi <= -0,30 e < 0,05) | semplice {stats.spearmanr(t.insr_psi, t.att)[0]:+.3f} -> W3b', 'PASSA' if (rb1 <= -.30 and pb1 < .01 and rb2 <= -.30 and pb2 < .05) else 'NON PASSA')
    print('   con anche il misuratore di cellule tumorali fermo: %+.3f | inclusione contro MBNL1 con cellule normali e proliferazione ferme: %+.3f | con anche l\'attività ferma: %+.3f' % (parz(t, 'insr_psi', 'att', ['norm', 'pro', 'pur']), parz(t, 'insr_psi', 'MBNL1', ['norm', 'pro']), parz(t, 'insr_psi', 'MBNL1', ['norm', 'pro', 'att'])))
    print('   espressione (log2 CPM, mediana) tumori contro normali: IGF2 %.1f contro %.1f | INSR %.1f contro %.1f | IGF1R %.1f contro %.1f | inclusione contro IGF2 tra i tumori %+.2f' % (t.IGF2.median(), nor.IGF2.median(), t.INSR.median(), nor.INSR.median(), t.IGF1R.median(), nor.IGF1R.median(), stats.spearmanr(t.insr_psi, t.IGF2)[0]))
    w = t[t.groupby('paz').insr_psi.transform('size') >= 2]
    if len(w) >= 6:
        dp = (w.insr_psi - w.groupby('paz').insr_psi.transform('mean')).values; dm = (w.MBNL1 - w.groupby('paz').MBNL1.transform('mean')).values; print(f'dentro lo stesso paziente ({w.paz.nunique()} pazienti, {len(w)} tumori): Spearman {stats.spearmanr(dp, dm)[0]:+.2f}')
    print('tumori contro normali: inclusione mediana %.3f contro %.3f (normali: %s; copertura %s)' % (t.insr_psi.median(), nor.insr_psi.median(), ', '.join('%.2f' % v for v in sorted(nor.insr_psi)), ', '.join('%.0f' % v for v in nor.insr_cop)))
    ter = pd.qcut(t.MBNL1, 3, labels=['MBNL1 basso', 'medio', 'alto']); print('quota di inclusione mediana per terzo di MBNL1:', t.groupby(ter).insr_psi.median().round(3).to_dict())
    # panels (outside the criterion)
    tt = R[R.tessuto == 'DSRCT']
    for nome, ids_ in [('secondo pannello (55 esoni che rispondono a MBNL)', B), ('pannello di controllo (32 esoni che non rispondono, segni a caso)', C)]:
        cv = cov.loc[tt.index, ids_].values; ok = (cv >= 10).mean(0) >= .9; seg = E.loc[ids_, 'segno'].values
        with np.errstate(all='ignore'): psi = I.loc[tt.index, ids_].values / cv
        o = np.where(seg > 0, psi, 1 - psi); o[cv < 10] = np.nan; sc = np.nanmean(o[:, ok], axis=1); r, p = perm(sc, tt.MBNL1.values, verso=-1)
        rp = stats.spearmanr(pd.Series(sc, index=tt.index).groupby(tt.paz).mean(), tt.groupby('paz').MBNL1.mean())[0]
        rng = np.random.default_rng(1); caso = [stats.spearmanr(np.nanmean(np.where(rng.permutation(seg)[ok] > 0, psi[:, ok], 1 - psi[:, ok]), axis=1), tt.MBNL1)[0] for _ in range(2000)]
        print(f'{nome}: eventi {int(ok.sum())} | contro MBNL1 Spearman {r:+.3f} (p a una coda negativa {p:.5f}) | per paziente {rp:+.2f} | contro il primo pannello {stats.spearmanr(sc, tt.punteggio)[0]:+.2f} | con segni rimescolati: media {np.mean(caso):+.2f}, intervallo [{np.percentile(caso, 2.5):+.2f}; {np.percentile(caso, 97.5):+.2f}]')
    R.to_csv(D + 'insr_exon11_tumors.csv')
