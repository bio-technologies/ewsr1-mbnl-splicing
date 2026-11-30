import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test SE (rule in the work log, 30/11/2026, written before the calculation): all analyses linking the signature to MBNL redone without
# the exon that lies inside the MBNL1 gene (third exon of the signature, index 2 of signature_panel.csv), with the other 31 exons and the same formulas.
#  (a) Ewing sarcoma, fusion silenced: 47 experiments; (b) DSRCT: 8 silencing and 6 expression experiments; (c) shift versus increase of MBNL1;
#  (d) MBNL1 dose curve (rMATS tables of the authors) and fraction explained; (e) known experiments of MBNL loss (Snaptron archive).
# Reads only measurements already in the archive (one per run) and already computed tables. usage: python without_mbnl1_exon.py > results/without_exon.log
import sys, json, re, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 260); pd.set_option('display.max_columns', 40); pd.set_option('display.max_colwidth', 70)
D = RADICE; P = pd.read_csv(D + 'signature_panel.csv'); seg = P.segno.values.astype(float); dKD = P.dKD.values; n_ev = len(P)
ESONE = 2
assert P.chr[ESONE] == 'chr3' and int(P.a[ESONE]) == 152445540, 'il terzo esone della firma non è quello di MBNL1'
TUTTI = np.ones(n_ev, bool); SENZA = TUTTI.copy(); SENZA[ESONE] = False

def TS(ti, ts, ci, cs, tieni, soglia=10):
    """T e S di un esperimento: lato 1 (ti, ts) contro lato 2 (ci, cs); soglia = copertura minima per lato; almeno 10 esoni."""
    ok = (ti + ts >= soglia) & (ci + cs >= soglia) & tieni; n = int(ok.sum())
    if n < 10: return n, np.nan, np.nan
    d = ti[ok] / (ti[ok] + ts[ok]) - ci[ok] / (ci[ok] + cs[ok]); o = d * seg[ok]
    T = o.mean() / (o.std(ddof=1) / np.sqrt(n)); r = np.abs(dKD[ok]) * seg[ok]
    return n, float(T), float((d * r).sum() / (r ** 2).sum())

# ---------- reading of the per-run measurements, in the two formats used
def vecchio(run):                       # logan/<corsa>.json from logan_psi.py: {"0": [inclusion, skipping], ...}
    q = json.load(open(D + f'logan/{run}.json'))
    return None if 'errore' in q else (np.array([q[str(n)][0] for n in range(n_ev)]), np.array([q[str(n)][1] for n in range(n_ev)]))
def nuovo(c):                           # {"c": {"P|n|inc": ..., "P|n|sk": ...}} from logan_km.py and from the reads
    return np.array([c.get(f'P|{n}|inc', 0) for n in range(n_ev)]), np.array([c.get(f'P|{n}|sk', 0) for n in range(n_ev)])
def cartella(cart, run, studio=None):   # as ewing_extension_evaluate.py and all_experiments_evaluate.py
    if cart == 'ewing_extension' and studio == 'SRP665172': fs = [D + f'ewing_extension/ena6/results/{run}_1.json', D + f'ewing_extension/ena6/results/{run}_2.json']
    else:
        f = D + f'{cart}/results/{run}.json'
        if _os.path.exists(f) and 'errore' not in json.load(open(f)): return nuovo(json.load(open(f))['c'])
        fs = [D + f'{cart}/ena/results/{run}_1.json', D + f'{cart}/ena/results/{run}_2.json']
    c = {}
    for f in fs:
        for k, v in json.load(open(f))['c'].items(): c[k] = c.get(k, 0) + v
    return nuovo(c)
def somma(ms):
    i = np.zeros(n_ev); s = np.zeros(n_ev)
    for m in ms:
        if m is not None: i += m[0]; s += m[1]
    return i, s

E = []                                  # one item per experiment: source, study, experiment, type, (ti, ts, ci, cs)
G = pd.read_csv(D + 'ewing_groups.csv')
for (st, nome), g in G.groupby(['studio', 'confronto'], sort=False):
    E.append(('i 14', st, nome, 'spenta', somma(vecchio(r) for r in g[g.lato == 'perdita'].run) + somma(vecchio(r) for r in g[g.lato == 'controllo'].run)))
for cart, geo, rx, sp in (('study2025', 'GSE293629', r'^(CHLA-10|RD-ES|SK-N-MC|MHH|TC-71)', 'KD|siEF1'), ('study2024', 'GSE263504', r'^(EW8|TC71)', 'siEF1')):
    C = pd.read_csv(D + cart + '/runs.tsv', sep='\t'); C['linea'] = C.sample_title.str.extract(rx)[0]; C['sp'] = C.sample_title.str.contains(sp)
    for lin, g in C.groupby('linea', sort=False):
        m = lambda rr: somma(nuovo(json.load(open(D + f'{cart}/results/{r}.json'))['c']) for r in rr)
        E.append(('i 4', geo, lin, 'spenta', m(g[g.sp].run_accession) + m(g[~g.sp].run_accession)))
for cart in ('ewing_extension', 'all_experiments/ewing', 'all_experiments/ewing_before2020'):
    G = pd.read_csv(D + cart + '/groups.csv')
    if _os.path.exists(D + cart + '/runs_excluded.tsv'): G = G[~G.run.isin(pd.read_csv(D + cart + '/runs_excluded.tsv', sep='\t').run)]
    for (st, esp, tipo), g in G.groupby(['studio', 'esperimento', 'tipo'], sort=False):
        if tipo != 'verdetto': continue
        l1 = g.lato.isin({'spento', 'espressa', 'X'})
        try: E.append((cart, st, esp, 'spenta', somma(cartella(cart, r, st) for r in g[l1].run.unique()) + somma(cartella(cart, r, st) for r in g[~l1].run.unique())))
        except FileNotFoundError: pass
G = pd.read_csv(D + 'dsrct/groups.csv')
for (st, tipo, nome), g in G.groupby(['studio', 'tipo', 'confronto'], sort=False):
    E.append(('DSRCT', st, nome, 'spenta' if tipo == 'perdita' else 'espressa', somma(vecchio(r) for r in g[g.lato == 'perdita'].run) + somma(vecchio(r) for r in g[g.lato == 'controllo'].run)))
R = []
for fonte, st, esp, tipo, m in E:
    n32, T32, S32 = TS(*m, TUTTI); n31, T31, S31 = TS(*m, SENZA)
    R.append(dict(fonte=fonte, studio=st, esperimento=esp, tipo=tipo, esoni=n32, T=T32, S=S32, esoni_senza=n31, T_senza=T31, S_senza=S31,
                  esone_leggibile=bool((m[0][ESONE] + m[1][ESONE] >= 10) and (m[2][ESONE] + m[3][ESONE] >= 10))))
R = pd.DataFrame(R)

# ---------- check of the program: with 32 exons it must reproduce the published values
PE = pd.read_csv(D + 'all_experiments/paper_ewing.csv'); DM = pd.read_csv(D + 'dsrct/mbnl.csv')
ew = PE.merge(R[R.fonte != 'DSRCT'], on=['studio', 'esperimento'], how='left', suffixes=('_pubblicato', ''))
ds = DM.merge(R[R.fonte == 'DSRCT'], left_on=['studio', 'confronto'], right_on=['studio', 'esperimento'], how='left', suffixes=('_pubblicato', ''))
print('CONTROLLO DEL PROGRAMMA (con tutti e 32 gli esoni deve ridare i valori pubblicati)')
print(f'  Ewing: esperimenti pubblicati {len(PE)} | ritrovati {int(ew.S.notna().sum())} | differenza massima di S {np.abs(ew.S - ew.S_pubblicato).max():.6f} | di T {np.abs(ew["T"] - ew.T_pubblicato).max():.6f}')
print(f'  DSRCT: esperimenti pubblicati {len(DM)} | ritrovati {int(ds.S.notna().sum())} | differenza massima di S {np.abs(ds.S - ds.S_pubblicato).max():.6f} | di T {np.abs(ds["T"] - ds.T_pubblicato).max():.6f}')
buono = ew.S.notna().all() and ds.S.notna().all() and np.abs(ew.S - ew.S_pubblicato).max() <= 1e-3 and np.abs(ds.S - ds.S_pubblicato).max() <= 1e-3
print('  ->', 'CONTROLLO SUPERATO' if buono else 'CONTROLLO NON SUPERATO: il resto non si legge')

# ---------- (a) Ewing sarcoma
def riga(t, nome):
    v = t[t.T_senza.notna()]
    print(f'  {nome}: {len(t)} esperimenti | con 32 esoni: T < 0 in {int((t["T"] < 0).sum())}, S mediano {t.S.median():+.3f} | senza l\'esone: leggibili {len(v)}, T < 0 in {int((v.T_senza < 0).sum())} '
          f'({100 * (v.T_senza < 0).mean():.0f}%), S mediano {v.S_senza.median():+.3f}')
    return (v.T_senza < 0).mean(), v.S_senza.median()
print('\n(a) SARCOMA DI EWING, FUSIONE SPENTA (attesi senza l\'esone: T < 0 in almeno l\'80% e S mediano <= -0,25)')
q20, m20 = riga(ew[ew.periodo == 'dal 2020'], 'dal 2020'); riga(ew[ew.periodo == 'fino al 2019'], 'fino al 2019'); q47, m47 = riga(ew, 'tutti')
riga(ew[ew.gruppo == 'i 14 fissati prima'], 'i primi 14'); riga(ew[ew.linea != 'A673'], 'linee diverse da A673')
ew['dS'] = ew.S_senza - ew.S; i = ew.dS.abs().idxmax()
print(f'  l\'esone di MBNL1 è leggibile in {int(ew.esone_leggibile.sum())} esperimenti su {len(ew)} | variazione di S togliendolo: mediana {ew.dS.median():+.3f}, la più grande {ew.dS[i]:+.3f} ({ew.studio[i]}, {ew.esperimento[i]})')
cambi = ew[(np.sign(ew["T"]) != np.sign(ew.T_senza)) & ew.T_senza.notna()]
print('  esperimenti in cui cambia il segno di T:', len(cambi), '; '.join(f'{x.studio} {x.esperimento[:30]} ({x["T"]:+.2f} -> {x.T_senza:+.2f})' for _, x in cambi.iterrows()))
a_ok = q20 >= .8 and m20 <= -.25 and q47 >= .8 and m47 <= -.25; print('  ->', 'REGGE' if a_ok else 'NON REGGE')

# ---------- (b) DSRCT
sp = ds[ds.tipo_pubblicato == 'perdita'] if 'tipo_pubblicato' in ds else ds[ds.tipo == 'spenta']; ac = ds[~ds.index.isin(sp.index)]
print('\n(b) DSRCT (attesi senza l\'esone: spegnimenti T < 0 in 8 su 8 e S mediano <= -0,25; accensioni T > 0 in almeno 5 su 6)')
print(f'  spegnimenti: {len(sp)} | con 32 esoni S mediano {sp.S.median():+.3f} | senza l\'esone T < 0 in {int((sp.T_senza < 0).sum())}, S mediano {sp.S_senza.median():+.3f}')
print(f'  accensioni: {len(ac)} | con 32 esoni S mediano {ac.S.median():+.3f} | senza l\'esone T > 0 in {int((ac.T_senza > 0).sum())}, S mediano {ac.S_senza.median():+.3f}')
b_ok = (sp.T_senza < 0).sum() == len(sp) and sp.S_senza.median() <= -.25 and (ac.T_senza > 0).sum() >= 5; print('  ->', 'REGGE' if b_ok else 'NON REGGE')

# ---------- (c) shift versus increase of MBNL1
m = ew[ew.MBNL1.notna() & ew.S_senza.notna()]; r32 = stats.spearmanr(m.S, m.MBNL1); r31 = stats.spearmanr(m.S_senza, m.MBNL1); r2 = stats.spearmanr(m.S_senza, m.MBNL2)
print(f'\n(c) SPOSTAMENTO CONTRO AUMENTO DI MBNL1, {len(m)} esperimenti con l\'espressione (attesi senza l\'esone: rho <= -0,30, p < 0,01)')
print(f'  con 32 esoni rho {r32[0]:+.3f} (p {r32[1]:.4f}) | senza l\'esone rho {r31[0]:+.3f} (p {r31[1]:.4f}) | senza l\'esone, contro MBNL2 {r2[0]:+.3f}')
c_ok = r31[0] <= -.30 and r31[1] < .01; print('  ->', 'REGGE' if c_ok else 'NON REGGE')

# ---------- (d) MBNL1 dose curve (same calculation as calibration_rmats.py and calibration_saturation.py)
EV = pd.read_csv(D + 'logan_calibration/events.csv', dtype={'id': str}); PA = EV[EV.gruppo == 'pannello'].copy()
PA['key'] = list(zip(PA.chr, PA.b, PA.c - 1, PA.a - 1, PA.d)); id_es = 'PAN_%d' % ESONE; assert id_es in set(PA.id)
DOSI = [100, 170, 250, 280, 1000]; SA = json.load(open(D + 'results/calibration_samples.json'))
for x in SA: x['dose'] = float(re.search(r'Doxycyline (\d+)', x['tit']).group(1))
ordine = {d: [x['gsm'] for x in sorted([y for y in SA if y['dose'] == d], key=lambda y: y['tit'])] for d in [0] + DOSI}
PSI = {}
for d in DOSI:
    t = pd.read_csv(D + 'results/cal_rmats/GSE221838_d0_' + ('vs' if d == 280 else 'v') + f'_d{d}_SE.MATS.JCEC.txt.gz', sep='\t')
    mm = dict(zip(zip(t.chr, t.exonStart_0base, t.exonEnd, t.upstreamEE, t.downstreamES), t.itertuples()))
    for _, e in PA.iterrows():
        r = mm.get(e.key)
        if r is None: continue
        for grp, gsms in ((r.IncLevel1, ordine[0]), (r.IncLevel2, ordine[d])):
            for g, v in zip(gsms, [np.nan if v in ('NA', '') else float(v) for v in str(grp).split(',')]):
                if v == v: PSI[(e.id, g)] = v
X = pd.Series(PSI).unstack(); dose = pd.Series({x['gsm']: x['dose'] for x in SA}); sg = PA.set_index('id').segno; kd = PA.set_index('id').dKD
C = pd.read_csv(D + 'results/saturation_curve.csv'); mM = C.groupby('dose').MBNL1_usata.mean(); dM = np.array([mM.loc[float(d)] - mM.loc[0.0] for d in DOSI])
def curva(ids):
    x = X.loc[ids]; ori = x.apply(lambda r: r if sg[r.name] > 0 else 1 - r, axis=1); pan = ori.mean(axis=0, skipna=True)
    rho = stats.spearmanr(dose[pan.index], pan.values)[0]; psi = x.T.join(dose.rename('dose')).groupby('dose').mean().T; Sd = []
    for d in DOSI:
        com = psi.index[psi[float(d)].notna() & psi[0.0].notna()]; dd = (psi.loc[com, float(d)] - psi.loc[com, 0.0]).values; rr = kd[com].values
        Sd.append(float((dd * rr).sum() / (rr ** 2).sum()))
    Sd = np.array(Sd); return rho, Sd, float((Sd * dM).sum() / (dM ** 2).sum())
ids32 = list(X.index); ids31 = [i for i in ids32 if i != id_es]
rho32, S32d, k32 = curva(ids32); rho31, S31d, k31 = curva(ids31)
kpub = json.load(open(D + 'results/calibration_k.json'))['k']
print(f'\n(d) CURVA A DOSI DI MBNL1 (HEK293, rMATS): esoni della firma ritrovati {len(ids32)}; l\'esone di MBNL1 è fra questi: {id_es in ids32}')
print(f'  con l\'esone: rho dose-punteggio {rho32:+.3f}, pendenza {k32:+.4f} (pubblicata {kpub:+.4f}) | senza: rho {rho31:+.3f}, pendenza {k31:+.4f} ({100 * (k31 / kpub - 1):+.1f}%)')
print('  S per dose con l\'esone:', np.round(S32d, 3).tolist(), '| senza:', np.round(S31d, 3).tolist())
p14 = ew[(ew.gruppo == 'i 14 fissati prima') & ew.MBNL1.notna()]
q_ew32 = (kpub * p14.MBNL1 / p14.S).median(); q_ew31 = (k31 * p14.MBNL1 / p14.S_senza).median()
q_ds32 = (kpub * sp.MBNL1 / sp.S).median(); q_ds31 = (k31 * sp.MBNL1 / sp.S_senza).median()
m44 = ew[ew.MBNL1.notna()]; q44_32 = (kpub * m44.MBNL1 / m44.S).median(); q44_31 = (k31 * m44.MBNL1 / m44.S_senza).median()
print(f'  quota spiegata dalla quantità di MBNL1: primi 14 Ewing {q_ew32:.3f} -> senza l\'esone {q_ew31:.3f} | DSRCT {q_ds32:.3f} -> {q_ds31:.3f} | tutti i 44 Ewing {q44_32:.3f} -> {q44_31:.3f}')
print('  (attesi senza l\'esone: rho <= -0,70; pendenza entro il 20%; Ewing 0,28 ± 0,10; DSRCT 0,85 ± 0,20)')
d_ok = rho31 <= -.70 and abs(k31 / kpub - 1) <= .20 and abs(q_ew31 - .28) <= .10 and abs(q_ds31 - .85) <= .20; print('  ->', 'REGGE' if d_ok else 'NON REGGE')

# ---------- (e) known experiments of MBNL loss (Snaptron archive; threshold 20 reads per side as in signature_scan.py)
INC = np.load(D + 'signature_inc.npy'); SK = np.load(D + 'signature_sk.npy'); M = pd.read_parquet(D + 'meta.parquet', columns=['rail_id']); ridx = {r: i for i, r in enumerate(M.rail_id.values)}
CT = pd.read_pickle(D + 'contrasts.pkl'); NO = pd.read_csv(D + 'known_mbnl_loss.csv').set_index('idx'); O = pd.read_pickle(D + 'signature_results.pkl'); righe = []
for i, n in NO.iterrows():
    c = CT.loc[i]; it = [ridx[x] for x in c.ids_t if x in ridx]; ic = [ridx[x] for x in c.ids_c if x in ridx]
    mis = (INC[:, it].sum(1).astype(float), SK[:, it].sum(1).astype(float), INC[:, ic].sum(1).astype(float), SK[:, ic].sum(1).astype(float))
    n32, T32, S32 = TS(*mis, TUTTI, 20); n31, T31, S31 = TS(*mis, SENZA, 20)
    righe.append(dict(idx=i, study=n.study, classe=n.classe, atteso=n.atteso, T=T32, T_pubblicato=O['T'].get(i, np.nan), T_senza=T31, S_senza=S31))
K = pd.DataFrame(righe); v = K[K.T_pubblicato.notna()]; v31 = v[v.T_senza.notna()]
print(f'\n(e) ESPERIMENTI NOTI DI PERDITA DI MBNL: valutabili {len(v)} | differenza massima fra T ricalcolato e pubblicato {np.abs(v["T"] - v.T_pubblicato).max():.6f}')
print(f'  con 32 esoni: segno atteso in {int((np.sign(v["T"]) == v.atteso).sum())} su {len(v)} | senza l\'esone: valutabili {len(v31)}, segno atteso in {int((np.sign(v31.T_senza) == v31.atteso).sum())} (attesi almeno 17)')
e_ok = (np.sign(v31.T_senza) == v31.atteso).sum() >= 17; print('  ->', 'REGGE' if e_ok else 'NON REGGE')

print('\nESITO:', 'TUTTO REGGE SENZA L\'ESONE DI MBNL1' if (buono and a_ok and b_ok and c_ok and d_ok and e_ok) else 'NON TUTTO REGGE: vedi i punti sopra')
out = pd.concat([ew.assign(tumore='Ewing')[['tumore', 'studio', 'esperimento', 'periodo', 'esoni', 'T', 'S', 'esoni_senza', 'T_senza', 'S_senza', 'esone_leggibile', 'MBNL1', 'MBNL2']],
                 ds.assign(tumore='DSRCT', periodo=np.where(ds.index.isin(sp.index), 'spenta', 'espressa'))[['tumore', 'studio', 'esperimento', 'periodo', 'esoni', 'T', 'S', 'esoni_senza', 'T_senza', 'S_senza', 'esone_leggibile', 'MBNL1', 'MBNL2']]])
out.round(6).to_csv(D + 'results/without_exon.csv', index=False)
json.dump(dict(k_senza=k31, k_con=k32, rho_dose_senza=float(rho31), q_ewing14_senza=float(q_ew31), q_dsrct_senza=float(q_ds31), q_ewing44_senza=float(q44_31), rho_mbnl1_senza=float(r31[0]), p_mbnl1_senza=float(r31[1]),
               noti_valutabili_senza=int(len(v31)), noti_segno_senza=int((np.sign(v31.T_senza) == v31.atteso).sum())), open(D + 'results/without_exon.json', 'w'), indent=1)
