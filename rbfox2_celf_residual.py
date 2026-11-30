import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test RBF (rule in the work log, 23:37 of 23/11/2026): do RBFOX2 and CELF explain the part of the Ewing shift that
# the amount of MBNL1 does not explain? Imprint of reduced RBFOX2 (ENCODE, K562 and HepG2, from Logan), RBFOX2 eCLIP sites,
# CELF signatures (CELF2 silenced in JSL1; CELF1 ENCODE). usage: python rbfox2_celf_residual.py > results/rbfox2.log
# (the ENCODE runs are listed in encode/rbfox2_file.tsv and their measurements are stored in logan_all_exons/; the scripts that made them are not in this repository)
import sys, gzip, json, bisect, collections, pickle, numpy as np, pandas as pd
from scipy.io import mmread
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE; pd.set_option('display.width', 250)
T = pd.read_parquet(D + 'signature_all_exons.parquet').reset_index(drop=True); n = len(T)


def somma(rs):
    I = np.zeros(n); S = np.zeros(n)
    for r in rs: q = json.load(open(D + f'logan_all_exons/{r}.json')); I += np.array(q['inc'], float); S += np.array(q['sk'], float)
    return I, S


def dpsi(kd, ct, mn=10):
    (a, b), (c, d) = somma(kd), somma(ct); ok = (a + b >= mn) & (c + d >= mn); z = np.full(n, np.nan); z[ok] = a[ok] / (a[ok] + b[ok]) - c[ok] / (c[ok] + d[ok]); return z


def encode(f):
    E = pd.read_csv(D + f, sep='\t', header=None).iloc[:, :8]; E.columns = ['esp', 'ruolo', 'acc', 'file', 'rep', 'sra', 'letture', 'tipo']; E['run'] = E.sra.str.replace('SRA:', '')
    return {e: dpsi(g.run[g.ruolo == 'KD'], g.run[g.ruolo == 'CTRL']) for e, g in E.groupby('esp')}


def media(*v):
    M = np.vstack(v); k = np.isfinite(M).sum(0); return np.where(k > 0, np.nansum(M, 0) / np.maximum(k, 1), np.nan)


rb = encode('encode/rbfox2_file.tsv'); K, H = rb['ENCSR336DFS'], rb['ENCSR767LLP']; RB = media(K, H)
print(f'RBFOX2 ridotta: esoni valutabili K562 {int(np.isfinite(K).sum())}, HepG2 {int(np.isfinite(H).sum())}, impronta (media) {int(np.isfinite(RB).sum())}')
print(f'   esoni con |dPSI| >= 0,05: K562 {int((np.abs(K) >= .05).sum())}, HepG2 {int((np.abs(H) >= .05).sum())}')

# ---------------------------------------------------------------- RBFOX2 eCLIP sites (hg38)
piu = (T.strand == '+').values
T['m_lo'] = np.where(piu, T.b - 250, T.c - 1); T['m_hi'] = np.where(piu, T.b, T.c - 1 + 250)
T['v_lo'] = np.where(piu, T.c - 1, T.b - 250); T['v_hi'] = np.where(piu, T.c - 1 + 250, T.b)
siti = collections.defaultdict(list)
for f in ('ENCFF206RIM', 'ENCFF871NYM'):
    for l in gzip.open(D + f'encode/clip/{f}.bed.gz', 'rt'):
        p = l.rstrip('\n').split('\t'); siti[(p[0], p[5])].append((int(p[1]), int(p[2])))
siti = {k: (sorted(x[0] for x in v), [y[1] for y in sorted(v)]) for k, v in siti.items()}


def tocca(lo, hi):
    out = np.zeros(n, bool)
    for k, r in enumerate(T.itertuples()):
        a, b = getattr(r, lo), getattr(r, hi); s = siti.get((r.chr, r.strand))
        if s is None: continue
        i = bisect.bisect_left(s[0], a - 5000)
        while i < len(s[0]) and s[0][i] <= b:
            if s[1][i] >= a: out[k] = True; break
            i += 1
    return out


monte, valle = tocca('m_lo', 'm_hi'), tocca('v_lo', 'v_hi')
print(f'siti eCLIP di RBFOX2 (K562 + HepG2): esoni con un sito nei 250 nt a monte {int(monte.sum())}, a valle {int(valle.sum())}, entrambi {int((monte & valle).sum())}')

# ---------------------------------------------------------------- R1 validity
print('\n== R1, validita\' dell\'impronta di RBFOX2 ridotta')
m = np.isfinite(K) & np.isfinite(H) & (np.abs(K) >= .05) & (np.abs(H) >= .05); c = int((np.sign(K[m]) == np.sign(H[m])).sum())
pa = stats.binomtest(c, int(m.sum()), .5, alternative='greater').pvalue if m.sum() else np.nan
print(f'  (a) i due esperimenti concordano nel segno in {c} su {int(m.sum())} ({c / max(m.sum(), 1):.0%}), p {pa:.3g} (attesi >= 65% e p < 0,05)')
g = np.isfinite(RB) & (np.abs(RB) >= .05); v = valle & ~monte
tab = [[int((g & v & (RB < 0)).sum()), int((g & v & (RB > 0)).sum())], [int((g & ~valle & ~monte & (RB < 0)).sum()), int((g & ~valle & ~monte & (RB > 0)).sum())]]
orr, pb = stats.fisher_exact(tab, alternative='greater')
print(f'  (b) esoni con sito a valle: scendono {tab[0][0]} e salgono {tab[0][1]}; senza siti: scendono {tab[1][0]} e salgono {tab[1][1]}; OR {orr:.2f}, p {pb:.3g} (atteso p < 0,05)')
mm_ = monte & ~valle; tab2 = [[int((g & mm_ & (RB > 0)).sum()), int((g & mm_ & (RB < 0)).sum())], [tab[1][1], tab[1][0]]]
print(f'      (descrittivo) con sito a monte: salgono {tab2[0][0]} e scendono {tab2[0][1]}; Fisher p {stats.fisher_exact(tab2, alternative="greater")[1]:.3g}')
valida = pb < .05
print('  ->', 'VALIDA' if valida else 'NON VALIDA: R2 e R4 per RBFOX2 non si leggono (riportati lo stesso sotto, come descrizione)')

# ---------------------------------------------------------------- residual and already known footprints
RN = np.load(D + 'results/residual_N.npy'); RA = np.load(D + 'results/residual_A.npy'); b = np.load(D + 'results/ruler.npy'); dp = np.load(D + 'results/dpsi1000.npy')
IMP = pd.read_parquet(D + 'results/imprints.parquet'); TAB = pd.read_csv(D + 'results/imprints.csv')
sp = lambda x, y: (lambda k: (stats.spearmanr(x[k], y[k])[0], int(k.sum())))(np.isfinite(x) & np.isfinite(y))
print('\n== R2, impronta di RBFOX2 ridotta contro il resto (atteso negativo: a gene di fusione spento RBFOX2 lavora di piu\')')
r2 = {}
for et, R in (('N, fuori da A673', RN), ('A, archivio', RA)):
    r, k = sp(R, RB); col = 'resto_N' if et.startswith('N') else 'resto_A'; q = float((TAB[col] <= r).mean())
    r2[et] = (r, q); print(f'  {et}: Spearman {r:+.3f} su {k} esoni | quota delle 125 impronte con valore uguale o piu\' negativo: {q:.3f}')
    rr, kk = sp(np.where(np.abs(dp) >= .10, R, np.nan), RB); print(f'      solo esoni che rispondono a MBNL1: {rr:+.3f} su {kk}')
qs = sorted(v[1] for v in r2.values()); ok2 = all(v[0] <= -.10 for v in r2.values()) and qs[0] <= .05 and qs[1] <= .20
print('  ->', 'PASSA' if ok2 else 'NON PASSA', '(attesi: <= -0,10 in entrambi; sotto il 5% in uno e sotto il 20% nell\'altro)')

# ---------------------------------------------------------------- R3 sites versus residual
print('\n== R3, siti di RBFOX2 contro il resto: a valle -> resto positivo, a monte -> resto negativo')
for et, R in (('N, fuori da A673', RN), ('A, archivio', RA)):
    k = np.isfinite(R) & (np.abs(R) >= .05)
    cv = int((k & valle & ~monte & (R > 0)).sum()); nv = int((k & valle & ~monte).sum()); cm = int((k & monte & ~valle & (R < 0)).sum()); nm = int((k & monte & ~valle).sum())
    tot = nv + nm; con = cv + cm; p = stats.binomtest(con, tot, .5, alternative='greater').pvalue if tot else np.nan
    base_pos = float((R[k] > 0).mean())
    print(f'  {et}: a valle {cv} su {nv} positivi; a monte {cm} su {nm} negativi; concordi {con} su {tot} ({con / max(tot, 1):.0%}), p {p:.3g} | fra tutti gli esoni con |resto| >= 0,05 i positivi sono il {base_pos:.0%}')
    if et.startswith('N'): print('  ->', 'PASSA' if tot >= 15 and con / tot >= .65 and p < .05 else 'NON PASSA', '(attesi: almeno 15 esoni, concordi >= 65%, p < 0,05)')

# ---------------------------------------------------------------- CELF footprints
C = pickle.load(open(D + 'contrasts.pkl', 'rb'))


def delta(cid):
    r = C.loc[cid]; s = r.study
    rr = pd.read_csv(D + f'r3/{s}.RR.gz', sep='\t', usecols=['chromosome', 'start', 'end', 'strand']); mm = mmread(gzip.open(D + f'r3/{s}.MM.gz', 'rb')).tocsr(); ids = gzip.open(D + f'r3/{s}.ID.gz', 'rt').read().split()[1:]
    pos = {(c_, a_, b_, sd): i for i, (c_, a_, b_, sd) in enumerate(zip(rr.chromosome, rr.start, rr.end, rr.strand))}; col = {str(x): j for j, x in enumerate(ids)}
    ix = np.array([[pos.get((q.chr, q.a, q.b, q.strand), -1), pos.get((q.chr, q.c, q.d, q.strand), -1), pos.get((q.chr, q.a, q.d, q.strand), -1)] for q in T.itertuples()]); out = []
    for idl in (r.ids_t, r.ids_c):
        j = [col[str(x)] for x in idl if str(x) in col]; v = np.asarray(mm[:, j].sum(1)).ravel(); gg = lambda k: np.where(ix[:, k] >= 0, v[np.maximum(ix[:, k], 0)], 0.0); out.append(((gg(0) + gg(1)) / 2, gg(2)))
    (a, bb), (c_, dd) = out; ok = (a + bb >= 20) & (c_ + dd >= 20); z = np.full(n, np.nan); z[ok] = a[ok] / (a[ok] + bb[ok]) - c_[ok] / (c_[ok] + dd[ok]); return z


CE2 = delta(83897)                                   # CELF2 silenced in JSL1
ce = encode('encode/celf1_file.tsv'); CE1 = media(media(ce['ENCSR605MFS'], ce['ENCSR351CNN']), ce['ENCSR695XOD'])   # CELF1 reduced, ENCODE

# ---------------------------------------------------------------- R4 the fraction
print('\n== R4, la quota: spostamento osservato fuori da A673 = atteso da MBNL1 + impronte')
N = pd.read_csv(D + 'motifs_other_lines_exons.csv', index_col=0); A = pd.read_csv(D + 'motifs_archive_exons.csv', index_col=0)
cf = pd.read_csv(D + 'ewing14/result_comparisons.csv'); dN = float(cf[~cf.confronto.str.contains('A673')].MBNL1.mean())
L = pd.read_csv(D + 'archive_mbnl_changes.csv').set_index('id'); dA = float(L.reindex([27776, 34706, 35762, 85939, 85938, 107190, 130471, 155394, 155404, 155396]).MBNL1.mean())
OSS = {'N, fuori da A673': (np.where(N.n.reindex(range(n)).fillna(0).values >= 3, N.media.reindex(range(n)).values, np.nan), dN),
       'A, archivio': (np.where(A.n.reindex(range(n)).fillna(0).values >= 4, A.media.reindex(range(n)).values, np.nan), dA)}


def r2(y, X):
    X = np.column_stack([np.ones(len(y))] + list(X)); be = np.linalg.lstsq(X, y, rcond=None)[0]; return 1 - ((y - X @ be) ** 2).sum() / ((y - y.mean()) ** 2).sum()


def aggiunta(o, att, f, extra=()):
    k = np.isfinite(o) & np.isfinite(att) & np.isfinite(f)
    for e in extra: k &= np.isfinite(e)
    if k.sum() < 200: return np.nan, int(k.sum()), np.nan
    base = r2(o[k], [att[k]] + [e[k] for e in extra]); pieno = r2(o[k], [att[k]] + [e[k] for e in extra] + [f[k]])
    X = np.column_stack([np.ones(k.sum()), att[k]] + [e[k] for e in extra] + [f[k]]); be = np.linalg.lstsq(X, o[k], rcond=None)[0]
    return pieno - base, int(k.sum()), float(be[-1])


esito4 = {}
for et, (o, dM) in OSS.items():
    att = b * dM; print(f'\n  --- {et} (variazione media di MBNL1 {dM:+.2f})')
    for sotto, masc in (('tutti gli esoni con righello', np.ones(n, bool)), ('solo esoni che rispondono a MBNL1', np.abs(dp) >= .10)):
        oo = np.where(masc, o, np.nan); k0 = np.isfinite(oo) & np.isfinite(att)
        print(f'    {sotto}: {int(k0.sum())} esoni; R2 del solo atteso da MBNL1 {r2(oo[k0], [att[k0]]):.4f}')
        nullo = np.array([aggiunta(oo, att, IMP[c_].values)[0] for c_ in IMP.columns]); nullo = nullo[np.isfinite(nullo)]
        print(f'      aggiunta di una impronta qualsiasi (le {len(nullo)} della prova IMP): mediana {np.median(nullo):.4f}, 95 percentile {np.percentile(nullo, 95):.4f}, massimo {nullo.max():.4f}')
        for nome, f in (('RBFOX2 ridotta (ENCODE)', RB), ('CELF2 spenta (JSL1)', CE2), ('CELF1 ridotta (ENCODE)', CE1)):
            ag, kk, co = aggiunta(oo, att, f); q = float((nullo >= ag).mean()) if np.isfinite(ag) else np.nan
            ok = np.isfinite(ag) and ag >= .02 and q <= .05
            print(f'      + {nome:26s} aggiunta {ag:.4f} su {kk} esoni | coefficiente {co:+.3f} | quota delle impronte qualsiasi che aggiungono altrettanto {q:.3f} -> {"SPIEGA UNA QUOTA" if ok else "no"}')
            if et.startswith('N') and sotto.startswith('tutti'): esito4[nome] = ok
        k = np.isfinite(oo) & np.isfinite(att) & np.isfinite(RB) & np.isfinite(CE2)
        if k.sum() >= 200:
            a0 = r2(oo[k], [att[k]]); a1 = r2(oo[k], [att[k], RB[k], CE2[k]])
            print(f'      insieme (MBNL1 + RBFOX2 + CELF2) su {int(k.sum())} esoni: R2 da {a0:.4f} a {a1:.4f}; resta non spiegato {1 - a1:.1%} della varianza fra esoni')
print('\nesito R4 (insieme N, tutti gli esoni con righello):', {k: ('spiega una quota' if v else 'no') for k, v in esito4.items()})
