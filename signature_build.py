import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Pilot 22b, step 1: genome-wide panel (rules in the work log).
import sys, gzip, json, collections, numpy as np, pandas as pd
from scipy.io import mmread
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8')
D = RADICE + ''; rng = np.random.default_rng(0)
M = pd.read_parquet(D + 'meta.parquet').set_index('rail_id')
def carica(p):
    rr = pd.read_csv(D + f'r3/{p}.RR.gz', sep='\t', usecols=['chromosome', 'start', 'end', 'strand'])
    mm = mmread(gzip.open(D + f'r3/{p}.MM.gz', 'rb')).tocsr()
    ids = gzip.open(D + f'r3/{p}.ID.gz', 'rt').read().split()[1:]
    return rr, mm, ids
# --- DM1 study
rr, mm, ids = carica('SRP089788')
desc = [(str(M.sample_title.get(i, '')) + ' | ' + str(M.sample_attributes.get(i, ''))).lower() for i in ids]
def gruppo(d):
    if 'tibialis' not in d: return 0
    if 'control' in d or 'unaffected' in d or 'normal' in d: return 1
    return 2 if ('dm1' in d or 'myotonic' in d) else 0
g = np.array([gruppo(d) for d in desc]); cols = np.where(g > 0)[0]; lab = g[cols] == 2
print('tibiale: DM1', int(lab.sum()), 'sani', int((~lab).sum()))
X = mm[:, cols].toarray().astype(np.float32); keep = X.sum(1) >= 50
rr2 = rr[keep].reset_index(drop=True); X = X[keep]; print('giunzioni con almeno 50 letture', len(rr2))
ev = []
for (ch, sd), q in rr2.groupby(['chromosome', 'strand']):
    by_s = collections.defaultdict(list); by_e = collections.defaultdict(list)
    for i, a, b in zip(q.index.values, q.start.values, q.end.values): by_s[a].append((b, i)); by_e[b].append((a, i))
    for i, a, d in zip(q.index.values, q.start.values, q.end.values):
        for b, i1 in by_s[a]:
            if b >= d: continue
            for c, i2 in by_e[d]:
                if b < c <= b + 502: ev.append((ch, sd, a, b, c, d, i1, i2, i))
print('esoni a cassetta candidati', len(ev))
E = pd.DataFrame(ev, columns=['chr', 'strand', 'a', 'b', 'c', 'd', 'i1', 'i2', 'is'])
inc = (X[E.i1.values] + X[E.i2.values]) / 2; sk = X[E['is'].values]; tot = inc + sk; ok = tot >= 15
n1 = (ok & lab).sum(1); n0 = (ok & ~lab).sum(1); E = E[(n1 >= 8) & (n0 >= 4)].copy(); sel = E.index.values
psi = np.where(ok[sel], inc[sel] / np.maximum(tot[sel], 1), np.nan)
au = []; d = []; p0 = []
for r in psi:
    a = r[lab & ~np.isnan(r)]; b = r[~lab & ~np.isnan(r)]
    au.append(stats.mannwhitneyu(a, b).statistic / (len(a) * len(b))); d.append(a.mean() - b.mean()); p0.append(b.mean())
E['auroc'] = au; E['dDM'] = d; E['psi_sani'] = p0; E = E.reset_index(drop=True); print('valutabili', len(E))
# --- MBNL1+2 silencing study
rk, mk, idk = carica('SRP019989'); tk = [str(M.sample_title.get(i, '')) for i in idk]; print('spegnimento:', tk)
key = {(c, s, a, b): i for i, (c, s, a, b) in enumerate(zip(rk.chromosome, rk.strand, rk.start, rk.end))}
K = mk.toarray().astype(np.float32)
def cnt(ch, sd, a, b): 
    i = key.get((ch, sd, a, b)); return K[i] if i is not None else np.zeros(K.shape[1], np.float32)
linee = {}
for l in ('293T', 'HeLa'):
    kd = [j for j, t in enumerate(tk) if l.lower() in t.lower() and 'mbnl' in t.lower()]; ct = [j for j, t in enumerate(tk) if l.lower() in t.lower() and 'control' in t.lower()]
    linee[l] = (kd[0], ct[0])
dk = np.full((len(E), 2), np.nan)
for n, r in enumerate(E.itertuples()):
    i_ = (cnt(r.chr, r.strand, r.a, r.b) + cnt(r.chr, r.strand, r.c, r.d)) / 2; s_ = cnt(r.chr, r.strand, r.a, r.d); t_ = i_ + s_
    for m, l in enumerate(linee):
        kd, ct = linee[l]
        if t_[kd] >= 20 and t_[ct] >= 20: dk[n, m] = i_[kd] / t_[kd] - i_[ct] / t_[ct]
E['dKD_293T'] = dk[:, 0]; E['dKD_HeLa'] = dk[:, 1]; E['nKD'] = (~np.isnan(dk)).sum(1); E['dKD'] = np.nanmean(np.where(np.isnan(dk), np.nan, dk), axis=1)
E['locus'] = (E.chr + E.strand + ((E.a + E.d) // 2 // 100000).astype(str))
def scegli(Q, nmax, ordine):
    Q = Q.sort_values(ordine, ascending=False); out = []; es = set(); loc = collections.Counter()
    for r in Q.itertuples():
        if any(r.chr == x[0] and not (r.c <= x[1] or r.b >= x[2]) for x in es) or loc[r.locus] >= 2: continue
        es.add((r.chr, r.b, r.c)); loc[r.locus] += 1; out.append(r.Index)
        if len(out) >= nmax: break
    return Q.loc[out]
cand = E[((E.auroc >= .9) | (E.auroc <= .1)) & (E.dDM.abs() >= .10)]
print('cambiano nel DM1:', len(cand), '| valutabili nello spegnimento:', int((cand.nKD > 0).sum()))
same = cand[(cand.nKD > 0)].copy()
sg = np.sign(same.dDM.values); a = same[['dKD_293T', 'dKD_HeLa']].values
conc = np.all(np.isnan(a) | (np.sign(a) == sg[:, None]), axis=1) & (same.dKD.abs().values >= .05)
print('stesso verso e |dPSI| >= 0,05 nello spegnimento:', int(conc.sum()), '| verso opposto con |dPSI| >= 0,05:', int((np.all(np.isnan(a) | (np.sign(a) == -sg[:, None]), axis=1) & (same.dKD.abs().values >= .05)).sum()))
same['absKD'] = same.dKD.abs(); P = scegli(same[conc], 80, 'absKD'); P['segno'] = np.sign(P.dDM).astype(int)
ctrl = E[(E.auroc.between(.4, .6)) & (E.dDM.abs() < .03) & (E.nKD > 0) & (E.dKD.abs() < .03) & E.psi_sani.between(.1, .9)].copy()
ctrl['r'] = rng.random(len(ctrl)); Cn = scegli(ctrl, len(P), 'r'); Cn['segno'] = rng.choice([-1, 1], len(Cn))
print('PANNELLO:', len(P), 'eventi | controllo:', len(Cn)); print(P[['chr', 'b', 'c', 'dDM', 'dKD_293T', 'dKD_HeLa', 'auroc']].round(2).head(15).to_string())
cols = ['chr', 'strand', 'a', 'b', 'c', 'd', 'dDM', 'dKD', 'segno', 'auroc', 'psi_sani', 'locus']
P[cols].to_csv(D + 'signature_panel.csv', index=False); Cn[cols].to_csv(D + 'control_panel.csv', index=False)
