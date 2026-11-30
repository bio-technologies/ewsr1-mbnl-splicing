import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# rMATS test (rule in the work log, 29/11/2026, 00:27): our splicing measure (31-mers in Logan assemblies) versus STAR + rMATS
# on the same three experiments. usage: python rmats_compare.py > rmats/result.log   (tables in rmats/<nome>_SE.MATS.JCEC.txt.gz)
import sys, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE
P = pd.read_csv(D + 'signature_panel.csv'); seg = P.segno.values; n_ev = len(P)
P['key'] = list(zip(P.chr, P.b, P.c - 1, P.a - 1, P.d))     # same convention as calibration_rmats.py
NOMI = {'ewing': 'Ewing, A673/ASP14 (SRP185614)', 'ber': 'DSRCT, BER (SRP221999)', 'jn': 'DSRCT, JN-DSRCT-1 (SRP221999)'}; esiti = []
for nome, tit in NOMI.items():
    f = D + f'rmats/{nome}_SE.MATS.JCEC.txt.gz'
    if not _os.path.exists(f): print(tit, ': tabella rMATS mancante'); continue
    L = pd.read_csv(D + f'rmats/list_{nome}.tsv', sep='\t', header=None, names=['lato', 'run', 'f1', 'f2'])
    def somma(runs):
        i = np.zeros(n_ev); s = np.zeros(n_ev)
        for r in runs:
            q = json.load(open(D + f'logan/{r}.json'))
            for n in range(n_ev): i[n] += q[str(n)][0]; s[n] += q[str(n)][1]
        return i, s
    ti, ts = somma(L.run[L.lato == 'perdita']); ci, cs = somma(L.run[L.lato == 'controllo']); okn = (ti + ts >= 10) & (ci + cs >= 10)
    dn = np.where(okn, ti / np.maximum(ti + ts, 1e-9) - ci / np.maximum(ci + cs, 1e-9), np.nan)          # our difference, loss - control
    t = pd.read_csv(f, sep='\t'); t['key'] = list(zip(t.chr, t.exonStart_0base, t.exonEnd, t.upstreamEE, t.downstreamES)); m = t.drop_duplicates('key').set_index('key')
    dr = np.array([m.IncLevelDifference.get(k, np.nan) for k in P.key], float); fdr = np.array([m.FDR.get(k, np.nan) for k in P.key], float)
    print(f'\n== {tit}: esoni a cassetta nella tabella rMATS {len(t)} | esoni della firma ritrovati {int(np.isfinite(dr).sum())} su {n_ev} | leggibili da noi {int(okn.sum())}')
    k = np.isfinite(dr) & np.isfinite(dn); n = int(k.sum())
    if n < 15: print('   meno di 15 esoni in comune: non valutabile'); esiti.append((nome, False, False)); continue
    pe = stats.pearsonr(dn[k], dr[k])[0]; gr = k & ((np.abs(dn) >= .05) | (np.abs(dr) >= .05)); conc = int((np.sign(dn[gr]) == np.sign(dr[gr])).sum())
    c1 = pe >= .90 and conc / max(gr.sum(), 1) >= .90
    print(f'   (1) le due misure: esoni in comune {n} | Pearson {pe:+.3f} (atteso >= 0,90) | stesso segno {conc} su {int(gr.sum())} ({100 * conc / max(gr.sum(), 1):.0f}%; atteso >= 90%) | scarto assoluto mediano {np.median(np.abs(dn[k] - dr[k])):.3f} -> {"SI" if c1 else "NO"}')
    def ST(d, ok):
        o = d[ok] * seg[ok]; T = o.mean() / (o.std(ddof=1) / np.sqrt(ok.sum())); r = np.abs(P.dKD.values[ok]) * seg[ok]; return float((d[ok] * r).sum() / (r ** 2).sum()), float(T), float(stats.t.cdf(T, ok.sum() - 1))
    Sr, Tr, pr = ST(dr, np.isfinite(dr)); Sn, Tn, pn = ST(dn, okn); c2 = Sr <= -.25 and Tr < 0 and pr < .05
    print(f'   (2) con rMATS: S {Sr:+.2f}, T {Tr:+.2f}, p {pr:.4f} su {int(np.isfinite(dr).sum())} esoni (atteso S <= -0,25, T < 0, p < 0,05) -> {"SI" if c2 else "NO"} | con la nostra misura: S {Sn:+.2f}, T {Tn:+.2f} su {int(okn.sum())} esoni')
    v = np.isfinite(dr); att = np.sign(dr[v]) == -seg[v]      # expected direction = opposite to the loss of MBNL
    a = np.abs(t.IncLevelDifference.dropna().values); pc = [100 * np.mean(a < abs(x)) for x in dr[v]]
    print(f'   descrittivo: esoni della firma con FDR < 0,05 nel verso atteso {int(((fdr[v] < .05) & att).sum())} su {int(v.sum())} (nel verso opposto {int(((fdr[v] < .05) & ~att).sum())}) | percentile mediano di |differenza| fra tutti gli esoni a cassetta {np.median(pc):.0f}')
    esiti.append((nome, c1, c2))
print('\nESITO:', 'CONFERMATO con lo strumento standard' if len(esiti) == 3 and all(a and b for _, a, b in esiti) else 'NON confermato per intero', esiti)
