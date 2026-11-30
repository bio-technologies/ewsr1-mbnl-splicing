import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test CI (rule in the work log, 29/11/2026): reading of the corto network built on Ewing cells in culture (screens/coexpression_edges.tsv).
# usage: python coexpression_network_evaluate.py -> screens/coexpression_result.log, screens/coexpression_candidates.csv
import re, sys, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
A = pd.read_csv(RADICE + 'screens/coexpression_edges.tsv', sep='\t'); Lv = pd.read_csv(RADICE + 'screens/coexpression_level.tsv', sep='\t').set_index('gene').livello
F = pd.read_csv(RADICE + 'ewing14/signature_ewing_all_genes.tsv', sep='\t', index_col=0); FD = pd.read_csv(RADICE + 'dsrct/signature_v_all_genes.tsv', sep='\t', index_col=0)
LI = pd.read_csv(RADICE + 'screens/lincs_knockdown_MBNL2.csv', index_col=0); LI1 = pd.read_csv(RADICE + 'screens/lincs_knockdown_MBNL1.csv', index_col=0); AR = pd.read_csv(RADICE + 'archive_mbnl_changes.csv')
ACC = set(F.index[F.med <= -1])
tfs = A.tf.unique(); print(f'regoloni {len(tfs)} | archi {len(A)} | bersagli per regolone: mediana {A.groupby("tf").size().median():.0f} | fattori accesi dalla fusione fra i centroidi: {len(set(tfs) & ACC)}')
neg = A[A.modo < 0]; cnt = neg[neg.tf.isin(ACC)].groupby('bersaglio').size()
KD = r'(?:si|sh|KD|knock|KO|CRISPR|sg|deplet|silenc|-/-|null|delet)'
pool = Lv.drop([g for g in ('MBNL1', 'MBNL2', 'MBNL3') if g in Lv.index]); dec = pd.qcut(pool, 10, labels=False)
rg = np.random.default_rng(0); out = []
for g, L in (('MBNL2', LI), ('MBNL1', LI1)):
    e = A[A.bersaglio == g].copy(); print(f'\n=== {g} (livello mediano log2 CPM {Lv[g]:.2f}): fattori con {g} fra i bersagli {len(e)}, con verso negativo {int((e.modo < 0).sum())}')
    d = int(pd.qcut(pd.concat([pool, pd.Series({g: Lv[g]})]), 10, labels=False)[g]); cand = dec.index[dec == d].values
    sc = np.array([cnt.get(x, 0) for x in rg.choice(cand, 200, replace=False)]); oss = int(cnt.get(g, 0))
    print(f'  fattori accesi dalla fusione con verso negativo su {g}: {oss} | 200 geni dello stesso decile: mediana {np.median(sc):.0f}, 95 percentile {np.percentile(sc, 95):.0f}, massimo {sc.max()} | quota >= osservato {np.mean(sc >= oss):.3f} ->', 'SPECIALE' if oss > np.percentile(sc, 95) else 'non speciale')
    e['ewing_med'] = e.tf.map(F.med); e['dsrct_kd'] = e.tf.map(FD.med_kd); e['dsrct_ac'] = e.tf.map(FD.med_ac); e['acceso_fusione'] = e.tf.isin(ACC)
    for r in e.itertuples():
        lin = L.loc[r.tf] if r.tf in L.index else None
        pat = re.compile(r'(?<![A-Za-z0-9])' + re.escape(r.tf) + r'(?![A-Za-z0-9])'); ar = AR[AR.trattato.astype(str).str.contains(pat) & AR.trattato.astype(str).str.contains(KD, case=False)]
        col = g
        lincs = lin is not None and lin.media >= 1 and lin.quota_pos >= .75; arch = len(ar) > 0 and ar[col].max() >= .8
        out.append(dict(gene=g, tf=r.tf, modo=r.modo, forza=r.forza, ewing_med=r.ewing_med, dsrct_kd=r.dsrct_kd, dsrct_ac=r.dsrct_ac, acceso_fusione=r.acceso_fusione,
                        lincs_media=(lin.media if lin is not None else np.nan), lincs_linee=(lin.linee if lin is not None else np.nan), lincs_quota=(lin.quota_pos if lin is not None else np.nan),
                        archivio_n=len(ar), archivio_max=(ar[col].max() if len(ar) else np.nan),
                        verdetto=('CANDIDATO FORTE' if (r.modo < 0 and r.acceso_fusione and (lincs or arch)) else ('candidato' if (r.modo < 0 and r.acceso_fusione) else '')) + ('' if (lin is not None or len(ar)) else (', non verificabile' if (r.modo < 0 and r.acceso_fusione) else ''))))
R = pd.DataFrame(out).sort_values(['gene', 'modo']); R.round(3).to_csv(RADICE + 'screens/coexpression_candidates.csv', index=False)
for g in ('MBNL2', 'MBNL1'):
    x = R[R.gene == g]; print(f'\n{g}: tutti i fattori con {g} fra i bersagli (verso negativo prima)'); print(x.drop(columns='gene').round(3).to_string(index=False))
