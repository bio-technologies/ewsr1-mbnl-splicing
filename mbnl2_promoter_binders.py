import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test INT3 (rule in the work log, 29/11/2026): proteins that in ReMap 2022 bind at the start of MBNL2 (within 1 kb)
# and that the fusion activates (decrease when the fusion is silenced). Uses the ReMap responses already saved by remap_binding.py in screens/remap/.
# usage: python mbnl2_promoter_binders.py  -> results/promoter_binders.log, results/promoter_binders.csv
import json, glob, gzip, re, sys, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8')
D = RADICE + 'screens/remap/'; TSS = 97222332; MEZZO = 1000
EW = ('A-673', 'A673', 'SK-N-MC', 'TC-71', 'TC-32', 'TC71', 'TC32', 'CHLA', 'RD-ES', 'SK-ES', 'MHH-ES', 'EW-', 'EW5', 'EWS', 'EWING', 'TTC-466', 'POE')
ewing = lambda b: any(k in b.upper() for k in EW)
mb = json.load(open(D + 'chr13_97041833_97494120.json'))['ReMapTFs']
prom = [x for x in mb if abs(x['thickStart'] - TSS) <= MEZZO]
TFm = {}
for x in prom: TFm.setdefault(x['TF'], set()).add(x['Biotypes'])
F = pd.read_csv(RADICE + 'ewing14/signature_ewing_all_genes.tsv', sep='\t', index_col=0)
FD = pd.read_csv(RADICE + 'dsrct/signature_v_all_genes.tsv', sep='\t', index_col=0)
ACC = set(F.index[F.med <= -1])
print(f'promotore di MBNL2 (hg38 chr13:{TSS} +/- {MEZZO}): {len(prom)} picchi, {len(TFm)} proteine; con il gene misurato nella firma di Ewing {sum(t in F.index for t in TFm)}')

# control promoters: RefSeq Select starts of the genes in the 40 random regions (files saved by remap_binding.py)
C = ['bin', 'name', 'chrom', 'strand', 'txStart', 'txEnd', 'cdsStart', 'cdsEnd', 'exonCount', 'exonStarts', 'exonEnds', 'score', 'name2']
S = pd.read_csv(RADICE + 'logan_snp/ncbiRefSeqSelect.txt.gz', sep='\t', header=None, usecols=range(13), names=C)
S = S[S.name.str.startswith('NM_')].drop_duplicates('name2'); S['tss'] = np.where(S.strand == '+', S.txStart, S.txEnd)
ESCLUSI = {'chr13_97041833_97494120', 'chr3_152143631_152565780', 'chrX_30204206_30409390'}
CTRL = []
for f in sorted(glob.glob(D + '*.json')):
    k = _os.path.basename(f)[:-5]
    if k in ESCLUSI: continue
    c, a, b = k.split('_'); a, b = int(a), int(b)
    pk = json.load(open(f))['ReMapTFs']; v = np.array([x['thickStart'] for x in pk]); tf = np.array([x['TF'] for x in pk])
    for r in S[(S.chrom == c) & (S.tss >= a + MEZZO) & (S.tss <= b - MEZZO)].itertuples():
        m = np.abs(v - r.tss) <= MEZZO; CTRL.append((r.name2, set(tf[m])))
print(f'promotori di controllo: {len(CTRL)} (da {len(glob.glob(D + "*.json")) - len(ESCLUSI)} regioni a caso)')
nprot = np.array([len(s) for _, s in CTRL]); occ = np.array([len(s) >= 100 for _, s in CTRL])
print(f'  proteine per promotore: mediana {np.median(nprot):.0f}, 95 percentile {np.percentile(nprot, 95):.0f}; promotori "affollati" (almeno 100 proteine): {occ.sum()}')

# chance control: proteins activated by the fusion per promoter
cnt = np.array([len(s & ACC) for _, s in CTRL]); quota = np.array([len(s & ACC) / len(s) if s else 0 for _, s in CTRL])
mbn = len(set(TFm) & ACC)
print(f'\nCONTROLLO DEL CASO: proteine accese dalla fusione al promotore di MBNL2 {mbn} (quota {mbn/len(TFm):.3f})')
print(f'  promotori di controllo, tutti: mediana {np.median(cnt):.0f}, 95 percentile {np.percentile(cnt, 95):.0f}; MBNL2 oltre il {100*(cnt < mbn).mean():.0f}% dei promotori')
print(f'  solo affollati: mediana {np.median(cnt[occ]):.0f}, 95 percentile {np.percentile(cnt[occ], 95):.0f}; quota mediana {np.median(quota[occ]):.3f}; MBNL2 oltre il {100*(cnt[occ] < mbn).mean():.0f}%')

# candidates
L = pd.read_csv(RADICE + 'screens/lincs_knockdown_MBNL2.csv', index_col=0)
A = pd.read_csv(RADICE + 'archive_mbnl_changes.csv')
KD = r'(?:si|sh|KD|knock|KO|CRISPR|sg|deplet|silenc|-/-|null|delet)'
righe = []
for t in sorted(set(TFm) & ACC):
    fr = np.mean([t in s for _, s in CTRL]); fr_o = np.mean([t in s for (_, s), o in zip(CTRL, occ) if o])
    lin = L.loc[t] if t in L.index else None
    pat = re.compile(r'(?<![A-Za-z0-9])' + re.escape(t) + r'(?![A-Za-z0-9])')
    ar = A[A.trattato.astype(str).str.contains(pat) & A.trattato.astype(str).str.contains(KD, case=False)]
    specifico = fr < 0.25; lincs = (lin is not None and lin.media >= 1 and lin.quota_pos >= 0.75); arch = (len(ar) > 0 and ar.MBNL2.max() >= 0.8)
    righe.append(dict(proteina=t, ewing_med=F.loc[t, 'med'], dsrct_kd=FD.med_kd.get(t, np.nan), dsrct_ac=FD.med_ac.get(t, np.nan),
                      tipi_cellula=len(TFm[t]), in_ewing=any(ewing(b) for b in TFm[t]), quota_ctrl=fr, quota_ctrl_affollati=fr_o,
                      lincs_media=(lin.media if lin is not None else np.nan), lincs_linee=(lin.linee if lin is not None else np.nan), lincs_quota=(lin.quota_pos if lin is not None else np.nan),
                      archivio_n=len(ar), archivio_max=(ar.MBNL2.max() if len(ar) else np.nan),
                      verdetto=('FORTE' if (specifico and (lincs or arch)) else ('specifico' if specifico else 'non specifico')) + ('' if (lin is not None or len(ar)) else ', non verificabile')))
R = pd.DataFrame(righe).sort_values('quota_ctrl'); R.to_csv(RADICE + 'results/promoter_binders.csv', index=False)
pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
print(f'\nCANDIDATI (al promotore di MBNL2 e accesi dalla fusione): {len(R)}')
print(R.round(3).to_string(index=False))
for t in R.proteina[R.verdetto.str.startswith(('FORTE', 'specifico'))]:
    print(f'\n  {t}: tipi di cellula al promotore di MBNL2:', sorted(TFm[t])[:12])
    ar = A[A.trattato.astype(str).str.contains(re.compile(r'(?<![A-Za-z0-9])' + re.escape(t) + r'(?![A-Za-z0-9])'))]
    for x in ar.head(8).itertuples(): print(f'     archivio {x.studio}: MBNL2 {x.MBNL2:+.2f} MBNL1 {x.MBNL1:+.2f} ({x.nt} contro {x.nc}) | {str(x.trattato)[:110]}')
