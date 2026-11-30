import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Test SITI (rule in the work log, 29/11/2026): sequence type (repeated GGAA or single ETS site)
# at the points where the fusion protein binds (SK-N-MC, GSE61944), near MBNL1 and MBNL2.
# usage: python fusion_binding_site_types.py  -> results/sites.log, results/sites_peaks.csv
import sys, re, gzip, struct, warnings, numpy as np, pandas as pd, pybigtools
from scipy import stats
warnings.filterwarnings('ignore'); sys.stdout.reconfigure(encoding='utf-8')
B = RADICE + 'chip/'; W = 200; MARG = 300

class TwoBit:  # same reader as motifs_archive.py
    def __init__(s, p):
        s.f = open(p, 'rb'); sig, ver, n, _ = struct.unpack('<IIII', s.f.read(16)); s.ix = {}
        for _ in range(n):
            l = s.f.read(1)[0]; nm = s.f.read(l).decode(); s.ix[nm] = struct.unpack('<I', s.f.read(4))[0]
        s.h = {}
    def hdr(s, c):
        if c not in s.h:
            f = s.f; f.seek(s.ix[c]); size = struct.unpack('<I', f.read(4))[0]; nb = struct.unpack('<I', f.read(4))[0]; f.seek(8 * nb, 1)
            mb = struct.unpack('<I', f.read(4))[0]; f.seek(8 * mb, 1); f.read(4); s.h[c] = (size, f.tell())
        return s.h[c]
    def get(s, c, a, b):
        size, off = s.hdr(c); a = max(a, 0); b = min(b, size); s.f.seek(off + a // 4)
        raw = np.frombuffer(s.f.read((b + 3) // 4 - a // 4 + 1), dtype=np.uint8)
        v = np.stack([(raw >> 6) & 3, (raw >> 4) & 3, (raw >> 2) & 3, raw & 3], 1).ravel()[a % 4:a % 4 + b - a]
        return ''.join(np.array(list('TCAG'))[v])

# hg38 -> hg19 chain read in reverse: from an hg19 position to the hg38 position
def leggi_catene(p):
    C = {}; cur = None
    with gzip.open(p, 'rt') as f:
        for line in f:
            if line.startswith('chain'):
                x = line.split(); cur = None
                if x[4] == '+' and x[9] == '+':
                    cur = [float(x[1]), x[2], [], [], []]; C.setdefault(x[7], []).append(cur); tpos = int(x[5]); qpos = int(x[10])
                continue
            if cur is None or not line.strip():
                continue
            v = [int(y) for y in line.split()]
            cur[2].append(qpos); cur[3].append(qpos + v[0]); cur[4].append(tpos)
            if len(v) == 3:
                tpos += v[0] + v[1]; qpos += v[0] + v[2]
    for q in C:
        C[q] = sorted([(c[0], c[1], np.array(c[2]), np.array(c[3]), np.array(c[4])) for c in C[q]], key=lambda c: -c[0])
    return C
CAT = leggi_catene(RADICE + 'clip/hg38ToHg19.over.chain.gz')
def a38(ch, pos):
    pos = np.asarray(pos, dtype=np.int64); oc = np.array([''] * len(pos), dtype=object); op = np.full(len(pos), -1, dtype=np.int64)
    for score, tn, qs, qe, ts in CAT.get(ch, []):
        todo = np.where(op < 0)[0]
        if len(todo) == 0:
            break
        pp = pos[todo]; i = np.searchsorted(qs, pp, 'right') - 1; ic = np.clip(i, 0, None)
        ok = (i >= 0) & (pp < qe[ic])
        op[todo[ok]] = ts[ic[ok]] + (pp[ok] - qs[ic[ok]]); oc[todo[ok]] = tn
    return oc, op

c0, p0 = a38('chr3', [151969600])
print('controllo catena: hg19 chr3:151969600 ->', c0[0], p0[0], '| differenza', p0[0] - 151969600, '(attesa 282211)')
assert c0[0] == 'chr3' and p0[0] - 151969600 == 282211
tb = TwoBit(DATI + 'genomi/hg38.2bit')
RIP = re.compile('(?:GGAA){4,}|(?:TTCC){4,}'); ETS = re.compile('CCGGAA[GA]|[CT]TTCCGG')
def classe(sq):
    if RIP.search(sq): return 'ripetuto'
    if ETS.search(sq): return 'singolo'
    return 'altro'

# signals: maximum per 200-base window
T = {'A673': 'GSM1517562_A673.FLI1.bw', 'SKNMC': 'GSM1517537_SKNMC.FLI1.bw', 'shGFP': 'GSM1517546_SKNMC.shGFP96.FLI1.bw',
     'shFLI1': 'GSM1517555_SKNMC.shFLI196.FLI1.bw', 'WCE': 'GSM1517543_SKNMC.WCE.bw'}
CH = ['chr%d' % i for i in range(1, 23)] + ['chrX']; V = {}
for n, u in T.items():
    b = pybigtools.open(B + u); ch = b.chroms(); V[n] = {}
    for c in CH:
        L = ch[c] // W * W; V[n][c] = np.nan_to_num(np.array(b.values(c, 0, L, bins=L // W, summary='max', fillna=0))).astype(np.float32)
    print('letto', n, flush=True)
cat = lambda n: np.concatenate([V[n][c] for c in CH])
Q = {'g999': np.quantile(cat('shGFP'), .999), 'g99': np.quantile(cat('shGFP'), .99), 's99': np.quantile(cat('SKNMC'), .99),
     's95': np.quantile(cat('SKNMC'), .95), 'a99': np.quantile(cat('A673'), .99)}
print('soglie', {k: round(float(v), 3) for k, v in Q.items()})
def allarga(x):
    y = x.copy(); y[1:] = np.maximum(y[1:], x[:-1]); y[:-1] = np.maximum(y[:-1], x[1:]); return y

def picchi(nome, maschera):
    righe = []
    for c in CH:
        k = maschera(c); i = np.where(k)[0]
        if len(i) == 0: continue
        rotte = np.where(np.diff(i) > 1)[0]; ini = i[np.r_[0, rotte + 1]]; fin = i[np.r_[rotte, len(i) - 1]]
        for a, z in zip(ini, fin):
            j = a + int(np.argmax(V['shGFP'][c][a:z + 1]))
            righe.append(dict(insieme=nome, chr=c, inizio=int(a * W), fine=int((z + 1) * W), shGFP=float(V['shGFP'][c][j]),
                              shFLI1=float(V['shFLI1'][c][j]), WCE=float(V['WCE'][c][j]), SKNMC=float(V['SKNMC'][c][j]), A673=float(V['A673'][c][j])))
    return pd.DataFrame(righe)
dip = lambda c, qg, qs: (V['shGFP'][c] >= qg) & (V['shFLI1'][c] <= .5 * V['shGFP'][c]) & (V['shGFP'][c] >= 3 * V['WCE'][c]) & (allarga(V['SKNMC'][c]) >= qs)
P = pd.concat([picchi('severo', lambda c: dip(c, Q['g999'], Q['s99'])),
               picchi('largo', lambda c: dip(c, Q['g99'], Q['s95'])),
               picchi('A673', lambda c: (V['A673'][c] >= Q['a99']) & (V['A673'][c] >= 3 * V['WCE'][c]))], ignore_index=True)

# sequence of each peak (peak +/- 300 bases), in hg38
cl = []
for r in P.itertuples():
    cc, pp = a38(r.chr, [r.inizio - MARG, r.fine + MARG])
    if cc[0] != r.chr or cc[1] != r.chr or pp[0] < 0 or pp[1] < 0 or not (0.5 < (pp[1] - pp[0]) / (r.fine - r.inizio + 2 * MARG) < 1.5):
        cl.append('non_mappato'); continue
    cl.append(classe(tb.get(r.chr, int(pp[0]), int(pp[1])).upper()))
P['classe'] = cl
for n, g in P.groupby('insieme', sort=False):
    print(f'\ninsieme {n}: {len(g)} picchi |', g.classe.value_counts().to_dict())

# genes (hg19) and expression when the fusion is silenced (median of the 14 silencing experiments)
R = pd.read_csv(gzip.open(B + 'ann/refGene_hg19.txt.gz', 'rt'), sep='\t', header=None, usecols=[1, 2, 3, 4, 5, 12], names=['tx', 'chr', 'strand', 'a', 'e', 'gene'])
R = R[R.chr.isin(CH) & R.tx.str.startswith('NM_')]
Gn = R.groupby('gene').agg(chr=('chr', 'first'), strand=('strand', 'first'), a=('a', 'min'), e=('e', 'max')).reset_index()
Gn = Gn[(Gn.e - Gn.a) < 3e6].copy(); Gn['tss'] = np.where(Gn.strand == '+', Gn.a, Gn.e)
F = pd.read_csv(RADICE + 'ewing14/signature_ewing_all_genes.tsv', sep='\t', index_col=0)
Gn['med'] = Gn.gene.map(F['med'])
TS = {c: g.sort_values('tss') for c, g in Gn.groupby('chr')}
def vicino(r):
    g = TS.get(r.chr)
    if g is None: return None, None
    m = (r.inizio + r.fine) // 2; d = np.abs(g.tss.values - m); i = int(np.argmin(d))
    return (g.gene.values[i], int(d[i])) if d[i] <= 50000 else (None, None)
vv = [vicino(r) for r in P.itertuples()]; P['gene_vicino'] = [v[0] for v in vv]; P['distanza'] = [v[1] for v in vv]
P['med'] = P.gene_vicino.map(F['med'])
P['verso'] = np.where(P.med <= -1, 'acceso', np.where(P.med >= 1, 'spento', ''))
P.to_csv(RADICE + 'results/sites_peaks.csv', index=False)

print('\nVALIDITA (insieme largo; acceso = la fusione lo accende, cioe\' scende quando la fusione e\' spenta)')
L = P[(P.insieme == 'largo') & (P.verso != '')]
tab = pd.crosstab(L.classe, L.verso).reindex(index=['ripetuto','singolo','altro','non_mappato'], columns=['acceso','spento'], fill_value=0); print(tab.to_string())
a1, s1 = tab.loc['ripetuto', 'acceso'], tab.loc['ripetuto', 'spento']; a2, s2 = tab.loc['singolo', 'acceso'], tab.loc['singolo', 'spento']
orr, pv = stats.fisher_exact([[a1, s1], [a2, s2]], alternative='greater')
valida = pv < 0.01 and a1 / (a1 + s1) > a2 / (a2 + s2)
print(f'quota vicino a geni accesi: ripetuti {a1/(a1+s1):.2f} ({a1} su {a1+s1}) | singoli {a2/(a2+s2):.2f} ({a2} su {a2+s2}) | OR {orr:.2f}, p {pv:.2g} ->', 'VALIDA' if valida else 'NON VALIDA')
for n in ['severo', 'A673']:
    L2 = P[(P.insieme == n) & (P.verso != '')]; t2 = pd.crosstab(L2.classe, L2.verso)
    print(f'  (descrittivo, {n})', {k: t2.loc[k].to_dict() for k in t2.index})

print('\nMBNL1 e MBNL2: picchi entro 100 kb dal gene (hg19)')
for g in ['MBNL1', 'MBNL2']:
    r = Gn[Gn.gene == g].iloc[0]; print(f'\n{g} {r.chr}:{r.a}-{r.e} {r.strand} | mediana quando la fusione e\' spenta {F["med"].get(g, np.nan):+.2f}')
    m = P[(P.chr == r.chr) & (P.fine >= r.a - 1e5) & (P.inizio <= r.e + 1e5)]
    if len(m) == 0: print('   nessun picco in nessun insieme')
    for x in m.itertuples():
        dove = 'nel gene' if r.a <= x.inizio <= r.e else 'fuori'
        print(f'   {x.insieme:6s} {x.chr}:{x.inizio}-{x.fine} {dove}, {abs(x.inizio - r.tss)/1000:.0f} kb dall\'inizio | {x.classe:9s} | shGFP {x.shGFP:.1f} shFLI1 {x.shFLI1:.1f} WCE {x.WCE:.1f} SKNMC {x.SKNMC:.1f} A673 {x.A673:.1f}')

print('\nCONFRONTO: quota di geni con almeno un picco singolo (e ripetuto) entro 100 kb, insieme largo')
Lg = P[P.insieme == 'largo']
def conta(cls):
    out = {}
    for c, g in Gn.groupby('chr'):
        pk = Lg[(Lg.chr == c) & (Lg.classe == cls)]; mid = ((pk.inizio + pk.fine) // 2).values
        for row in g.itertuples():
            out[row.gene] = bool(((mid >= row.a - 1e5) & (mid <= row.e + 1e5)).any())
    return pd.Series(out)
Sg, Rg = conta('singolo'), conta('ripetuto')
gr = {'spenti dalla fusione (mediana >= +1)': Gn.med >= 1, 'accesi dalla fusione (mediana <= -1)': Gn.med <= -1, 'non cambiano (|mediana| < 0,2)': Gn.med.abs() < 0.2}
for nome, mk in gr.items():
    gg = Gn.gene[mk.values]
    print(f'  {nome}: {len(gg)} geni | con picco singolo {Sg[gg].mean():.1%} | con picco ripetuto {Rg[gg].mean():.1%}')
