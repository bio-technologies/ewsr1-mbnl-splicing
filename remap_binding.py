import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Public DNA binding sites (ReMap 2022, UCSC API) near MBNL1 and MBNL2. Rule in the work log (28/11/2026, 23:57).
import json, gzip, glob, sys, time, urllib.request, collections, numpy as np
D = RADICE + 'screens/remap/'; _os.makedirs(D, exist_ok=True)
out = open(RADICE + 'screens/remap.log', 'w', encoding='utf-8')
def P(*a):
    print(*a); print(*a, file=out); out.flush()
def leggi(chrom, a, b):
    f = D + '%s_%d_%d.json' % (chrom, a, b)
    if not _os.path.exists(f):
        for t in range(4):
            try:
                x = urllib.request.urlopen('https://api.genome.ucsc.edu/getData/track?genome=hg38;track=ReMapTFs;chrom=%s;start=%d;end=%d' % (chrom, a, b), timeout=180).read()
                json.loads(x); open(f, 'wb').write(x); break
            except Exception as e:
                time.sleep(5)
        else: return None
    return json.load(open(f))['ReMapTFs']
EW = ('A-673', 'A673', 'SK-N-MC', 'TC-71', 'TC-32', 'TC71', 'TC32', 'CHLA', 'RD-ES', 'SK-ES', 'MHH-ES', 'EW-', 'EW5', 'EWS', 'EWING', 'TTC-466', 'POE')
def linea(b):
    u = b.upper()
    for k in EW:
        if k in u: return u.split('-CLONE')[0].split('_')[0].replace('A673', 'A-673')
    return None
def comuni(r):
    # shared sites: FLI1/ERG/EWSR1 summits in Ewing cells within 500 bases, at least 2 lines and 2 studies
    p = sorted((x['thickStart'], linea(x['Biotypes']), x['name'].split('.')[0], x['TF']) for x in r if x['TF'] in ('FLI1', 'ERG', 'EWSR1') and linea(x['Biotypes']))
    siti = []; i = 0
    while i < len(p):
        j = i
        while j + 1 < len(p) and p[j + 1][0] - p[i][0] <= 500: j += 1
        g = p[i:j + 1]
        if len({x[1] for x in g}) >= 2 and len({x[2] for x in g}) >= 2: siti.append((int(np.median([x[0] for x in g])), sorted({x[1] for x in g}), len({x[2] for x in g}), len(g)))
        i = j + 1
    return siti, len(p)
REG = {'MBNL2': ('chr13', 97141833, 97394120, 97222332, '+'), 'MBNL1': ('chr3', 152243631, 152465780, 152268040, '+'), 'NR0B1 (controllo)': ('chrX', 30304206, 30309390, 30309390, '-')}
SOSP = ('HDAC1', 'HDAC2', 'HDAC3', 'KDM1A', 'RCOR1', 'EZH2', 'SUZ12', 'CHD4', 'SIN3A', 'REST', 'NKX2-2', 'BCL11B', 'MYBL2', 'E2F1', 'E2F4', 'FLI1', 'ERG', 'EWSR1', 'WT1', 'MTA2', 'RBBP4')
for g, (c, a, b, tss, st) in REG.items():
    r = leggi(c, a - 100000, b + 100000); P('\n===', g, c, a - 100000, b + 100000, '| picchi', len(r), '| proteine', len({x['TF'] for x in r}), '| tipi di cellula', len({x['Biotypes'] for x in r}))
    ew = [x for x in r if linea(x['Biotypes'])]
    P('   in cellule di Ewing: picchi', len(ew), '|', dict(collections.Counter((x['TF'], linea(x['Biotypes'])) for x in ew).most_common(25)))
    s, n = comuni(r); P('   R1: picchi di FLI1/ERG/EWSR1 in cellule di Ewing:', n, '| SITI COMUNI (>= 2 linee e >= 2 studi):', len(s))
    for v, l, ns, npk in s: P('      %s:%d  (%+.1f kb dall inizio del gene; %s)  linee %s  studi %d  picchi %d' % (c, v, (v - tss) / 1000 * (1 if st == '+' else -1), 'dentro il gene' if a <= v <= b else 'fuori', l, ns, npk))
    pr = [x for x in r if abs(x['thickStart'] - tss) <= 1000]
    P('   R2: promotore (+/- 1 kb): picchi', len(pr), '| proteine', len({x['TF'] for x in pr}))
    P('      sospetti presenti:', {k: len({x['Biotypes'] for x in pr if x['TF'] == k}) for k in SOSP if any(x['TF'] == k for x in pr)}, '(numero di tipi di cellula)')
    P('      in cellule di Ewing:', sorted({(x['TF'], linea(x['Biotypes'])) for x in pr if linea(x['Biotypes'])}))
    if g.startswith('MBNL'):
        # suspects anywhere in the gene +/- 100 kb, in Ewing or neuroblastoma cells
        P('      nel resto della regione, cellule di Ewing, proteine:', dict(collections.Counter(x['TF'] for x in ew).most_common(30)))
# chance control: 40 random genes, region of the same width (mean of the two: about 440 kb) centered on the gene
f = RADICE + 'logan_snp/ncbiRefSeqSelect.txt.gz'
G = [l.split('\t') for l in gzip.open(f, 'rt')]; G = [(x[2], int(x[4]), int(x[5]), x[12]) for x in G if x[2] in ['chr%d' % i for i in range(1, 23)]]
rng = np.random.default_rng(0); ix = rng.choice(len(G), 40, replace=False); ns = []; W = 220000
for i in ix:
    c, a, b, nome = G[i]; m = (a + b) // 2; r = leggi(c, max(0, m - W), m + W)
    if r is None: P('   errore', nome); continue
    s, n = comuni(r); ns.append(len(s))
P('\ncontrollo del caso: %d regioni di 440 kb su geni a caso: con almeno un sito comune %d (%.0f%%); siti per regione mediana %g, massimo %d' % (len(ns), sum(x > 0 for x in ns), 100 * np.mean([x > 0 for x in ns]), np.median(ns), max(ns)))
P('   distribuzione:', sorted(ns))
out.close()
