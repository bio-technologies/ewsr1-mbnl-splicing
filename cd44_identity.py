import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test CD44-ID (rule in the work log, 01:28 of 24/11/2026): are the CD44-high and CD99-high cells of GSE344416 the same
# individual? 345 common variants counted in the raw reads, plus BRAF V600E.
# usage: python cd44_identity.py > results/cd44_id.log   (the counts of each run are stored in cd44/idq/results; the script that read the runs is not in this repository)
import sys, json, itertools, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE; pd.set_option('display.width', 250)
R = pd.read_csv(D + 'cd44/ena.tsv', sep='\t'); R['pop'] = np.where(R.sample_title.str.contains('CD44'), 'CD44', 'CD99'); R['clone'] = R.sample_title.str.extract(r'clone(\d)')[0]
R['rep'] = R.sample_title.str.extract(r'rep (\d)')[0]; R['nome'] = R['pop'] + ' clone ' + R.clone + ' rep ' + R.rep
Q = {r: json.load(open(D + f'cd44/idq/results/CD44_{r}_1.json'))['c'] for r in R.run_accession}
ids = sorted({k.split('|')[1] for q in Q.values() for k in q if k.startswith('S|')})


def geno(runs):
    g = {}
    for i in ids:
        a = sum(Q[r].get(f'S|{i}|ref', 0) for r in runs); b = sum(Q[r].get(f'S|{i}|alt', 0) for r in runs)
        if a + b >= 8: f = b / (a + b); g[i] = 0 if f < .15 else 2 if f > .85 else 1
    return g


def sim(x, y):
    k = [i for i in x if i in y and (x[i] > 0 or y[i] > 0)]
    return (np.mean([x[i] == y[i] for i in k]) if len(k) >= 30 else np.nan), len(k)


G1 = {r.nome: geno([r.run_accession]) for r in R.itertuples()}
print('varianti valutabili per corsa:', {k: len(v) for k, v in G1.items()})
print('\n== controllo interno: le due repliche della stessa popolazione e clone (atteso >= 0,69)')
for (p, c), g in R.groupby(['pop', 'clone']):
    a, b = list(g.nome); s, n = sim(G1[a], G1[b]); print(f'  {p} clone {c}: {s:.3f} su {n} varianti')
GG = {f'{p} clone {c}': geno(list(g.run_accession)) for (p, c), g in R.groupby(['pop', 'clone'])}
print('\n== fra popolazioni e cloni (corse sommate)')
for a, b in itertools.combinations(sorted(GG), 2):
    s, n = sim(GG[a], GG[b]); print(f'  {a} contro {b}: {s:.3f} su {n} varianti')
v = [sim(GG[f'CD44 clone {c}'], GG[f'CD99 clone {c}'])[0] for c in sorted(R.clone.unique())]
print('\n->', 'STESSO INDIVIDUO' if all(x >= .69 for x in v) else 'INDIVIDUI DIVERSI' if all(x < .69 for x in v) else 'NON DECISO', f'(CD44 alte contro CD99 alte nei due cloni: {v[0]:.3f} e {v[1]:.3f}; soglia 0,69)')
print('\n== BRAF V600E (copertura dell\'allele normale / mutato)')
for nome, g in R.groupby('pop'):
    a = sum(Q[r].get('BRAF|ref', 0) for r in g.run_accession); b = sum(Q[r].get('BRAF|alt', 0) for r in g.run_accession); print(f'  {nome} alte: normale {a:.1f}, mutato {b:.1f}' + (f' (quota del mutato {b / (a + b):.2f})' if a + b > 0 else ''))
for r in R.sort_values('nome').itertuples(): print(f'     {r.nome}: normale {Q[r.run_accession].get("BRAF|ref", 0):.1f}, mutato {Q[r.run_accession].get("BRAF|alt", 0):.1f}')
