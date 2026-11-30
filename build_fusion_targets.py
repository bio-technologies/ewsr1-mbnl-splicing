import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# One set of targets for logan_km.py:
#   P|n|inc, P|n|sk  the 32-exon panel (identical to logan/bersagli.json); the rest from fusq/bersagli.json (normal and fusion junctions of EWSR1, FLI1, ERG)
# A 31-mer (or its reverse complement) already assigned to the panel is removed from the others. -> nl/bersagli.json
import json
RC = str.maketrans('ACGT', 'TGCA')
def can(k): r = k.translate(RC)[::-1]; return min(k, r)
T = {}; P = json.load(open(RADICE + 'logan/targets.json'))
for n in P:
    for t in ('inc', 'sk'): T[f'P|{n}|{t}'] = list(P[n][t])
vis = {can(k) for v in T.values() for k in v}
Fq = json.load(open(RADICE + 'fusion_rna/targets.json')); tolti = 0
for nome, ks in Fq.items():
    tieni = [k for k in ks if can(k) not in vis]; tolti += len(ks) - len(tieni); T[nome] = sorted(tieni)
json.dump(T, open(RADICE + 'study2025/targets.json', 'w'))
print('bersagli', len(T), '| 31-mer', sum(map(len, T.values())), '| tolti perche\' gia\' nel pannello', tolti)
