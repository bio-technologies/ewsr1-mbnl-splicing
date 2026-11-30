import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Test CD44-F (rule in the work log, 00:50 of 24/11/2026): fusion-gene RNA counted directly in A673 cells
# CD44-high and CD99-high (GSE344416). usage: python fusion_rna/fusq_leggi.py cd44/list_fus.tsv 8 800000000; python cd44_fusion_rna.py > results/cd44_fus.log
import sys, json, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8'); D = RADICE; pd.set_option('display.width', 250)
R = pd.read_csv(D + 'cd44/ena.tsv', sep='\t'); R['pop'] = np.where(R.sample_title.str.contains('CD44'), 'CD44', 'CD99'); R['clone'] = R.sample_title.str.extract(r'clone(\d)')[0]
Q = {r: json.load(open(D + f'fusion_rna/results/CD44_{r}_1.json')) for r in R.run_accession}
ew = lambda a: np.mean([a.get(f'N|EWSR1|{i}-{i + 1}', 0) for i in range(1, 7)])


def somma(runs):
    a = {}; let = 0
    for r in runs:
        let += Q[r]['letture']
        for k, v in Q[r]['c'].items(): a[k] = a.get(k, 0) + v
    return a, let


tot, _ = somma(R.run_accession); fus = {k: v for k, v in tot.items() if k[0] == 'F'}; j = max(fus, key=fus.get)
print('giunzioni di fusione trovate (copertura sommata su tutte le corse):', {k[2:]: round(v, 1) for k, v in sorted(fus.items(), key=lambda z: -z[1])[:4]}); print('giunzione principale:', j[2:])
print('\nper corsa:')
for r in R.sort_values(['pop', 'clone']).itertuples():
    c = Q[r.run_accession]['c']; print(f'  {r.sample_title:30s} letture {Q[r.run_accession]["letture"] / 1e6:5.1f} mil | fusione {c.get(j, 0):6.1f} | EWSR1 (giunzioni 1-7) {ew(c):6.1f} | F {c.get(j, 0) / max(ew(c), 1e-9):.3f}')


def K(sel, nome):
    a, la = somma(R[sel & (R['pop'] == 'CD44')].run_accession); b, lb = somma(R[sel & (R['pop'] == 'CD99')].run_accession)
    Fa = a.get(j, 0) / max(ew(a), 1e-9); Fb = b.get(j, 0) / max(ew(b), 1e-9); k = np.log2((Fa + .005) / (Fb + .005))
    print(f'{nome}: F nelle CD44 alte {Fa:.3f} (copertura {a.get(j, 0):.1f}), nelle CD99 alte {Fb:.3f} (copertura {b.get(j, 0):.1f}) | K {k:+.2f} (RNA di fusione al {100 * 2 ** k:.0f}%)'
          f' | per milione di letture: {a.get(j, 0) / la * 1e6:.2f} contro {b.get(j, 0) / lb * 1e6:.2f} | EWSR1 per milione: {ew(a) / la * 1e6:.2f} contro {ew(b) / lb * 1e6:.2f}')
    return k, b.get(j, 0)


print()
kt, _ = K(np.ones(len(R), bool), 'tutte'); kc = [K((R.clone == c).values, f'  clone {c}') for c in sorted(R.clone.unique())]
val = all(x[1] >= 3 for x in kc); ks = [x[0] for x in kc]
print('\nvalidita\' (fusione leggibile nelle CD99 alte di entrambi i cloni):', 'si\'' if val else 'NO')
if val:
    print('->', 'C\'E\' MENO RNA DI FUSIONE (K <= -1 in entrambi i cloni)' if all(k <= -1 for k in ks) else 'L\'RNA C\'E\' MA IL PROGRAMMA E\' SPENTO (|K| < 0,5 in entrambi i cloni)' if all(abs(k) < .5 for k in ks) else 'RIDOTTO IN PARTE (in mezzo)')
# descriptive: normal FLI1 junctions upstream and downstream of the breakpoint
a, _ = somma(R[R['pop'] == 'CD44'].run_accession); b, _ = somma(R[R['pop'] == 'CD99'].run_accession)
print('\ndescrittivo, giunzioni normali di FLI1 (coperture sommate, CD44 alte / CD99 alte):', {k[2:]: (round(a.get(k, 0), 1), round(b.get(k, 0), 1)) for k in sorted(tot) if k.startswith('N|FLI1')})
