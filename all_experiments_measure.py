import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Systematic search: local measurement of the runs in <cartella>/groups.csv (the same computation done on 30/11/2026 on temporary machines).
#  - runs in the Logan assemblies: 32-exon signature and fusion transcript with logan_km.py and study2025/targets.json -> <cartella>/results/<corsa>.json
#  - runs listed in <cartella>/from_reads*.tsv (not in Logan): from the reads of the public NCBI copy with sra_reads_measure.py -> <cartella>/ena/results/
#  - runs of <cartella>/runs_excluded.tsv: not measured (rule written beforehand)
# Existing measurements are not redone, unless FMS_FROM_SCRATCH=1. usage: python all_experiments_measure.py <cartella> [processi]
import sys, glob, json, subprocess, pandas as pd
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, RADICE)
def una(a):
    run, cart = a
    import logan_km, json as j
    L = logan_km.Lettore(j.load(open(RADICE + 'study2025/targets.json')))
    try: r = L.quantifica(run, RADICE + cart + '/results'); return run, ('errore ' + str(r['errore'])[:80] if 'errore' in r else 'ok')      # the reader returns {'errore': ...} when the run cannot be read
    except Exception as e: return run, 'errore ' + str(e)[:80]
if __name__ == '__main__':
    cart = sys.argv[1].strip('/'); P = int(sys.argv[2]) if len(sys.argv) > 2 else 4; C = RADICE + cart + '/'
    G = pd.read_csv(C + 'groups.csv'); esc = set(pd.read_csv(C + 'runs_excluded.tsv', sep='\t').run) if _os.path.exists(C + 'runs_excluded.tsv') else set()
    lett = pd.concat([pd.read_csv(f, sep='\t', header=None, names=['run', 'letture', 'layout']) for f in sorted(glob.glob(C + 'from_reads*.tsv'))] or [pd.DataFrame(columns=['run', 'letture', 'layout'])])
    lett = lett[lett.run.isin(G.run) & ~lett.run.isin(esc)].drop_duplicates('run')
    logan = [r for r in G.run.unique() if r not in esc and r not in set(lett.run)]
    print(cart, '| corse', G.run.nunique(), '| escluse', len(esc & set(G.run)), '| da Logan', len(logan), '| dalle letture', len(lett), flush=True)
    _os.makedirs(C + 'results', exist_ok=True)
    male = []; rc = 0
    with ProcessPoolExecutor(P) as ex:
        for run, st in ex.map(una, [(r, cart) for r in logan]):
            print(run, st, flush=True)
            if st != 'ok': male.append(run)
    if len(lett):
        f = cart + '/from_reads_tutte.tsv'; lett.to_csv(RADICE + f, sep='\t', header=False, index=False)      # the path of the list is given from the folder of the programs
        rc = subprocess.run([sys.executable, '-X', 'utf8', RADICE + 'sra_reads_measure.py', cart, f, str(P)]).returncode
    if male or rc: sys.exit('ERRORE: corse non misurate' + (' da Logan: ' + ' '.join(male) if male else '') + (' | dalle letture: vedi sopra' if rc else ''))      # a run that could not be measured is an error, not a silent skip
