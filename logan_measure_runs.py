import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Tests NL and NL2: measurement from Logan (panel and fusion RNA) of the runs listed in <cartella>/runs.tsv -> <cartella>/results/<corsa>.json
# NL: 24 runs of GSE293629 (folder nl); NL2: 24 runs of GSE263504 (folder nl2). The targets are the same (study2025/targets.json).
# usage: python logan_measure_runs.py [processes] [folder]
import sys, json, csv
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, RADICE)
def una(a):
    run, cart = a
    import logan_km, json as j
    L = logan_km.Lettore(j.load(open(RADICE + 'study2025/targets.json')))
    try: r = L.quantifica(run, RADICE + cart + '/results'); return run, ('errore ' + str(r['errore'])[:80] if 'errore' in r else 'ok')      # the reader returns {'errore': ...} when the run cannot be read
    except Exception as e: return run, 'errore ' + str(e)[:80]
if __name__ == '__main__':
    cart = sys.argv[2] if len(sys.argv) > 2 else 'study2025'
    _os.makedirs(RADICE + cart + '/results', exist_ok=True)
    runs = [r['run_accession'] for r in csv.DictReader(open(RADICE + cart + '/runs.tsv'), delimiter='\t')]
    f = RADICE + cart + '/runs_non_logan.tsv'      # runs that are not in the Logan assemblies (they were measured from the reads): not asked to Logan
    fuori = {r['run_accession'] for r in csv.DictReader(open(f), delimiter='\t')} if _os.path.exists(f) else set()
    if fuori: print('corse non in Logan, saltate:', ' '.join(sorted(fuori & set(runs))), flush=True)
    runs = [r for r in runs if r not in fuori]
    male = []
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 4) as ex:
        for run, st in ex.map(una, [(r, cart) for r in runs]):
            print(run, st, flush=True)
            if st != 'ok': male.append(run)
    if male: sys.exit('ERRORE: corse non misurate: ' + ' '.join(male))      # a run that could not be measured is an error, not a silent skip
