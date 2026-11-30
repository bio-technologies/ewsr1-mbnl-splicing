import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Counts the junctions of the 32 exons of the signature in the public read files of ENA, read as a stream (fastq_psi.quantifica).
# Results in <folder>/<name>.json. Same measurement as the launchers that made the stored measurements
# (those launchers are not in this repository).
# usage: python reads_measure_signature.py <folder> <list.tsv> [processes] [max_bytes]
#      list.tsv: name <tab> address (without https://) [<tab> bytes of the file]; max_bytes limits the reading to the first compressed bytes.
#      A measurement that is already stored is not made again, except with FMS_FROM_SCRATCH. (option --from-scratch of reproduce.py).
import sys, time
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, RADICE[:-1])
def uno(j):
    import fastq_psi as F
    nome, url, dim, cart, maxb = j; t = time.time(); q = F.quantifica(nome, url, maxb=maxb, cart=cart, dim=dim)
    return nome, ('ERRORE ' + str(q['errore'])) if 'errore' in q else f"{q.get('letture', 0) / 1e6:.1f} milioni di letture, {(time.time() - t) / 60:.1f} min"
if __name__ == '__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    cart = sys.argv[1].replace(chr(92), '/').rstrip('/'); fl = sys.argv[2] if _os.path.isabs(sys.argv[2]) else RADICE + sys.argv[2]
    npr = int(sys.argv[3]) if len(sys.argv) > 3 else 4; maxb = int(sys.argv[4]) if len(sys.argv) > 4 else 1_200_000_000
    J = []
    for l in open(fl):
        c = l.rstrip('\n').split('\t')
        if c[0].strip(): J.append((c[0], c[1], c[2] if len(c) > 2 and c[2] else None, cart, maxb))
    print('file', len(J), 'processi', npr, 'cartella', cart, 'byte al massimo', maxb, flush=True); t = time.time(); err = 0
    with ProcessPoolExecutor(npr) as ex:
        for nome, esito in ex.map(uno, J): print(nome, esito, flush=True); err += esito.startswith('ERRORE')
    print('FINITO', f'{(time.time() - t) / 60:.1f} min', '| file con errore:', err, flush=True)
    sys.exit(1 if err else 0)
