# Downloads the public data of one block (or all) into the dati/ folder, as is, and checks their size.
# usage: python reproduce/download.py            (lists the size of each block, does not download)
#      python reproduce/download.py c01        (downloads the data of block c01; resumes interrupted files)
# When the list has the column of the use of each file, a use can be given in place of a group (see the last line printed by the list).
import os, sys, subprocess, csv, collections
QUI = os.path.dirname(os.path.abspath(__file__)); DATI = os.environ.get('FMS_DATI', os.path.dirname(QUI) + '/dati/')
def dove(d): return (os.path.dirname(QUI) + '/' + d[2:]) if d.startswith('@/') else DATI + d      # '@/' = inside the folder of the programs
R = list(csv.DictReader(open(QUI + '/data.tsv', encoding='utf-8'), delimiter='\t'))
if len(sys.argv) < 2:
    c = collections.defaultdict(lambda: [0, 0, 0]); u = collections.defaultdict(lambda: [0, 0, 0])
    for r in R:
        ha = os.path.exists(dove(r['destination']))
        for t, k in ((c, r['group']), (u, r.get('use'))):
            if k: t[k][0] += 1; t[k][1] += max(int(r['bytes']), 0); t[k][2] += ha
    for b, (n, g, ha) in sorted(c.items()): print(f'{b}: {n} files, {g / 1e9:.1f} GB, already present {ha}')
    for b, (n, g, ha) in sorted(u.items()): print(f'use {b}: {n} files, {g / 1e9:.1f} GB, already present {ha}')
    print('to download: python reproduce/download.py <group or use>   (calc = the files read by the calculations; all = every file)'); sys.exit()
manca = 0
for r in R:
    if r['group'] not in sys.argv[1:] and r.get('use') not in sys.argv[1:] and not ({'all', 'tutti'} & set(sys.argv[1:])): continue
    f = dove(r['destination']); os.makedirs(os.path.dirname(f), exist_ok=True); att = int(r['bytes'])
    if not (os.path.exists(f) and (os.path.getsize(f) == att or att <= 0)):
        print('downloading', r['destination'], f'{att / 1e6:.0f} MB', flush=True); subprocess.run(['curl', '-s', '-f', '-L', '-C', '-', '--retry', '5', '-o', f, r['address']])
    if not os.path.exists(f) or (att > 0 and os.path.getsize(f) != att): manca += 1; print('  NOT COMPLETE:', r['destination'])
print('files not complete:', manca); sys.exit(1 if manca else 0)
