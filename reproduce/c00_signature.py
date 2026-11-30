# Block 0: the sensor. Construction of the 32-exon panel and the three checks fixed beforehand (known, noise, consistency).
import os, json, pickle, pandas as pd
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
TITOLO = 'The signature: panel of 32 exons and its three checks on the public archive'
DATI = ('recount3: junctions of SRP089788 (muscle, myotonic dystrophy) and SRP019989 (MBNL1+2 silenced), in r3/; Snaptron compilation srav3h (junctions of the '
        '32 exons and of the control panel in 316,449 samples: signature_inc.npy, signature_sk.npy, signature_control_*.npy; metadata samples.tsv)')
COMANDI = ['python signature_build.py > signature_panel.log', 'python signature_validate.py > signature_gates.log']
# The screen of the archive (only with --from-scratch): build_contrasts.py builds the comparisons from the metadata; signature_scan.py asks Snaptron for the counts
# of the junctions of the 32 exons and of the control panel in all the samples (responses kept in jx/) and computes every comparison.
# Re-made from the saved responses: signature_inc.npy, signature_sk.npy and the two control matrices identical byte for byte; signature_results.pkl within 1e-13.
MISURE = ['python build_contrasts.py', 'python signature_scan.py signature_panel.csv signature', 'python signature_scan.py control_panel.csv signature_control']
def R(f, chiave): return [l for l in open(BASE + f, encoding='utf-8', errors='replace').read().split(chr(10)) if chiave in l][0]
def numeri():
    N = {}; r = R('signature_panel.log', 'PANNELLO:'); N['esoni del pannello'] = (int(r.split(': ')[1].split(' ')[0]), 32, 0); N['esoni di controllo'] = (int(r.split('controllo: ')[1]), 32, 0)
    N['alterati nel muscolo e valutabili nello spegnimento'] = (int(R('signature_panel.log', 'cambiano nel DM1').split(': ')[-1]), 174, 0)
    r = R('signature_panel.log', 'stesso verso e'); N['stesso verso'] = (int(r.split('spegnimento: ')[1].split(' ')[0]), 34, 0); N['verso opposto'] = (int(r.split(': ')[-1]), 4, 0)
    Q = pickle.load(open(BASE + 'signature_results.pkl', 'rb')); N['confronti valutabili'] = (len(Q), 100225, 0); N['studi'] = (Q.study.nunique(), 5719, 0)
    import numpy as np; tot = np.load(BASE + 'signature_inc.npy') + np.load(BASE + 'signature_sk.npy')   # archive samples and samples with enough reads (Methods sentence, version 11)
    N['campioni in archivio'] = (tot.shape[1], 316449, 0); N['campioni con almeno 10 esoni coperti da almeno 15 letture'] = (int(((tot >= 15).sum(0) >= 10).sum()), 108105, 0)
    r = R('signature_gates.log', 'PORTA 2'); N['noti valutabili'] = (int(r.split('valutabili ')[1].split(' ')[0]), 21, 0); N['noti con il segno atteso'] = (int(r.split('segno atteso ')[1].split(' ')[0]), 19, 0); N['noti significativi'] = (int(r.split('col segno atteso ')[1].split(' ')[0]), 15, 0)
    r = R('signature_gates.log', 'PORTA 3'); N['pannello di controllo: significativi'] = (int(r.split('q<0,05: ')[1].split(' ')[0]), 0, 0); N['pannello di controllo: confronti'] = (int(r.split(' su ')[1].split(';')[0]), 120442, 0)
    N['due meta\': stesso segno (%)'] = (float(R('signature_gates.log', 'PORTA 4').split('stesso segno ')[1].split('%')[0]), 100, 0)
    # discovery and validation (version 12): the experiments after 2019 and those on DSRCT are not in the archive of the screen
    import pandas as pd; st = set(pd.read_parquet(BASE + 'meta.parquet', columns=['study'])['study'].astype(str))
    N["studi nell'archivio dello screening"] = (len(st), 8677, 0)
    E = pd.read_csv(BASE + 'all_experiments/paper_ewing.csv'); d20 = E[E.periodo == 'dal 2020']; d19 = E[E.periodo == 'fino al 2019']
    N['Ewing dal 2020: esperimenti di studi presenti nello screening'] = (int(d20.studio.astype(str).isin(st).sum()), 0, 0)
    N['Ewing fino al 2019: esperimenti di studi presenti nello screening'] = (int(d19.studio.astype(str).isin(st).sum()), 10, 0)
    G = pd.read_csv(BASE + 'dsrct/groups.csv'); N['DSRCT: studi presenti nello screening'] = (len(set(G.studio.astype(str)) & st), 0, 0)
    return N
