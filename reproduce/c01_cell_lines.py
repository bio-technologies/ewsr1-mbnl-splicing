# Block 1: the two main tables (fusion gene silenced in culture) and the expression experiments.
import json, os
BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__))) + '/'
TITOLO = 'Silencing of the fusion gene in culture: Ewing sarcoma and DSRCT tables, z per study, fusion expressed in normal cells'
DATI = ('Logan (unitigs of the SRA runs listed in ewing_groups.csv and dsrct/groups.csv); coordinates of the 32 exons in signature_panel.csv')
# The measurement from sequences (logan_psi.py) is reused if logan/<corsa>.json exists; to redo it from scratch: delete the logan/ folder.
COMANDI = ['python ewing_silencing_confirm.py', 'python ewing_remove_duplicates.py', 'python dsrct_silencing_confirm.py tutto']
EW = [('SRP185614', 'A673 (ASP14)', -6.17, -1.05), ('SRP278407', 'CHLA10', -0.95, -0.12), ('SRP278407', 'EW1', -2.60, -0.18), ('SRP201842', 'A673', -4.29, -1.52), ('SRP201842', 'TC71', -3.75, -0.96),
      ('SRP291297', 'A673', -4.02, -0.42), ('SRP316026', 'A673', -5.30, -1.07), ('SRP300739', 'MHH-ES1', -4.08, -0.97), ('SRP300739', 'SKNMC', -4.95, -0.64), ('SRP300739', 'TC71', -2.80, -1.13),
      ('SRP339581', 'TC71', -1.71, -0.17), ('SRP347456', 'A673', -2.95, -0.71), ('SRP438234', 'A673', -5.19, -1.01), ('SRP419970', 'SKNMC', -2.74, -0.42)]
DS = [('SRP221999', 'BER', -5.02, -0.67), ('SRP221999', 'JN', -5.42, -0.78), ('SRP396315', 'JN', -3.92, -0.58), ('SRP480141', 'BER', -3.82, -0.36), ('SRP480141', 'BOD', -1.91, -0.44),
      ('SRP480141', 'JN', -2.45, -0.21), ('SRP480141', 'SK-DSRCT2', -2.64, -0.23), ('SRP509744', 'JN', -1.04, -0.06)]
def numeri():
    import numpy as np
    from scipy import stats
    N = {}; e = json.load(open(BASE + 'ew_result_dedup.json')); d = json.load(open(BASE + 'dsrct/result.json'))
    N['Ewing: confronti'] = (e['confronti'], 14, 0); N['Ewing: studi'] = (e['studi'], 10, 0); N['Ewing: z per studio'] = (e['z_studi'], -10.16, 2); N['Ewing: S mediano'] = (e['S_mediano'], -0.84, 2)
    N['Ewing: confronti con T<0'] = (sum(r['T'] < 0 for r in e['tabella']), 14, 0)
    for st, li, T, S in EW:
        r = [x for x in e['tabella'] if x['studio'] == st and x['confronto'].startswith(li)]; assert len(r) == 1, (st, li, len(r)); N[f'Ewing {st} {li}: T'] = (r[0]['T'], T, 2); N[f'Ewing {st} {li}: S'] = (r[0]['S'], S, 2)
    P = [x for x in d['tabella'] if x['tipo'] == 'perdita']; I = [x for x in d['tabella'] if x['tipo'] != 'perdita']
    N['DSRCT: confronti di spegnimento'] = (len(P), 8, 0); N['DSRCT: con T<0'] = (sum(x['T'] < 0 for x in P), 8, 0); N['DSRCT: z per studio'] = (d['z_studi_perdita'], -5.65, 2); N['DSRCT: S mediano'] = (float(np.median([x['S'] for x in P])), -0.40, 2)
    for st, li, T, S in DS:
        r = [x for x in P if x['studio'] == st and x['confronto'].startswith(li)]; assert len(r) == 1, (st, li, len(r)); N[f'DSRCT {st} {li}: T'] = (r[0]['T'], T, 2); N[f'DSRCT {st} {li}: S'] = (r[0]['S'], S, 2)
    N['Accensioni: confronti'] = (len(I), 6, 0); N['Accensioni: con T>0'] = (sum(x['T'] > 0 for x in I), 6, 0)
    import pandas as pd
    t = pd.DataFrame(I); t['z'] = stats.norm.ppf(t.p_neg.clip(1e-12, 1 - 1e-12)) if 'p_neg' in t else 0; zs = t.groupby('studio').z.mean(); N['Accensioni: z per studio'] = (float(zs.sum() / np.sqrt(len(zs))), 2.71, 2)
    return N
