import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
import sys, json, numpy as np, pandas as pd
from scipy import stats
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 260); pd.set_option('display.max_colwidth', 60)
D = RADICE + ''
O = pd.read_pickle(D + 'signature_results.pkl'); K = pd.read_pickle(D + 'signature_control_results.pkl'); N = pd.read_csv(D + 'known_mbnl_loss.csv').set_index('idx')
# gate 2
n = N.join(O[['n_ev', 'T', 'S', 'p', 'q', 'quota_concordi']], how='left'); v = n[n['T'].notna()].copy()
v['segno_ok'] = np.sign(v['T']) == v.atteso; v['sig_ok'] = v.segno_ok & (v.q < .05)
print('PORTA 2: noti valutabili', len(v), 'di', len(n), 'in', v.study.nunique(), 'studi | segno atteso', int(v.segno_ok.sum()), f'({v.segno_ok.mean():.0%}) | q<0,05 col segno atteso', int(v.sig_ok.sum()), f'({v.sig_ok.mean():.0%})')
print(v[['study', 'classe', 'atteso', 'n_ev', 'T', 'S', 'q']].round(3).to_string())
print('non valutabili:', sorted(set(n.study[n['T'].isna()])))
p2 = len(v) >= 8 and v.study.nunique() >= 6 and v.segno_ok.mean() >= .7 and v.sig_ok.mean() >= .5
# gate 3
kn = N.join(K[['T', 'q']], how='left'); p3 = (K.q < .05).mean() < .01 and int((kn.q < .05).sum()) <= 1
print(f'\nPORTA 3: pannello di controllo, confronti con q<0,05: {int((K.q < .05).sum())} su {len(K)}; noti significativi: {int((kn.q < .05).sum())}; p minimo {K.p.min():.1e}')
# gate 4
s = O[(O.q < .05) & O.Ta.notna() & O.Tb.notna()]; conc = (np.sign(s.Ta) == np.sign(s.Tb)).mean(); rho = stats.spearmanr(s.Ta, s.Tb)[0]
p4 = conc >= .9 and rho >= .5
print(f'PORTA 4: {len(s)} confronti significativi con due meta valutabili; stesso segno {conc:.1%}; Spearman {rho:.3f}')
print('\nESITO PORTE: 2', 'PASSA' if p2 else 'NON PASSA', '| 3', 'PASSA' if p3 else 'NON PASSA', '| 4', 'PASSA' if p4 else 'NON PASSA')
# candidates
noti = set(N.study) | {'SRP145589', 'SRP013565', 'SRP215318'}
c = O[(O.q < .05) & (O.S.abs() >= .25) & ~O.tessuto & (np.sign(O.Ta) == np.sign(O.Tb)) & ~O.study.isin(noti)].copy()
c = c.sort_values('p'); c.to_csv(D + 'p22b_candidates.csv')
print(f'\ncandidati automatici: {len(c)} confronti in {c.study.nunique()} studi (segno +: {int((c["T"] > 0).sum())}, -: {int((c["T"] < 0).sum())}; orientati {int(c.orientato.sum())})')
json.dump({'porta2': bool(p2), 'porta3': bool(p3), 'porta4': bool(p4), 'noti_valutabili': len(v), 'segno_ok': float(v.segno_ok.mean()), 'sig_ok': float(v.sig_ok.mean()), 'ctrl_sig': int((K.q < .05).sum()), 'conc_meta': float(conc), 'rho_meta': float(rho), 'candidati': len(c), 'studi_candidati': int(c.study.nunique())}, open(D + 'p22b_gates.json', 'w'), indent=1)
