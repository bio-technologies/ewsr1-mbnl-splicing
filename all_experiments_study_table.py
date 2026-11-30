import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'
# Systematic search: complete table of the studies found, with the label of each (rule in the work log, 29-30/11/2026).
# For each phase it merges: the universe (all_experiments/<fase>_universe.tsv), the automatic step (all_experiments/<fase>_filter_all.tsv), the group rules
# (<cartella>/rules.tsv), the hand-written labels (all_experiments/labels_manual.txt and, for Ewing, all_experiments/ewing/labels.tsv).
# Order of precedence: group rule > manual label > already measured > outside the dates > not RNA-seq > tier 3 > automatic step.
# Writes all_experiments/table_studies.tsv (one row per entry) and all_experiments/table_counts.tsv (counts per phase). Downloads nothing.
# usage: python all_experiments_study_table.py
import sys, pandas as pd
sys.stdout.reconfigure(encoding='utf-8'); pd.set_option('display.width', 250); pd.set_option('display.max_columns', 30)
R = RADICE + 'all_experiments/'
FASI = [('ewing', 'ewing', 'EWSR1::FLI1 / EWSR1::ERG, dal 2020'), ('ewing_prima', 'ewing_before2020', 'EWSR1::FLI1 / EWSR1::ERG, fino al 2019'), ('dsrct', 'dsrct', 'EWSR1::WT1'),
        ('ccs', 'other_fusions', 'EWSR1::ATF1'), ('mls', 'other_fusions', 'FUS::DDIT3'), ('ss', 'other_fusions', 'SS18::SSX'), ('arms', 'other_fusions', 'PAX3::FOXO1'), ('asps', 'other_fusions', 'ASPSCR1::TFE3'),
        ('aml', 'other_fusions', 'RUNX1::RUNX1T1'), ('mll', 'other_fusions', 'KMT2A::AFF1'), ('pml', 'other_fusions', 'PML::RARA'), ('erg', 'other_fusions', 'TMPRSS2::ERG')]
mano = pd.DataFrame([x.split(';;') for x in open(R + 'labels_manual.txt', encoding='utf-8').read().strip().splitlines()[1:]], columns=['fase', 'chiave', 'etichetta', 'motivo'])
righe = []; conti = []
for fase, cart, nome in FASI:
    u = pd.read_csv(R + '%s_universe.tsv' % fase, sep='\t', dtype=str).fillna('')
    f = pd.read_csv(R + '%s_filter_all.tsv' % fase, sep='\t', dtype=str).fillna('').set_index('chiave').esito.to_dict()
    reg = {}
    if _os.path.exists(R + cart + '/rules.tsv'):
        g = pd.read_csv(R + cart + '/rules.tsv', sep='\t', dtype=str).fillna('')
        for (st, ge), q in g.groupby(['studio', 'geo']):
            tipi = sorted(set(q.tipo)); esp = sorted(set(q.esperimento))
            v = ('ammesso' if 'verdetto' in tipi else 'a parte', '; '.join(esp) + ('' if tipi == ['verdetto'] else ' [' + '; '.join(t for t in tipi if t != 'verdetto') + ']'))
            for k in [ge] + st.split('='):
                if k and k != '-': reg[k] = v
    m = mano[mano.fase == fase].set_index('chiave')[['etichetta', 'motivo']].apply(tuple, axis=1).to_dict()
    if fase == 'ewing':
        e = pd.read_csv(R + 'ewing/labels.tsv', sep='\t', dtype=str).fillna('')
        for r in e.itertuples():
            for k in (r.serie, r.studio):
                if k and k not in m: m[k] = (r.etichetta, (r.esperimenti + ' | ' + r.motivo).strip(' |'))
    for r in u.itertuples():
        ks = [r.chiave] + [x for x in r.studi_sra.replace(',', ' ').replace(';', ' ').split() if x]
        kr = next((k for k in ks if k in reg), None); km = next((k for k in ks if k in m), None)
        if kr: et, mo = reg[kr]
        elif km: et, mo = m[km]
        elif r.gia_noto: et, mo = 'già misurato', r.gia_noto
        elif r.fuori_dalle_date == '1': et, mo = 'fuori dalle date', 'data di pubblicazione fuori dalla finestra della fase'
        elif 'RNA-Seq' not in r.strategie: et, mo = 'fuori', 'nessun campione di RNA-seq'
        elif r.fascia == '3': et, mo = 'fuori', 'il testo non nomina la fusione né una manipolazione in una linea con la fusione'
        elif f.get(r.chiave, '').startswith('nessuna'): et, mo = 'fuori', 'nessuna manipolazione della fusione nel testo (titolo, disegno, campioni)'
        elif f.get(r.chiave, '') == 'senza testo': et, mo = 'fuori', 'descrizione non disponibile'
        else: et, mo = 'DA ETICHETTARE', f.get(r.chiave, 'non nel passo automatico')
        righe.append(dict(fase=fase, fusione=nome, chiave=r.chiave, studio_sra=r.studi_sra, data=r.data, campioni=r.campioni, strategie=r.strategie, fascia=r.fascia,
                          etichetta=et, motivo=mo, titolo=r.titolo))
    t = pd.DataFrame([x for x in righe if x['fase'] == fase])
    letti = t[(t.fascia.isin(['1', '2'])) & (t.etichetta != 'fuori dalle date') & t.strategie.str.contains('RNA-Seq')]
    conti.append(dict(fase=fase, fusione=nome, voci=len(t), nelle_date=int((t.etichetta != 'fuori dalle date').sum()), con_RNA_seq_e_fusione_o_linea=len(letti),
                      con_manipolazione_nel_testo=int(sum(f.get(k, '') == 'da leggere' for k in letti.chiave)), ammessi=int((t.etichetta.str.startswith('ammesso')).sum()),
                      a_parte=int((t.etichetta == 'a parte').sum()), gia_misurati=int(t.etichetta.isin(['già misurato', 'già contato']).sum()),
                      serie_madri=int((t.etichetta == 'serie madre').sum()), da_etichettare=int((t.etichetta == 'DA ETICHETTARE').sum())))
T = pd.DataFrame(righe); T.to_csv(R + 'table_studies.tsv', sep='\t', index=False); C = pd.DataFrame(conti); C.to_csv(R + 'table_counts.tsv', sep='\t', index=False)
print(C.to_string(index=False)); print('\nin tutto voci', len(T), '| chiavi diverse', T.chiave.nunique(), '| etichette:', T.etichetta.value_counts().to_dict())
d = T[T.etichetta == 'DA ETICHETTARE']
if len(d): print('\nDA ETICHETTARE:'); print(d[['fase', 'chiave', 'studio_sra', 'fascia', 'campioni', 'motivo', 'titolo']].to_string(index=False, max_colwidth=70))
