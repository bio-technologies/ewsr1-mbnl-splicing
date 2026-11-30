import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Comparison of contexts (reading in the work log, 19/11/2026, 14:05): where it works, where little, where not. usage: python compare_contexts.py > contexts.log
import sys, re, json, numpy as np, pandas as pd, h5py
from scipy.stats import spearmanr, rankdata
sys.stdout.reconfigure(encoding='utf-8')
D=RADICE + ''; H5=DATI + 'archs4/human_gene_v2.6.h5'
C=[]  # (set, tumor, study, comparison, type, gsm side1, gsm control)
G=pd.read_csv(D+'ewing14/groups_gsm.csv'); T=pd.DataFrame(json.load(open(D+'ew_result_dedup.json'))['tabella'])
dup=G[(G.studio=='SRP300739')&(G.confronto=='A673 (ASP14), 7 giorni')]
for _,r in T.iterrows():
    g=dup if r.studio=='SRP185614' else G[(G.studio==r.studio)&(G.confronto==r.confronto)]
    C.append(('ewing','ewing',r.studio,r.confronto,'perdita',sorted(set(g[g.lato=='perdita'].gsm)),sorted(set(g[g.lato=='controllo'].gsm)),r.S))
A=pd.read_csv(D+'dsrct/alias.tsv',sep='\t',header=None,names=['run','alias','exp']); A['gsm']=[(re.findall(r'GSM\d+',str(a)+str(e)) or [None])[0] for a,e in zip(A.alias,A.exp)]
Gd=pd.read_csv(D+'dsrct/groups.csv').merge(A[['run','gsm']],on='run'); Ed=pd.DataFrame(json.load(open(D+'dsrct/result.json'))['tabella'])
Gf=pd.read_csv(D+'other_fusions/groups.csv'); Gf['gsm']=[(re.findall(r'GSM\d+',str(a)) or [None])[0] for a in Gf.alias]; Ef=pd.read_csv(D+'other_fusions/result.csv')
for GG,EE,tum in ((Gd.assign(tumore='dsrct'),Ed,None),(Gf,Ef,None)):
    for (tu,st,tp,cf),g in GG.groupby(['tumore','studio','tipo','confronto'],sort=False):
        s=EE[(EE.studio==st)&(EE.confronto==cf)].S; C.append(('altri',tu,st,cf,tp,list(g[g.lato=='perdita'].gsm),list(g[g.lato=='controllo'].gsm),float(s.iloc[0]) if len(s) else np.nan))
with h5py.File(H5,'r') as f:
    gsm=f['meta/samples/geo_accession'][:].astype(str); sym=f['meta/genes/symbol'][:].astype(str); pos=pd.Series(np.arange(len(gsm)),index=gsm)
    C=[c for c in C if all((x is not None and x in pos.index) for x in c[5]+c[6])]
    tutti=sorted({x for c in C for x in c[5]+c[6]}); idx=np.sort(pos[tutti].values); m=f['data/expression']
    X=(m[:,idx].T if m.shape[0]==len(sym) else m[idx,:]).astype(np.float64); riga={g:i for i,g in enumerate(gsm[idx])}
print('confronti:',len(C),'| ewing',sum(c[0]=='ewing' for c in C),'| altri',sum(c[0]=='altri' for c in C),'| campioni',len(tutti))
L=[];B=[]
for c in C:
    a=X[[riga[x] for x in c[5]]].sum(0); b=X[[riga[x] for x in c[6]]].sum(0); a=a/a.sum()*1e6; b=b/b.sum()*1e6
    if c[4]=='inversa': pass
    L.append(np.log2((a+1)/(b+1))); B.append(b)
L=np.array(L); B=np.array(B); M=pd.DataFrame([c[:5]+(c[7],) for c in C],columns=['ins','tumore','studio','confronto','tipo','S'])
# one symbol = the row with the most counts
tot=X.sum(0); ordn=np.argsort(-tot); _,first=np.unique(sym[ordn],return_index=True); keep=ordn[first]
keep=keep[(B[:,keep]>=5).mean(0)>=.8]; print('geni',len(keep)); s=sym[keep]; L=L[:,keep]; B=B[:,keep]
ix={g:i for i,g in enumerate(s)}; DIV=['MKI67','CCNB1','PLK1','CDC20','AURKA']; div=L[:,[ix[g] for g in DIV]].mean(1)
M['MBNL1']=L[:,ix['MBNL1']]; M['MBNL2']=L[:,ix['MBNL2']]; M['div']=div; M['cpm_MBNL1']=B[:,ix['MBNL1']]; M['cpm_MBNL2']=B[:,ix['MBNL2']]
from scipy import stats
M['E'] = np.where(M.tipo == 'perdita', -M.S, M.S); M['classe'] = np.where(M.E >= .5, 'forte', np.where(M.E >= .2, 'debole', 'assente')); pd.set_option('display.width', 250)
M['dMBNL1'] = np.where(M.tipo == 'perdita', M.MBNL1, -M.MBNL1); M['dMBNL2'] = np.where(M.tipo == 'perdita', M.MBNL2, -M.MBNL2); M['ddiv'] = np.where(M.tipo == 'perdita', M['div'], -M['div'])
print('== classi per tumore (tutti i confronti)'); print(pd.crosstab(M.tumore, M.classe).to_string())
print('== mediane per classe (variazioni orientate: positivo = come quando il gene di fusione viene spento)'); print(M.groupby('classe')[['E', 'dMBNL1', 'dMBNL2', 'ddiv', 'cpm_MBNL1', 'cpm_MBNL2']].median().round(2).to_string())
P = (M.tipo == 'perdita').values & M.S.notna().values; ew = (M.tumore == 'ewing').values; E = M.E.values; print('confronti di spegnimento:', int(P.sum()), '| Ewing', int((P & ew).sum()), '| altri', int((P & ~ew).sum()))
def corr(Z, m):
    R = np.apply_along_axis(stats.rankdata, 0, Z[m]); R = R - R.mean(0); ry = stats.rankdata(E[m]); ry = ry - ry.mean(); return (R * ry[:, None]).sum(0) / np.sqrt((R ** 2).sum(0) * (ry ** 2).sum() + 1e-12)
for nome, Z in [('A: variazione del gene', L), ('B: livello di partenza (controllo)', np.log2(B + 1))]:
    T = pd.DataFrame({'tutti': corr(Z, P), 'ewing': corr(Z, P & ew), 'altri': corr(Z, P & ~ew)}, index=s); ok = T[(T.tutti.abs() >= .5) & (np.sign(T.ewing) == np.sign(T.tutti)) & (np.sign(T.altri) == np.sign(T.tutti)) & (T.ewing.abs() >= .3) & (T.altri.abs() >= .3)]
    print(f'== {nome}: geni che soddisfano la lettura: {len(ok)} su {len(T)}')
    print('   con E (tutti/Ewing/altri):', ', '.join(f'{g} {r.tutti:+.2f}/{r.ewing:+.2f}/{r.altri:+.2f}' for g, r in ok.sort_values('tutti', ascending=False).head(25).iterrows()))
    print('   contro E:', ', '.join(f'{g} {r.tutti:+.2f}/{r.ewing:+.2f}/{r.altri:+.2f}' for g, r in ok.sort_values('tutti').head(25).iterrows()))
    for g in ['MBNL1', 'MBNL2', 'CELF1', 'RBFOX2', 'MYBL2', 'KDM1A', 'EZH2', 'BCL11B']:
        if g in T.index: print(f'      {g}: {T.loc[g, "tutti"]:+.2f} / {T.loc[g, "ewing"]:+.2f} / {T.loc[g, "altri"]:+.2f}   (posizione {int((T.tutti.abs() >= abs(T.loc[g, "tutti"])).sum())} su {len(T)})')
    T.to_csv(D + ('contexts_A.csv' if nome[0] == 'A' else 'contexts_B.csv'))
M.to_csv(D + 'contexts_comparisons.csv', index=False)
