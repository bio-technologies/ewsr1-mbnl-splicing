import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# "Destination" idea on ESCLA (GSE176190, 18 Ewing cell lines). Rule in the work log (20/11/2026).
import gzip, sys, numpy as np, pandas as pd
sys.stdout.reconfigure(encoding='utf-8'); d=RADICE + 'escla/'
with gzip.open(d+'GSE176190_series_matrix.txt.gz','rt',encoding='utf-8',errors='replace') as f:
    for n,l in enumerate(f):
        if l.startswith('!Sample_title'): tit=[x.strip('"') for x in l.rstrip('\n').split('\t')[1:]]
        if l.startswith('!series_matrix_table_begin'): skip=n+1; break
X=pd.read_csv(d+'GSE176190_series_matrix.txt.gz',sep='\t',skiprows=skip,index_col=0,comment='!'); X.columns=tit; X=X.dropna()
m={}; ok=False
for l in open(d+'GPL23126.txt',encoding='utf-8',errors='replace'):
    if l.startswith('ID\t'): ok=True; continue
    if not ok or not l.startswith('TC'): continue
    p=l.split('\t',8)
    if len(p)>7 and ' // ' in p[7]: m[p[0]]=p[7].split(' // ')[1].strip()
m=pd.Series(m); m=m[m.index.isin(X.index)]; print('sonde',len(X),'con gene',len(m))
X=X.loc[m.index]; X['sym']=m.values; X['med']=X.drop(columns='sym').mean(1); X=X.sort_values('med').groupby('sym').tail(1).set_index('sym').drop(columns='med')
I=pd.DataFrame({'t':X.columns}); I['linea']=I.t.str.replace(r'_EETS.*','',regex=True); I['spento']=I.t.str.contains('EETS_low')
ON=pd.DataFrame({l:X[g.t[~g.spento]].mean(1) for l,g in I.groupby('linea')}); OFF=pd.DataFrame({l:X[g.t[g.spento]].mean(1) for l,g in I.groupby('linea')}); Dl=OFF-ON
val=[l for l in ON.columns if min(Dl.loc['NR0B1',l],Dl.loc['NKX2-2',l])<=-.5]; print('geni',len(X),'| linee',ON.shape[1],'| valide',len(val))
T=pd.DataFrame({'NR0B1':Dl.loc['NR0B1'],'NKX2-2':Dl.loc['NKX2-2'],'MBNL2_acceso':ON.loc['MBNL2'],'MBNL2_spento':OFF.loc['MBNL2'],'MBNL1_acceso':ON.loc['MBNL1'],'MBNL1_spento':OFF.loc['MBNL1']}).round(2); print(T.to_string())
on=ON[val]; off=OFF[val]; dl=Dl[val]; rap=off.std(1)/on.std(1)
su=dl.mean(1)>=.5; print('geni che salgono di almeno 0,5:',int(su.sum()),'| rapporto mediano tra questi %.2f'%rap[su].median(),'| tra tutti i geni %.2f'%rap.median())
for g,s in [('MBNL2',True),('MBNL1',False)]:
    q=(rap[su]<=rap[g]).mean()*100; fr=(dl.loc[g]>0).mean()
    print(f'{g}: sale in {int((dl.loc[g]>0).sum())} su {len(val)} (media {dl.loc[g].mean():+.2f}) | dispersione accese {on.loc[g].std():.2f}, spente {off.loc[g].std():.2f}, rapporto {rap[g]:.2f} | percentile tra i geni che salgono {q:.0f} | Spearman partenza-variazione {on.loc[g].corr(dl.loc[g],method="spearman"):+.2f}'+('  -> '+('SOSTENUTA' if len(val)>=10 and fr>=.8 and rap[g]<=.7 and q<=20 else 'NON SOSTENUTA') if s else ''))
T.to_csv(d+'result.csv')
