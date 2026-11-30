import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# DSRCT of St. Jude Cloud against the other sarcomas at diagnosis. Rule in the work log (18/11/2026).
import pandas as pd, glob, os
D=RADICE + 'stjude_cloud/'
si=pd.read_csv(D+'SAMPLE_INFO.tsv',sep='\t',dtype=str); si=si[si.sequencing_type=='RNA-Seq']
fc=si[si.file_type=='FEATURE_COUNTS'].drop_duplicates('sample_name').set_index('sample_name')
bam=si[si.file_type=='BAM'].drop_duplicates('sample_name').set_index('sample_name')
rows=[]
for f in glob.glob(D+'dsrct_fc/SJ*feature-counts.txt'):
    s=os.path.basename(f).split('.')[0]
    rows.append((s,fc.loc[s,'subject_name'],fc.loc[s,'sample_type'],fc.loc[s,'attr_tissue_preservative'] if pd.notna(fc.loc[s,'attr_tissue_preservative']) else bam.loc[s,'attr_tissue_preservative'],f))
m=pd.DataFrame(rows,columns='sample paz tipo cons file'.split())
m['ord']=(m.tipo!='Diagnosis').astype(int); d=m.sort_values(['ord','sample']).drop_duplicates('paz')
print(d[['sample','paz','tipo','cons']].to_string())
leggi=lambda f: pd.read_csv(f,sep='\t',header=None,index_col=0,comment='_')[1]
X=pd.DataFrame({s:leggi(f) for s,f in zip(d['sample'],d.file)})
b=pd.read_csv(D+'B_counts.tsv',sep='\t',index_col=0); ib=pd.read_csv(D+'B_info.tsv',sep='\t')
ib=ib[(ib.gruppo=='altri')&ib.cons.isin(['Fresh/Frozen','FFPE'])&~ib.malattia.str.contains('Desmoplastic',case=False)&~ib.paz.isin(d.paz)]
C=pd.concat([X,b[list(ib['sample'])]],axis=1).fillna(0).astype(int)
info=pd.concat([pd.DataFrame({'sample':d['sample'],'gruppo':'DSRCT','cons':d.cons}),pd.DataFrame({'sample':ib['sample'],'gruppo':'altri','cons':ib.cons})])
C.to_csv(D+'dsrct_counts.tsv',sep='\t'); info.to_csv(D+'dsrct_info.tsv',sep='\t',index=False); print(info.groupby(['gruppo','cons']).size())
