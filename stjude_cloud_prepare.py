import os as _os; RADICE = _os.path.dirname(_os.path.abspath(__file__)).replace(chr(92), '/') + '/'; DATI = _os.environ.get('FMS_DATI', RADICE + 'dati/')
# Prepares the matrices for DESeq2 from the open-access counts of St. Jude Cloud. Rule in the work log.
import pandas as pd, glob, os, re
D=RADICE + 'stjude_cloud/'
si=pd.read_csv(D+'SAMPLE_INFO.tsv',sep='\t',dtype=str)
si=si[(si.sequencing_type=='RNA-Seq')&(si.file_type=='FEATURE_COUNTS')].drop_duplicates('sample_name').set_index('sample_name')
bam=pd.read_csv(D+'SAMPLE_INFO.tsv',sep='\t',dtype=str); bam=bam[(bam.sequencing_type=='RNA-Seq')&(bam.file_type=='BAM')].drop_duplicates('sample_name').set_index('sample_name')
files={}
for f in glob.glob(D+'ewing_fc/*feature-counts.txt')+glob.glob(D+'sarcomi_fc/*feature-counts.txt'):
    files[os.path.basename(f).split('.')[0]]=f
rows=[]
for s,f in files.items():
    if s not in si.index: continue
    dis=si.loc[s,'sj_long_disease_name']
    if 'Myeloid Sarcoma' in dis: continue
    g='Ewing' if 'Ewing' in dis else ('altri' if re.search('sarcoma',dis,re.I) else None)
    if g is None: continue
    pres=bam.loc[s,'attr_tissue_preservative'] if s in bam.index else 'NA'
    rows.append((s,si.loc[s,'subject_name'],si.loc[s,'sample_type'],g,dis,pres,f))
m=pd.DataFrame(rows,columns='sample paz tipo gruppo malattia cons file'.split())
old=set(pd.read_csv(RADICE + 'pdx_models.tsv',sep='\t',dtype=str).paz)
m['in318841']=[any(s.startswith(o) for o in old) for s in m['sample']]
m.to_csv(D+'samples.tsv',sep='\t',index=False)
print(m.groupby(['gruppo','tipo']).paz.nunique().to_string())
def leggi(f): return pd.read_csv(f,sep='\t',header=None,index_col=0,comment='_')[1]
C={s:leggi(f) for s,f in zip(m['sample'],m.file)}
X=pd.DataFrame(C).fillna(0).astype(int)
# A: in the mouse, sum per patient
x=m[m.tipo=='Xenograft']
A=pd.DataFrame({p:X[list(g['sample'])].sum(axis=1) for p,g in x.groupby('paz')})
ia=x.groupby('paz').agg(gruppo=('gruppo','first'),vecchio=('in318841','max'))
A.to_csv(D+'A_counts.tsv',sep='\t'); ia.to_csv(D+'A_info.tsv',sep='\t')
print('A',ia.groupby(['gruppo','vecchio']).size().to_string())
# B: diagnosis, one per patient
d=m[m.tipo=='Diagnosis'].sort_values('sample').drop_duplicates('paz')
X[list(d['sample'])].to_csv(D+'B_counts.tsv',sep='\t'); d[['sample','paz','gruppo','cons','malattia']].to_csv(D+'B_info.tsv',sep='\t',index=False)
print('B',d.groupby(['gruppo','cons']).size().to_string())
X.to_csv(D+'all_counts.tsv',sep='\t')
