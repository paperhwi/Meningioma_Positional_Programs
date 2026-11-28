"""Recalculate all 44 Visium sections from cached matrices and tissue positions.
No existing analysis module is imported. Preserve raw data and all old results.
"""
from pathlib import Path
import io,gzip,json,tarfile,re,hashlib,urllib.request
from concurrent.futures import ThreadPoolExecutor
import h5py
import numpy as np
import pandas as pd
from scipy import sparse,stats
from scipy.io import mmread
from statsmodels.stats.multitest import multipletests
R=Path(__file__).resolve().parents[3];O=R/'results/manuscript_audit_20261120_v2/cell_external';O.mkdir(parents=True,exist_ok=True)
D=R/'data/enhancement_20261118/spatial_visium'
P=R/'results/enhancement_20261118/spatial_visium'
old=pd.read_csv(P/'Visium_44_sections_summary.csv')
HOX=['HOXA1','HOXA2','HOXA3','HOXA4','HOXB1','HOXB2','HOXB3','HOXB4','HOXC4','HOXD1','HOXD3','HOXD4']
NICHES={'SSTR2':['SSTR2'],'Vascular':['PECAM1','VWF','CLDN5','FLT1','CDH5','ENG'],'Macrophage':['CD163','CD68','C1QA','C1QB','CSF1R','TYROBP'],'CNS':['GFAP','AQP4','MBP','PLP1','SNAP25','SYT1']}
focal={'ALX3':['ALX3'],'HOXD3':['HOXD3'],'SET_HOX1_4':HOX}
def read_positions(raw):
 first=raw.splitlines()[0]
 df=pd.read_csv(io.StringIO(raw),header=0 if ('barcode' in first.lower() or 'in_tissue' in first) else None)
 df.columns=['barcode','in_tissue','array_row','array_col','pxl_row','pxl_col'];return df.set_index('barcode')
def partial(x,y,z):
 x=stats.rankdata(x);y=stats.rankdata(y);z=stats.rankdata(z)
 X=np.c_[np.ones(len(z)),z]
 x=x-X@np.linalg.lstsq(X,x,rcond=None)[0];y=y-X@np.linalg.lstsq(X,y,rcond=None)[0]
 return np.corrcoef(x,y)[0,1] if np.std(x)>1e-12 and np.std(y)>1e-12 else np.nan
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(2**20),b''):h.update(b)
 return h.hexdigest()
sec=[];cor=[];manifest=[];cnv=[];genes=[];tumcpms={}
gpl=R/'data/revision_20261117/external_last_search/GPL10558.annot.gz'
band={};header=None
with gzip.open(gpl,'rt',encoding='utf-8',errors='replace') as f:
 for line in f:
  if line.startswith('ID\t'):header=line.rstrip('\n').split('\t');continue
  if header and not line.startswith(('!','^','#')):
   vals=line.rstrip('\n').split('\t')
   if len(vals)==len(header):
    d=dict(zip(header,vals));g=d['Gene symbol'].strip();b=d['Chromosome location'].strip()
    if g and b:band.setdefault(g,b)
arms={arm:{g for g,b in band.items() if b.startswith(arm.replace('chr',''))} for arm in ['chr1p','chr1p13','chr1q','chr6q','chr10q','chr14q','chr22q']}
for row in old.itertuples():
 folder=D/row.cohort
 if row.cohort=='GSE313694':
  h5=next(folder.glob(row.gsm+'*.h5'));tp=next(folder.glob(row.gsm+'*spatial*.tar*'))
  with h5py.File(h5,'r') as h:
   g=h['matrix'];X=sparse.csc_matrix((g['data'][:],g['indices'][:],g['indptr'][:]),shape=tuple(g['shape'][:]))
   bc=[x.decode() for x in g['barcodes'][:]];gn=np.array([x.decode() for x in g['features']['name'][:]])
  with tarfile.open(tp) as tf:
   m=next(x for x in tf.getmembers() if 'tissue_positions' in x.name and x.name.endswith('.csv'));pos=read_positions(tf.extractfile(m).read().decode())
  files=[h5,tp]
 else:
  mt=next(folder.glob(row.gsm+'*matrix.mtx*'));ft=next(folder.glob(row.gsm+'*features.tsv*'));bp=next(folder.glob(row.gsm+'*barcodes.tsv*'));tp=next(folder.glob(row.gsm+'*tissue_positions*'))
  X=mmread(mt).tocsc();gn=pd.read_csv(ft,sep='\t',header=None)[1].to_numpy(str);bc=pd.read_csv(bp,header=None)[0].tolist()
  op=gzip.open if tp.suffix=='.gz' else open
  with op(tp,'rt') as f:pos=read_positions(f.read())
  files=[mt,ft,bp,tp]
 assert len(set(bc))==len(bc) and pos.index.is_unique
 aligned=pos.reindex(bc);total=np.asarray(X.sum(axis=0)).ravel();ng=np.asarray((X>0).sum(axis=0)).ravel()
 keep=(aligned.in_tissue.fillna(0).to_numpy()==1)&(total>=200)&(ng>=100)
 K=X[:,keep].tocsr();t=total[keep].astype(float)
 def count(gs):
  ix=np.flatnonzero(np.isin(gn,gs));return np.asarray(K[ix].sum(axis=0)).ravel().astype(float)
 def log(gs):return np.log2(1+1e6*count(gs)/t)
 rec=dict(gsm=row.gsm,cohort=row.cohort,unique_tumor=row.unique_tumor,n_spots_qc=int(keep.sum()),total_UMI=int(t.sum()))
 for f,gs in focal.items():
  v=count(gs);rec[f+'_positive_spots']=int((v>0).sum());rec[f+'_CPM']=1e6*v.sum()/t.sum();rec[f+'_pct_spots']=100*(v>0).mean()
  if (v>0).sum()>=10:
   for niche,ngs in NICHES.items():cor.append(dict(gsm=row.gsm,cohort=row.cohort,unique_tumor=row.unique_tumor,feature=f,niche=niche,rho=partial(log(gs),log(ngs),np.log2(1+t))))
 sec.append(rec)
 for p in files:manifest.append(dict(path=str(p.relative_to(R)),size=p.stat().st_size,sha256=sha(p)))
 if row.cohort=='GSE299374':
  s=count(['SSTR2']);g=count(['GFAP']);n=count(['SNAP25']);tm=(s>0)&(g==0);tc=(s>=2)&(g==0);br=(s==0)&((g>=2)|(n>=2))
  rec.update(tumor_spots=int(tm.sum()),strict_tumor_spots=int(tc.sum()),brain_spots=int(br.sum()),tumor_spots_SNAP25_pos=int(((n>0)&tm).sum()))
  gene_list=['ALX3','UBL4B','SLC6A17','ALX4','TFAP2B','TFAP2A','HOXA2','HOXA3','HOXB2','HOXB3','HOXC4','HOXD3','SSTR2','NF2','CCN3','MGP','SLC4A4','MKI67','TOP2A','BIRC5','CCNB1','CCNB2','CDC20','AURKA','AURKB','FOXM1','PCNA']
  for z in gene_list:
   v=count([z]);genes.append(dict(Tumor=row.unique_tumor,Gene=z,Tumor_CPM=1e6*v[tm].sum()/t[tm].sum(),Tumor_pct_pos=100*(v[tm]>0).mean()))
  a=np.asarray(K[:,tc].sum(axis=1)).ravel();b=np.asarray(K[:,br].sum(axis=1)).ravel();a=a*1e6/a.sum();b=b*1e6/b.sum();tumcpms[row.unique_tumor]=(gn,a)
  valid=(a>=10)&(b>=10);center=np.median(np.log2(a[valid]/b[valid]));lr=np.log2((a+1e-6)/(b+1e-6))-center
  for arm,gs in arms.items():
   v=lr[valid&np.isin(gn,list(gs))];cnv.append(dict(Comparison=row.unique_tumor+'_vs_OwnBrain',Arm=arm,n_genes=len(v),Median_log2Ratio=np.median(v),Wilcoxon_P=stats.wilcoxon(v).pvalue))
 print(row.gsm,keep.sum(),flush=True)

g1,c1=tumcpms['Meningioma1_NP21-104'];g2,c2=tumcpms['Meningioma2_N21-202'];assert np.array_equal(g1,g2)
valid=(c1>=10)&(c2>=10);lr=np.log2((c1+1e-6)/(c2+1e-6))-np.median(np.log2(c1[valid]/c2[valid]))
for arm,gs in arms.items():
 v=lr[valid&np.isin(g1,list(gs))];cnv.append(dict(Comparison='Direct_NP21-104_vs_N21-202',Arm=arm,n_genes=len(v),Median_log2Ratio=np.median(v),Wilcoxon_P=stats.wilcoxon(v).pvalue))
sec=pd.DataFrame(sec);sec.to_csv(O/'Visium_raw_recomputed_section_QC.csv',index=False)
cor=pd.DataFrame(cor);cor.to_csv(O/'Visium_raw_recomputed_section_partial_correlations.csv',index=False)
pd.DataFrame(manifest).to_csv(O/'Visium_raw_file_SHA256_manifest.csv',index=False)
pd.DataFrame(cnv).to_csv(O/'GSE299374_raw_recomputed_arm_expression.csv',index=False)
pd.DataFrame(genes).to_csv(O/'GSE299374_raw_recomputed_gene_profiles.csv',index=False)
tum=cor.groupby(['unique_tumor','cohort','feature','niche']).rho.mean().reset_index();tum.to_csv(O/'Visium_independent_tumor_correlations.csv',index=False)
summ=[]
for (f,n),d in tum.groupby(['feature','niche']):
 v=d.rho.dropna().to_numpy();se=v.std(ddof=1)/np.sqrt(len(v));ci=stats.t.ppf(.975,len(v)-1)*se
 summ.append(dict(feature=f,niche=n,n=len(v),mean=v.mean(),CI_low=v.mean()-ci,CI_high=v.mean()+ci,Wilcoxon_p=stats.wilcoxon(v).pvalue))
summ=pd.DataFrame(summ);summ['BH12_q']=multipletests(summ.Wilcoxon_p,method='fdr_bh')[1];summ.to_csv(O/'Visium_independent_BH12.csv',index=False)
pairs=[]
for f,d in tum.groupby('feature'):
 w=d.pivot(index='unique_tumor',columns='niche',values='rho')[['SSTR2','Vascular']].dropna();v=w.SSTR2-w.Vascular
 pairs.append(dict(feature=f,n=len(v),difference=v.mean(),Wilcoxon_p=stats.wilcoxon(v).pvalue))
pairs=pd.DataFrame(pairs);pairs['BH3_q']=multipletests(pairs.Wilcoxon_p,method='fdr_bh')[1];pairs.to_csv(O/'Visium_independent_BH3_paired.csv',index=False)
# Same tests in Maas only to distinguish cross-cohort dependence from new independent data.
maas=[]
for (f,n),d in tum[tum.cohort=='GSE313694'].groupby(['feature','niche']):
 v=d.rho.dropna().to_numpy();maas.append(dict(feature=f,niche=n,n=len(v),mean=v.mean(),Wilcoxon_p=stats.wilcoxon(v).pvalue))
maas=pd.DataFrame(maas);maas['BH12_q']=multipletests(maas.Wilcoxon_p,method='fdr_bh')[1];maas.to_csv(O/'Visium_Maas_only_BH12_sensitivity.csv',index=False)
summary=dict(sections=len(sec),unique_tumors=sec.unique_tumor.nunique(),spots=int(sec.n_spots_qc.sum()),cohorts=sec.groupby('cohort').agg(n_sections=('gsm','size'),unique_tumors=('unique_tumor','nunique'),spots=('n_spots_qc','sum')).to_dict('index'),input_matrices_recomputed=44)
(O/'Visium_independent_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8');print(json.dumps(summary,indent=2))
