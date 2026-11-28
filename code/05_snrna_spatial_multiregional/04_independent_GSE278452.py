"""Independent raw-matrix patient/compartment audit of GSE278452."""
from pathlib import Path
import json
import numpy as np,pandas as pd,h5py
from scipy.io import mmread
from scipy import stats
from statsmodels.stats.multitest import multipletests
from threadpoolctl import threadpool_limits
R=Path(__file__).resolve().parents[3];O=R/'results/manuscript_audit_20261120_v2/cell_external';D=R/'data'
HOX=['HOXA1','HOXA2','HOXA3','HOXA4','HOXB1','HOXB2','HOXB3','HOXB4','HOXC4','HOXD1','HOXD3','HOXD4']
targets=['ALX3','TFAP2A','SSTR2','PECAM1']+HOX
agg=pd.read_csv(D/'GSE278452_aggregation.csv.gz');b=pd.read_csv(D/'GSE278452_barcodes.tsv.gz',header=None)[0].astype(str)
sample_order=agg.sample_id.tolist();cellids=[sample_order[int(s.rsplit('-',1)[1])-1]+'_'+s.rsplit('-',1)[0]+'-1' for s in b]
meta=pd.DataFrame(dict(cell_id=cellids,col_index=np.arange(len(b))))
ct=pd.read_csv(D/'GSE278452_celltype_annotations.csv.gz');qc=pd.read_csv(D/'GSE278452_qc_metrics_with_metadata.csv.gz')
meta=meta.merge(ct,on='cell_id',how='left',validate='one_to_one').merge(qc[['cell_id','sample','group']],on='cell_id',how='left',validate='one_to_one')
meta=meta[meta.cell_type.notna()].copy()
# Original specimen names encode MEN## plus primary/recurrent suffix; preserve names.
meta['patient']=meta['sample'].str.extract(r'(MEN\d+)')[0]
assert meta.patient.notna().all()
features=pd.read_csv(D/'GSE278452_features.tsv.gz',sep='\t',header=None);gn=features[1].astype(str).to_numpy()
coords={}
with h5py.File(D/'revision_20261119/Vinsland2026_loom/HumanMeningesDev_All_cells.agg.loom','r') as h:
 a=h['row_attrs'];gs=a['Gene'][:];cs=a['Chromosome'][:];ss=a['Start'][:]
 for g,c,s in zip(gs,cs,ss):
  g=g.decode() if isinstance(g,bytes) else str(g);c=c.decode() if isinstance(c,bytes) else str(c);coords[g]=(c.replace('chr',''),int(s))
chr=np.array([coords.get(g,('',0))[0] for g in gn]);pos=np.array([coords.get(g,('',0))[1] for g in gn]);refmask=np.isin(chr,[str(i) for i in range(2,22)]);mask22=(chr=='22')&(pos>15000000);mask1=(chr=='1')&(pos>0)&(pos<123000000)
print('Loading raw GSE278452 matrix',flush=True)
with threadpool_limits(limits=4):X=mmread(D/'GSE278452_matrix.mtx.gz').tocsr()
X=X[:,meta.col_index.to_numpy()].tocsr();meta['total_UMI']=np.asarray(X.sum(axis=0)).ravel();ref=np.asarray(X[refmask].sum(axis=0)).ravel()
ix22=np.flatnonzero(mask22);exp22=ix22[np.asarray((X[ix22]>0).mean(axis=1)).ravel()>=.02]
meta['frac22']=np.asarray(X[exp22].sum(axis=0)).ravel()/ref;meta['frac1']=np.asarray(X[mask1].sum(axis=0)).ravel()/ref
for g in targets:meta['UMI_'+g]=np.asarray(X[np.flatnonzero(gn==g)].sum(axis=0)).ravel()
meta['UMI_HOX1_4']=meta[['UMI_'+g for g in HOX]].sum(axis=1)
meta.to_csv(O/'GSE278452_independent_per_nucleus.csv.gz',index=False,compression='gzip')
pb=[];arm=[]
refct=['Macrophage','NK/T cells','Endothelial cells','B cell','Dendritic cell']
for (p,c),z in meta.groupby(['patient','cell_type']):
 rec=dict(Patient=p,Cell_Type=c,N_Nuclei=len(z),Total_UMI=z.total_UMI.sum())
 for g in targets+['HOX1_4']:rec['CPM_'+g]=1e6*z['UMI_'+g].sum()/z.total_UMI.sum()
 pb.append(rec)
 for reg,field in [('chr22q','frac22'),('chr1p','frac1')]:
  rr=meta[(meta.patient==p)&meta.cell_type.isin(refct)][field].median()
  arm.append(dict(Patient=p,Cell_Type=c,arm=reg,expression_ratio=np.log2((z[field].median()+1e-6)/(rr+1e-6))))
pb=pd.DataFrame(pb);pb.to_csv(O/'GSE278452_independent_raw_patient_pseudobulk.csv',index=False)
pd.DataFrame(arm).to_csv(O/'GSE278452_independent_raw_arm_ratios.csv',index=False)
paired=[]
for g in targets+['HOX1_4']:
 w=pb.pivot(index='Patient',columns='Cell_Type',values='CPM_'+g)
 for c in ['Endothelial cells','Fibroblasts','Macrophage','NK/T cells']:
  z=w[['Cancer cells',c]].dropna();v=np.log2(z['Cancer cells']+1)-np.log2(z[c]+1)
  paired.append(dict(Gene=g,Contrast='Cancer_vs_'+c,n=len(v),mean_tumor_CPM=z['Cancer cells'].mean(),mean_other_CPM=z[c].mean(),mean_diff=v.mean(),p=stats.wilcoxon(v).pvalue if np.any(v) else 1))
paired=pd.DataFrame(paired);paired['BH68_q']=multipletests(paired.p,method='fdr_bh')[1];paired.to_csv(O/'GSE278452_independent_68_tests.csv',index=False)
density=meta.groupby('cell_type').agg(n_nuclei=('cell_id','size'),ALX3_UMI=('UMI_ALX3','sum'),total_UMI=('total_UMI','sum'));density['ALX3_UMI_per_nucleus']=density.ALX3_UMI/density.n_nuclei;density.to_csv(O/'GSE278452_independent_density.csv')
summary=dict(n_nuclei=len(meta),n_patients=meta.patient.nunique(),n_specimens=meta['sample'].nunique(),matrix_n_genes=X.shape[0],chr22q_expressed_gene_count=len(exp22),chr1p_annotation_gene_count=int(mask1.sum()),total_annotated_UMI=int(meta.total_UMI.sum()))
(O/'GSE278452_independent_raw_summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary))
