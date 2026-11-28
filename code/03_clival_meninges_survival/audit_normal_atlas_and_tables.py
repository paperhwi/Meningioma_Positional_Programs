import sys,json
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
from scipy import stats
from statsmodels.stats.multitest import multipletests

sys.stdout.reconfigure(encoding='utf-8')
ROOT=Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
OUT=ROOT/'results/manuscript_audit_20261120_v2/normal_atlas';OUT.mkdir(exist_ok=True)
sets={
 'CPM_ALX3':['ALX3'],'CPM_ALX1':['ALX1'],'CPM_ALX4':['ALX4'],'CPM_TFAP2A':['TFAP2A'],'CPM_TFAP2B':['TFAP2B'],'CPM_HOXD3':['HOXD3'],
 'CPM_HOX1_4':['HOXA1','HOXA2','HOXA3','HOXA4','HOXB1','HOXB2','HOXB3','HOXB4','HOXC4','HOXD1','HOXD3','HOXD4'],
 'CPM_HOX5_8':['HOXA5','HOXA6','HOXA7','HOXB5','HOXB6','HOXB7','HOXB8','HOXC5','HOXC6','HOXC8','HOXD8'],
 'CPM_HOX9_13':['HOXA9','HOXA10','HOXA11','HOXA13','HOXB9','HOXB13','HOXC9','HOXC10','HOXC11','HOXC12','HOXC13','HOXD9','HOXD10','HOXD11','HOXD12','HOXD13'],
 'CPM_Topic17':['MGP','ATP1B1','COL8A1','SLC26A7','BMPER','NPPC','FXYD5','MRLN','SAMD11','ADAMTSL3','MFAP5','KCNJ2','FXYD7'],
 'CPM_Topic20':['CCN3','TRPM3','NR3C2','CHRM3','ITGBL1','STXBP6','PKP2','CA8','SEMA3D','PVALB','VSIR','ITGB4','TMOD1','CDH1','TNNT2'],
 'CPM_Topic30':['SLC4A4','KCNMA1','SLC26A2','EFEMP1','SLC47A1','ADAMTSL1','LINGO2','FGL2','TLL1','DNASE1L3','SLC26A7','PLXNA4','PPDPFL','NPNT','DIRAS2']}
decode=lambda a:[v.decode() if isinstance(v,bytes) else str(v) for v in a]
with h5py.File(ROOT/'data/revision_20261119/Vinsland2026_loom/HumanMeningesDev_Fibroblasts.agg.loom','r') as f:
 genes=decode(f['row_attrs/Gene'][:]);gidx={g:i for i,g in enumerate(genes)}
 n=f['matrix'].shape[1];sums=np.zeros(n)
 for s in range(0,len(genes),2048):sums+=f['matrix'][s:s+2048,:].sum(axis=0,dtype=np.float64)
 ca=f['col_attrs'];counts=ca['NCells'][:]
 fn=ca['Tissue_F_D_Meninges'][:]+ca['Tissue_F_V_Meninges'][:]
 mh=ca['Tissue_MH_D_Meninges'][:]+ca['Tissue_MH_V_Meninges'][:]
 frac=np.divide(fn,fn+mh,out=np.full(n,np.nan),where=(fn+mh)>0)
 rows=[]
 for name,gs in sets.items():
  ii=sorted(gidx[g] for g in gs if g in gidx)
  v=f['matrix'][ii,:].sum(axis=0)/sums*1e6
  ant=frac>=.7;post=frac<=.3;valid=np.isfinite(frac)
  a=v[ant];b=v[post]
  rho,p=stats.spearmanr(frac[valid],v[valid])
  rows.append({'Feature':name,'N_Forebrain_Clusters':int(ant.sum()),'N_MidHind_Clusters':int(post.sum()),'Forebrain_Weighted_CPM':float(np.average(a,weights=counts[ant])),'MidHind_Weighted_CPM':float(np.average(b,weights=counts[post])),'MW_P':float(stats.mannwhitneyu(np.log2(a+1),np.log2(b+1)).pvalue),'Spearman_ForebrainFrac_rho':float(rho),'Spearman_ForebrainFrac_P':float(p)})
 meta={'n_clusters':n,'cell_count':int(counts.sum()),'n_finite_regional_fraction':int(np.isfinite(frac).sum()),'forebrain_n':int((frac>=.7).sum()),'midhind_n':int((frac<=.3).sum()),'agg_column_attributes':list(ca.keys()),'independent_unit':'transcriptional clusters, not independent donors','forebrain_fraction_nan':int(np.isnan(frac).sum())}
d=pd.DataFrame(rows);d['MW_BH_q']=multipletests(d.MW_P,method='fdr_bh')[1];d['Spearman_BH_q']=multipletests(d.Spearman_ForebrainFrac_P,method='fdr_bh')[1]
d.to_csv(OUT/'independent_fibroblast_cluster_statistics.csv',index=False)
old=pd.read_csv(ROOT/'results/revision_20261119/atlas_chip_sn_spatial/Vinsland2026_Fibroblasts_Forebrain_vs_MidHind_stats.csv').set_index('Feature')
new=d.set_index('Feature');delta={c:float((new[c]-old[c]).abs().max()) for c in new.columns}
meta['maximum_abs_difference_vs_reported']=delta
(OUT/'summary.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(meta,ensure_ascii=False,indent=2))

# The linked site crosswalk currently describes pre-deduplication 110 arrays.
cross=pd.read_excel(ROOT/'Supplementary_Tables_20261119.xlsx',sheet_name='TableS3_Site_Crosswalks_Baylor')
cross.groupby('Op_Site_3tier').n.sum().to_csv(OUT/'supplementary_S3_raw110_denominators.csv')
