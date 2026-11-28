"""Independent audit of frozen 2026-11-20 v2; write only audit outputs."""
from pathlib import Path
import itertools, json
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT=Path(__file__).resolve().parents[3]
OUT=ROOT/'results/manuscript_audit_20261120_v2/cell_external'
OUT.mkdir(parents=True,exist_ok=True)
EXT=ROOT/'results/reaudit_20261118/external_rescue/corrected_metadata'
ENH=ROOT/'results/enhancement_20261118'
RNA=pd.read_csv(EXT/'GSE84263_corrected_sample_scores.csv')
DNA=pd.read_csv(EXT/'GSE91375_corrected_sample_scores.csv')
yes=lambda s:s.astype(str).str.lower().isin(['true','1','yes'])
rows=[]
for name,full,targets in [('RNA',RNA,['ALX3','NC_Canonical29','HOX_Anterior_1_4']),('DNA',DNA,['ALX3_All__source_plus_static','ALX3_TSS__source_plus_static','HOX1_4_All__source_plus_static'])]:
 linked=full[yes(full.clinical_joined)]
 linked.to_csv(OUT/f'{name}_all_clinically_linked.csv',index=False)
 linked.groupby(['Location','region'],dropna=False).size().rename('n').reset_index().to_csv(OUT/f'{name}_anatomic_crosswalk.csv',index=False)
 strict=linked[linked.region.isin(['forebrain','posterior_fossa'])]
 subsets={'strict':strict}
 if name=='RNA':subsets['dual_identifier']=strict[yes(strict.dual_identifier_agreement)]
 else:subsets['NF2_or22q']=strict[yes(strict.NF2_or22q_reported)]
 for sub,d in subsets.items():
  for target in targets:
   x=d.loc[d.region=='forebrain',target].to_numpy(float); y=d.loc[d.region=='posterior_fossa',target].to_numpy(float)
   row=dict(cohort=name,subset=sub,target=target,n_forebrain=len(x),n_posterior=len(y),mean_difference=float(x.mean()-y.mean()),Hodges_Lehmann=float(np.median(x[:,None]-y)),SD_forebrain=float(x.std(ddof=1)),SD_posterior=float(y.std(ddof=1)),MW_auto_p=stats.mannwhitneyu(x,y,method='auto').pvalue,MW_exact_p=stats.mannwhitneyu(x,y,method='exact').pvalue)
   if name=='DNA' and sub=='NF2_or22q':
    v=np.r_[x,y]; observed=abs(x.mean()-y.mean()); ds=[]
    for ix in itertools.combinations(range(len(v)),len(y)):
     a=v[list(ix)].sum();ds.append((v.sum()-a)/len(x)-a/len(y))
    row.update(exact_allocations=len(ds),exact_mean_p=float(np.mean(np.abs(ds)>=observed-1e-12)),exact_estimator='unadjusted mean difference; no batch/grade adjustment')
   rows.append(row)
stats_df=pd.DataFrame(rows)
for _,ix in stats_df.groupby(['cohort','subset']).groups.items():
 stats_df.loc[ix,'MW_auto_BH3']=multipletests(stats_df.loc[ix,'MW_auto_p'],method='fdr_bh')[1]
 if stats_df.loc[ix,'exact_mean_p'].notna().all():stats_df.loc[ix,'exact_mean_BH3']=multipletests(stats_df.loc[ix,'exact_mean_p'],method='fdr_bh')[1]
stats_df.to_csv(OUT/'Yale_independent_nonparametric_tests.csv',index=False)
det=pd.read_csv(ROOT/'results/revision_20261117/external_last_search/GSE84263_gene_detection.csv')
det.to_csv(OUT/'Yale_detection_source_column_audit.csv',index=False)
overlap=set(RNA.loc[yes(RNA.clinical_joined),'Sample ID'])&set(DNA.loc[yes(DNA.clinical_joined),'Sample ID'])
raw=RNA[RNA.region.isin(['forebrain','posterior_fossa'])]
f=raw[raw.region=='forebrain'].ALX3_rawlogsignal; p=raw[raw.region=='posterior_fossa'].ALX3_rawlogsignal
summary={'RNA_linked':int(yes(RNA.clinical_joined).sum()),'DNA_linked':int(yes(DNA.clinical_joined).sum()),'shared_MN_identifiers':sorted(overlap),'n_shared':len(overlap),'raw_ALX3_SD_forebrain':f.std(ddof=1),'raw_ALX3_SD_posterior':p.std(ddof=1),'SD_ratio':f.std(ddof=1)/p.std(ddof=1),'variance_ratio':f.var(ddof=1)/p.var(ddof=1)}

# Reconstruct patient pooled counts from specimen-level counts; retain all specimen MCs.
s=pd.read_csv(ENH/'sc_rnaseq/Maas2026_sample_celltype_gene_expression.csv')
s['patient']=s['sample'].str.replace(r'_tumor\d+$','',regex=True)
p=s.groupby(['patient','celltype','gene'])[['n_cells','total_umi','umi_sum','n_pos_cells']].sum().reset_index()
p['cpm']=1e6*p.umi_sum/p.total_umi;p['log2_cpm1']=np.log2(1+p.cpm)
p.to_csv(OUT/'Maas_patient_pseudobulk_reconstructed.csv',index=False)
original=pd.read_csv(ENH/'sc_rnaseq/Maas2026_patient_pooled_celltype_gene_expression.csv')
j=p.merge(original,on=['patient','celltype','gene'],suffixes=['_fresh','_old'],validate='one_to_one')
summary['Maas_patient_pseudobulk_max_abs_CPM_error']=float(np.max(np.abs(j.cpm_fresh-j.cpm_old)))
u=s[s.gene.eq('ALX3')].drop_duplicates(['sample','celltype'])
summary.update(Maas_n_cells=int(u.n_cells.sum()),Maas_samples=s['sample'].nunique(),Maas_patients=s.patient.nunique())
spec=s[['patient','sample','MC_rds','WHO_rds']].drop_duplicates().sort_values(['patient','sample'])
spec.to_csv(OUT/'Maas_specimen_MC_WHO_mapping.csv',index=False)
mixed=spec.groupby('patient').filter(lambda d:d.MC_rds.nunique()>1)
mixed.to_csv(OUT/'Maas_mixed_MC_patient_specimens.csv',index=False)
summary['Maas_patients_with_mixed_MC']=sorted(mixed.patient.unique())
targets=['ALX3','TFAP2A','SET_HOX1_4','SSTR2','PECAM1','HOXA1','HOXA2','HOXA3','HOXA4','HOXB1','HOXB2','HOXB3','HOXB4','HOXC4','HOXD1','HOXD3','HOXD4']
out=[]
for g in targets:
 w=p[p.gene.eq(g)].pivot(index='patient',columns='celltype',values='log2_cpm1')
 c=p[p.gene.eq(g)].pivot(index='patient',columns='celltype',values='cpm')
 for ct in ['endothelial','macrophage','lymphocyte']:
  z=w[['neoplastic',ct]].dropna();v=(z.neoplastic-z[ct]).to_numpy()
  out.append(dict(gene=g,contrast='neoplastic_vs_'+ct,n=len(v),mean_difference=v.mean(),mean_neoplastic_CPM=c.loc[z.index,'neoplastic'].mean(),mean_other_CPM=c.loc[z.index,ct].mean(),Wilcoxon_p=stats.wilcoxon(v).pvalue if np.any(v) else 1))
out=pd.DataFrame(out);out['BH_all51']=multipletests(out.Wilcoxon_p,method='fdr_bh')[1]
out.to_csv(OUT/'Maas_recomputed_51_paired_tests.csv',index=False)

# Index-only sensitivity guards against pooling later tumors into index-MC labels.
index=spec.drop_duplicates('patient')[['patient','sample','MC_rds','WHO_rds']]
index=index.merge(s[s.celltype.eq('neoplastic')],on=['patient','sample','MC_rds','WHO_rds'])
index[index.gene.eq('ALX3')].to_csv(OUT/'Maas_index_only_ALX3_vs_pooled.csv',index=False)
summary['Maas_mixed_MC_specimens']=mixed.to_dict('records')
(OUT/'Yale_Maas_independent_summary.json').write_text(json.dumps(summary,indent=2,default=str),encoding='utf-8')
print(json.dumps(summary,indent=2,default=str))
