"""Exhaustive 39-HOX gene slopes and a patient-level paralog interaction summary.
No gene is treated as an independent biological replicate. Primary raw QC and
original deposited common-probe results are analyzed with identical patient units.
"""
from pathlib import Path
import json,re,sys
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
sys.stdout.reconfigure(encoding='utf-8')
ROOT=Path(__file__).resolve().parents[2];O=ROOT/'results/revision_20261117/core';M=ROOT/'results/revision_20261117/methylation'
A=pd.read_csv(M/'target_probe_annotation_context.csv');GS=json.loads((O/'canonical_gene_sets.json').read_text());HOX=GS['HOX_Total_39'];assert len(HOX)==39
files=list(M.glob('GSE212449_*_target_noob_beta.csv.gz'));assert len(files)==2
raw=pd.concat([pd.read_csv(f,index_col=0)for f in files],axis=1,join='inner');F=pd.read_csv(M/'GSE212449_common_probe_filter_decisions.csv.gz',index_col=0);raw=raw.loc[raw.index.intersection(F.index[F.pass95_static])]
old=pd.read_pickle(ROOT/'results/spinal_65_target_cpg_betas.pkl');old=old.loc[old.index.intersection(pd.read_pickle(ROOT/'results/baylor_110_target_cpg_betas.pkl').index)]
meta=pd.read_csv(O/'spinal_unique_patients.csv');q=pd.read_csv(M/'GSE212449_all_sample_QC.csv');passed=set(q.loc[~q.sample_fail,'GSM']);RG=np.random.default_rng(20261117);B=19999
GENE=[];TREND=[];VALUES=[];PC=[]

def wild_patient_p(d,fit):
 # HC2-adjusted Rademacher wild null bootstrap; studentize each sample with HC3.
 null=smf.ols('score~C(who_grade)+C(Array_Platform)+age+C(Sex)',d).fit();X=fit.model.exog;P=np.linalg.pinv(X);H=X@P;h=np.diag(H);hn=null.get_influence().hat_matrix_diag;j=fit.model.exog_names.index('vert');res=null.resid.to_numpy()/np.sqrt(1-hn);mu=null.fittedvalues.to_numpy();signs=RG.choice(np.array([-1.,1.]),size=(len(d),B));Y=mu[:,None]+res[:,None]*signs;bet=P@Y;err=Y-X@bet;se=np.sqrt(np.sum(((P[j,:]/(1-h))[:,None]*err)**2,axis=0));ts=bet[j]/se;t=float(fit.tvalues['vert']);p=(1+np.sum(np.abs(ts)>=abs(t)))/(B+1);return p

for pipeline,mat,md in [('noob_QC95_static',raw,meta[meta.GSM.isin(passed)]),('deposited_original_common3365',old,meta)]:
 sets={'NF2_22q_patients':md[md.Driver_Group_Spinal.eq('NF2_22q_Altered')&md.vert.notna()],'actual_NF2_mutated_patients':md[md.nf2_mut.eq('yes')&md.vert.notna()]}
 for context in ['All','TSS_operational','nonTSS_operational','Body_exact']:
  gscore={}
  for gene in HOX:
   a=A[A.Gene.eq(gene)&A.Probe_ID.isin(mat.index)].copy();gg=a.RefGene_Groups.str.split(';');tss=gg.map(lambda r:bool(set(r)&{'TSS200','TSS1500',"5'UTR",'1stExon'}))
   if context=='TSS_operational':a=a[tss]
   elif context=='nonTSS_operational':a=a[~tss]
   elif context=='Body_exact':a=a[gg.map(lambda r:'Body' in r)]
   ids=a.Probe_ID.unique();PC.append(dict(pipeline=pipeline,context=context,gene=gene,n_probes=len(ids),probe_ids=';'.join(ids)))
   if len(ids):gscore[gene]=mat.loc[ids].mean()
   for subset,d in sets.items():
    base=dict(pipeline=pipeline,context=context,gene=gene,cluster=gene[3],paralog_number=int(re.search(r'\d+',gene).group()),subset=subset,n_probes=len(ids),n_patients=len(d),BH_family='39 HOX genes within this pipeline x context x patient subset; unavailable tests assigned p=1')
    if not len(ids):GENE.append(base|dict(status='no CpG in region/universe',rho=np.nan,p_spearman=np.nan,slope=np.nan,ci_low=np.nan,ci_high=np.nan,p_HC3=np.nan));continue
    dd=d.copy();dd['score']=gscore[gene].reindex(dd.GSM).to_numpy();f=smf.ols('score~vert+C(who_grade)+C(Array_Platform)+age+C(Sex)',dd).fit(cov_type='HC3',use_t=True);ci=f.conf_int().loc['vert'];rho,sp=stats.spearmanr(dd.vert,dd.score);GENE.append(base|dict(status='estimated',rho=rho,p_spearman=sp,slope=f.params['vert'],ci_low=ci[0],ci_high=ci[1],p_HC3=f.pvalues['vert']))
  # A fixed-gene within-HOX-cluster paralog slope per patient, then patient-level inference.
  score=pd.DataFrame(gscore).T;genes=score.index.tolist();par=np.array([int(re.search(r'\d+',g).group())for g in genes],float);cluster=np.array([g[3]for g in genes]);center=par.copy()
  for c in sorted(set(cluster)):center[cluster==c]-=par[cluster==c].mean()
  weights=center/np.sum(center**2);axis=pd.Series(weights@score.to_numpy(),index=score.columns)
  for subset,d in sets.items():
   dd=d.copy();dd['score']=axis.reindex(dd.GSM).to_numpy();dd=dd.dropna(subset=['score','vert']).reset_index(drop=True);fit=smf.ols('score~vert+C(who_grade)+C(Array_Platform)+age+C(Sex)',dd).fit(cov_type='HC3',use_t=True);ci=fit.conf_int().loc['vert'];wp=wild_patient_p(dd,fit);rho,sp=stats.spearmanr(dd.vert,dd.score)
   TREND.append(dict(pipeline=pipeline,context=context,subset=subset,n_patients=len(dd),n_genes=len(genes),genes=';'.join(genes),slope_per_vertebra=fit.params['vert'],ci_low=ci[0],ci_high=ci[1],HC3_p=fit.pvalues['vert'],wild_patient_p=wp,wild_B=B,Spearman_rho=rho,Spearman_p=sp,unit='beta-methylation per paralog number per vertebra; patient biological unit',definition='Gene-equal within-HOX-cluster-centered paralog slope for each patient; outer regression adjusted for grade/platform/age/sex; genes fixed, not independent replicates'))
   VALUES.extend(dict(pipeline=pipeline,context=context,subset=subset,GSM=g,patient_id=pid,vertebra=v,paralog_methylation_slope=s)for g,pid,v,s in zip(dd.GSM,dd.patient_id,dd.vert,dd.score))
G=pd.DataFrame(GENE)
for _,ix in G.groupby(['pipeline','context','subset']).groups.items():
 G.loc[ix,'q_BH39_HC3']=multipletests(G.loc[ix,'p_HC3'].fillna(1),method='fdr_bh')[1];G.loc[ix,'q_BH39_Spearman']=multipletests(G.loc[ix,'p_spearman'].fillna(1),method='fdr_bh')[1]
T=pd.DataFrame(TREND)
for _,ix in T.groupby('pipeline').groups.items():
 T.loc[ix,'wild_BH8_q']=multipletests(T.loc[ix,'wild_patient_p'],method='fdr_bh')[1];T.loc[ix,'HC3_BH8_q']=multipletests(T.loc[ix,'HC3_p'],method='fdr_bh')[1]
G.to_csv(O/'spinal_39HOX_gene_context_slopes_BH39.csv',index=False);T.to_csv(O/'spinal_patient_level_paralog_interaction.csv',index=False);pd.DataFrame(VALUES).to_csv(O/'spinal_patient_level_paralog_scores.csv',index=False);pd.DataFrame(PC).to_csv(O/'spinal_39HOX_context_probe_inventory.csv',index=False)
summary=[]
for key,z in G.groupby(['pipeline','context','subset']):
 sig=z[z.q_BH39_HC3.lt(.05)];summary.append(dict(pipeline=key[0],context=key[1],subset=key[2],n_tested=z.status.eq('estimated').sum(),n_defined=39,n_BH39_significant=len(sig),n_negative=(sig.slope<0).sum(),n_positive=(sig.slope>0).sum(),negative_genes=';'.join(sig.loc[sig.slope<0,'gene']),positive_genes=';'.join(sig.loc[sig.slope>0,'gene'])))
SUMMARY=pd.DataFrame(summary);SUMMARY.to_csv(O/'spinal_39HOX_gene_context_summary.csv',index=False)
(O/'spinal_39HOX_methods.json').write_text(json.dumps(dict(primary_pipeline='noob_QC95_static',gene_tests='HC3 residual-df t intervals, covariates WHOgrade/platform/age/sex, BH39 per context and patient subset; missing region assigned p=1 in39-family',paralog_inference='Fixed39gene set (or available-context subset); patient-level linear within-HOX-cluster centered paralog summary; HC3 covariate regression and HC2 Rademacher null wild bootstrap withHC3 studentization,19999draws,seed20261117; BH8 per pipeline across4contexts x2patient subsets',limitations='Exploratory audit sensitivity, not a preregistered biological endpoint. A scalar linear paralog summary does not establish every gene or cluster follows strict colinearity. No gene-level independent-replicate assumption.',all_genes=HOX),indent=2),encoding='utf-8')
print(SUMMARY[SUMMARY.pipeline.eq('noob_QC95_static')].to_string(index=False));print(T[T.pipeline.eq('noob_QC95_static')][['context','subset','n_patients','n_genes','slope_per_vertebra','HC3_p','wild_patient_p','wild_BH8_q']].to_string(index=False))
