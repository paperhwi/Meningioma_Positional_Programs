"""Bounded same-source orthogonal methylation check: public GSE91375.
No raw-intensity/Noob claim. Full processed matrix streamed for target rows.
"""
from pathlib import Path
import pandas as pd,numpy as np,json,re,gzip,datetime,hashlib
from scipy import stats
import statsmodels.formula.api as smf
R=Path(__file__).resolve().parents[2];D=R/'data/revision_20261117/external_last_search';O=R/'results/revision_20261117/external_last_search';MD=R/'data/revision_20261117/methylation';MO=R/'results/revision_20261117/methylation'
plan=json.loads((O/'GSE91376_analysis_plan_locked.json').read_text());siteplan=json.loads((O/'GSE84263_analysis_plan_locked.json').read_text())
J=pd.read_csv(O/'GSE91376_GSM_exact_MN_clinical_join.csv');J['region']=J.Location.map(siteplan['anatomy']).fillna('excluded');J['NF2_22q_reported']=J.Mutation.fillna('').str.contains('NF2|Chr22').astype(int)
J['clinical_joined']=J['Sample ID'].notna();assert J[J.clinical_joined]['Sample ID'].is_unique
A=pd.read_csv(MO/'target_probe_annotation_context.csv');SN=pd.read_csv(MO/'minfi_450K_hg19_SNP_annotation.csv').set_index('Probe_ID');cross=set(pd.read_csv(MD/'Chen2013_crossreactive450K.csv').iloc[:,0])|set(pd.read_csv(MD/'Pidsley2016_crossreactiveEPIC.csv').iloc[:,0])
SN['static_pass']=SN.chr.isin(['chr'+str(i) for i in range(1,23)])&SN.index.str.startswith('cg')&~SN.CpG_maf.ge(.05)&~SN.SBE_maf.ge(.05)&~SN.index.isin(cross)
GS=json.loads((R/'scripts/objections/genesets.json').read_text());tss=A.RefGene_Groups.fillna('').str.contains(r"TSS200|TSS1500|5.?UTR|1stExon",regex=True)
probe_sets={'ALX3_All':set(A[A.Gene.eq('ALX3')].Probe_ID),'ALX3_TSS':set(A[A.Gene.eq('ALX3')&tss].Probe_ID),'HOX1_4_All':set(A[A.Gene.isin(GS['HOX_Anterior_1_4'])].Probe_ID)}
target=set().union(*probe_sets.values());matrix=D/'GSE91376_GSE91375_series_matrix.txt.gz';header=[]
with gzip.open(matrix,'rt') as h:
 for line in h:
  if line.startswith('!series_matrix_table_begin'):break
  header.append(line.rstrip('\n'))
(D/'GSE91376_processed_matrix_header.txt').write_text('\n'.join(header),encoding='utf-8')
rows=[];count=0;mins=[];maxs=[];na=0;ids=set()
for chunk in pd.read_csv(matrix,sep='\t',comment='!',index_col=0,chunksize=10000):
 assert chunk.index.is_unique and not set(chunk.index)&ids;ids.update(chunk.index);count+=len(chunk)
 x=chunk.to_numpy(dtype=float);assert not np.isinf(x).any();mins.append(np.nanmin(x));maxs.append(np.nanmax(x));na+=int(np.isnan(x).sum())
 sub=chunk.loc[chunk.index.isin(target)]
 if len(sub):rows.append(sub)
B=pd.concat(rows);assert B.index.is_unique and set(B.columns)==set(J.GSM)
assert min(mins)>=0 and max(maxs)<=1, 'Processed beta outside [0,1]; inspect without clipping'
assert not B.isna().any().any(), 'Missing target beta requires explicit denominator sensitivity'
B.to_csv(O/'GSE91376_target_processed_beta.csv.gz',index_label='Probe_ID')
coverage=[];scores=[]
for scheme in ['source_processed','source_plus_static']:
 for name,probes in probe_sets.items():
  avail=probes&set(B.index)
  if scheme=='source_plus_static':avail={p for p in avail if p in SN.index and bool(SN.at[p,'static_pass'])}
  assert avail
  v=B.loc[sorted(avail)].mean(axis=0);J[name+'__'+scheme]=J.GSM.map(v)
  coverage.append(dict(scheme=scheme,outcome=name,n_annotated_target_probes=len(probes),n_processed_probes=len(probes&set(B.index)),n_retained_probes=len(avail),retained_probe_ids=';'.join(sorted(avail))))
  for _,row in J.iterrows():scores.append(dict(scheme=scheme,outcome=name,GSM=row.GSM,MN=row['tissue id'],region=row.region,score=row[name+'__'+scheme],batch=row.batch,WHO_grade=row['WHO.Grade']))
J.to_csv(O/'GSE91376_sample_scores.csv',index=False);pd.DataFrame(coverage).to_csv(O/'GSE91376_probe_coverage.csv',index=False);pd.DataFrame(scores).to_csv(O/'GSE91376_scores_long.csv',index=False)
base=J[J.clinical_joined&J.region.ne('excluded')].copy();base['region']=pd.Categorical(base.region,categories=['posterior_fossa','forebrain']);base['WHO']=base['WHO.Grade'].astype(str);base['batch']=base.batch.astype(str)
assert len(base)==43 and (base.region=='forebrain').sum()==37
tests=[];desc=[]
for scheme in ['source_processed','source_plus_static']:
 for subset,b in [('all_site_linked',base),('reported_NF2_22q_only',base[base.NF2_22q_reported.eq(1)].copy())]:
  for outcome in probe_sets:
   col=outcome+'__'+scheme;b=b.copy();b['Y']=b[col]
   x=b[b.region.eq('forebrain')].Y;y=b[b.region.eq('posterior_fossa')].Y
   ds=dict(scheme=scheme,subset=subset,outcome=outcome,n_forebrain=len(x),n_posterior=len(y),mean_forebrain=x.mean(),mean_posterior=y.mean(),difference=x.mean()-y.mean())
   if min(len(x),len(y))>=2:
    vx=x.var(ddof=1)/len(x);vy=y.var(ddof=1)/len(y);se=np.sqrt(vx+vy);df=(vx+vy)**2/(vx**2/(len(x)-1)+vy**2/(len(y)-1));delta=stats.t.ppf(.975,df)*se;ds.update(CI95_low=ds['difference']-delta,CI95_high=ds['difference']+delta,Welch_p=stats.ttest_ind(x,y,equal_var=False).pvalue,MW_p=stats.mannwhitneyu(x,y,alternative='two-sided').pvalue)
   desc.append(ds)
   cov=['C(region)']
   if b.NF2_22q_reported.nunique()>1:cov.append('NF2_22q_reported')
   if b.WHO.nunique()>1:cov.append('C(WHO)')
   if b.batch.nunique()>1:cov.append('C(batch)')
   formula='Y ~ '+' + '.join(cov);fit=smf.ols(formula,b).fit();rank=np.linalg.matrix_rank(fit.model.exog);maxlev=float(fit.get_influence().hat_matrix_diag.max());valid=rank==fit.model.exog.shape[1] and maxlev<1-1e-8 and fit.df_resid>0 and min(len(x),len(y))>=2
   row=dict(scheme=scheme,subset=subset,outcome=outcome,n=len(b),n_forebrain=len(x),n_posterior=len(y),formula=formula,n_parameters=fit.model.exog.shape[1],rank=int(rank),residual_df=fit.df_resid,max_leverage=maxlev,estimable_HC3=valid)
   if valid:
    hc=fit.get_robustcov_results(cov_type='HC3',use_t=True);ix=fit.model.exog_names.index('C(region)[T.forebrain]');ci=hc.conf_int()[ix];row.update(beta=hc.params[ix],CI95_low=ci[0],CI95_high=ci[1],p_HC3=hc.pvalues[ix])
   else:row['reason']='singular_or_unit_leverage_or_insufficient_site_group'
   tests.append(row)
T=pd.DataFrame(tests);T['BH3_q']=np.nan
for key,g in T.groupby(['scheme','subset']):
 good=g[g.estimable_HC3];p=good.p_HC3.to_numpy();ix=np.argsort(p);q=np.minimum.accumulate((p[ix]*3/np.arange(1,len(p)+1))[::-1])[::-1];back=np.empty_like(q);back[ix]=np.minimum(q,1);T.loc[good.index,'BH3_q']=back
T.to_csv(O/'GSE91376_site_models_HC3_BH3.csv',index=False);pd.DataFrame(desc).to_csv(O/'GSE91376_descriptive_site_contrasts.csv',index=False)
P=T[T.scheme.eq('source_plus_static')&T.subset.eq('all_site_linked')];P.to_csv(O/'GSE91376_primary_three_outcomes.csv',index=False)
rna=set(pd.read_csv(O/'GSE84263_canonical_sample_scores.csv').query('clinical_joined')['Sample ID']);dn=set(J[J.clinical_joined]['Sample ID'])
summary={'completed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'parent_accession':'GSE91376','methylation_subseries':'GSE91375','public_processed_matrix':{'URL':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE91nnn/GSE91375/matrix/GSE91375_series_matrix.txt.gz','downloaded_bytes':matrix.stat().st_size,'sha256':hashlib.sha256(matrix.read_bytes()).hexdigest(),'gzip_CRC':'full streamed read completed','processed_CpGs':count,'samples':len(J),'global_beta_min':min(mins),'global_beta_max':max(maxs),'missing_values':na},'author_pipeline':'ChAMP preprocessing, source SNP/sex-chromosome/poor-detection filtering, BMIQ and ComBat; depositednormalizedbatchcorrectedbeta, notrawNoob','units':'57uniqueMN tumor records,3controls not imputed tumor; notanewindependentclinicalcohort','exact_MN_joined':int(J.clinical_joined.sum()),'paper57_vs_GEO57_agreement':set(pd.read_csv(O/'GSE91376_paper57_MN_clinical_join.csv').sampleID)==dn,'MN_overlap_with_RNA96':len(dn&rna),'MN_DNAm_not_in_RNA96':sorted(dn-rna),'all57_grade_counts':J[J.clinical_joined]['WHO.Grade'].value_counts().to_dict(),'primary_site_grade_counts':base.groupby(['region','WHO'],observed=True).size().rename('n').reset_index().to_dict('records'),'primary_site_NF2_counts':base.groupby(['region','NF2_22q_reported'],observed=True).size().rename('n').reset_index().to_dict('records'),'primary_site_batch_counts':base.groupby(['region','batch'],observed=True).size().rename('n').reset_index().to_dict('records'),'analysis_n':{'forebrain':37,'posterior_fossa':6,'excluded_tumors':14},'primary_score':'unique-probe equal mean beta, cached450Khg19targetannotation,autosomalCpG/CpG-or-SBESNP MAF>=.05/crossreactivityunionfilters','family':'ALX3All,ALX3TSS,HOX1-4All; BH3 per model-family; source-only sensitivityseparate','primary_results':P.to_dict('records'),'coverage':coverage,'limitations':['SameHarmanci/Clarkclinicalsource and exactMNoverlap:orthogonalassaycorroboration, notthirdindependentcohort.','Processedmatrixsourcepipeline differsfromnewrawNoobpipeline; rawQC notreproduced.','No percell/tumorpurity inference.','Broadoperationalanatomy, no posthocclivalsubdivision.','Unknownpatientlinkageacrossstudies; no mutationmissingnessimputedwildtype.']}
def clean(x):
 if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
 if isinstance(x,list):return [clean(v) for v in x]
 if isinstance(x,np.generic):return x.item()
 if isinstance(x,float) and not np.isfinite(x):return None
 return x
summary['target_beta_missing_values']=int(B.isna().sum().sum())
summary['primary_sample_score_missing_values']=int(base.filter(regex='__').isna().sum().sum())
treatment_counts=[]
for pop,b in [('all57_MN_tumors',J[J.clinical_joined]),('strict43_site_analysis',base)]:
 for field in ['Primary','Radiated','isMultipleMeningioma']:
  for value,n in b[field].fillna('MISSING').value_counts().items():treatment_counts.append(dict(population=pop,field=field,value=str(value),n=int(n)))
pd.DataFrame(treatment_counts).to_csv(O/'GSE91376_primary_radiation_descriptive_counts.csv',index=False)
summary['primary_radiation_metadata_counts']=treatment_counts
summary['source_GSM_treatment_protocol']='All samples are untreated, primary specimens from brain tumor patients.'
summary['recorded_batch_levels']='1,2,3 all included; source processed beta alreadyComBatcorrected, with fixed batch also included inourmodels'
summary['raw_supplement_note']='Neither GSE91375_Methylation.raw.txt.gz nor GSE91375_RAW.tar downloaded; RAW label is nottreatedas evidence ofIDATcontent.'
summary['source_reuse_caveat']='25of57exactMNIDs overlap96site-linkedRNA tumors; sameHarmanci/Clarkclinicalsource, notthirdindependentclinicalcohort.'
(O/'GSE91375_summary.json').write_text(json.dumps(clean(summary),indent=2,allow_nan=False),encoding='utf-8')
print(P.to_string(index=False));print('SUMMARY_COMPLETE',len(dn&rna),'overlapRNA96',flush=True)
