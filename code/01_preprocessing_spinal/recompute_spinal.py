"""Independent frozen-v2 spinal audit. Read sources, write only the new audit tree."""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
from pathlib import Path
import csv,gzip,re,json,hashlib
import numpy as np,pandas as pd
from scipy import stats
from patsy import dmatrix
ROOT=Path(__file__).resolve().parents[3]
OUT=ROOT/'results/manuscript_audit_20261120_v2/spinal';OUT.mkdir(parents=True,exist_ok=True)
M=ROOT/'results/revision_20261117/methylation';D=ROOT/'data/revision_20261117/methylation';R19=ROOT/'results/revision_20261119'
HOX=[f'HOXA{i}'for i in [1,2,3,4,5,6,7,9,10,11,13]]+[f'HOXB{i}'for i in [1,2,3,4,5,6,7,8,9,13]]+[f'HOXC{i}'for i in [4,5,6,8,9,10,11,12,13]]+[f'HOXD{i}'for i in [1,3,4,8,9,10,11,12,13]]
TSS={'TSS200','TSS1500',"5'UTR",'1stExon'}
THOR=[g for g in HOX if 5<=int(g[4:])<=8]
def bh(p):
 p=np.asarray(p,float);p=np.where(np.isfinite(p),p,1);ix=np.argsort(p);z=np.minimum.accumulate((p[ix]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1].clip(0,1);out=np.empty(len(p));out[ix]=z;return out
def read_meta():
 rows=[]
 for gpl,plat in [('GPL13534','HM450K'),('GPL21145','EPIC')]:
  h=[]
  with gzip.open(ROOT/'data'/f'GSE212449-{gpl}_series_matrix.txt.gz','rt',encoding='utf8')as f:
   for line in f:
    if line.startswith('!series_matrix_table_begin'):break
    if line.startswith('!Sample_'):
     key,_,v=line.rstrip('\n\r').partition('\t');h.append((key,next(csv.reader([v],delimiter='\t'))))
  c={k:v for k,v in h if k!='!Sample_characteristics_ch1'}
  for i,gsm in enumerate(c['!Sample_geo_accession']):
   r={'GSM':gsm,'Sample_Title':c['!Sample_title'][i].strip(),'Array_Platform':plat,'GEO_GPL':gpl}
   for k,v in h:
    if k=='!Sample_characteristics_ch1':
     field,sep,value=v[i].partition(':');r[field.strip().lower()]=value.strip()if sep else v[i]
   rows.append(r)
 s=pd.DataFrame(rows);s['vertebra']=pd.to_numeric(s['localization(#vertebrae_from_skull_base)'],errors='coerce');s['age']=pd.to_numeric(s.age,errors='coerce');s['who_grade']=pd.to_numeric(s.who_grade,errors='coerce');s['nf2_yes']=s.nf2_mut.eq('yes');s['altered']=s.nf2_yes|s['22q_loss'].eq('yes');s['Grade_High']=s.who_grade.gt(1).astype(int);s['Plat_EPIC']=s.Array_Platform.eq('EPIC').astype(int);s['Sex_M']=s.sex.eq('m').astype(int)
 return s
S=read_meta();S.to_csv(OUT/'fresh_GEO65_metadata.csv',index=False)
qc=pd.read_csv(M/'GSE212449_all_sample_QC.csv');S=S.merge(qc[['GSM','sample_fail']],on='GSM',validate='1:1')
# SNP verification of this one excluded recurrence is performed separately from raw channels.
P=S[~S.sample_fail&S.altered&S.vertebra.notna()&~S.Sample_Title.eq('SMH06rec')].copy()
assert len(P)==42 and P.nf2_yes.sum()==23
P.to_csv(OUT/'fresh_primary42_metadata.csv',index=False)
ann=[]
with gzip.open(ROOT/'data/GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz','rt',encoding='utf8')as f:
 for line in f:
  if line.startswith('IlmnID,'):names=next(csv.reader([line]));break
 for r in csv.DictReader(f,fieldnames=names):
  if r['IlmnID']=='[Controls]':break
  genes=(r.get('UCSC_RefGene_Name')or'').split(';');groups=(r.get('UCSC_RefGene_Group')or'').split(';')
  for g in set(genes)&(set(HOX)|{'ALX3'}):
   regs={groups[i]for i,z in enumerate(genes)if z==g and i<len(groups)}
   ann.append(dict(Probe_ID=r['IlmnID'],Gene=g,regions=';'.join(sorted(regs)),chr='chr'+r['CHR'],pos=r['MAPINFO'],Island=r.get('Relation_to_UCSC_CpG_Island')or'OpenSea'))
A=pd.DataFrame(ann);A.to_csv(OUT/'fresh_aligned_HOX_ALX3_annotation.csv',index=False);A['rset']=A.regions.map(lambda x:set(x.split(';')))
b450=pd.read_csv(M/'GSE212449_HM450K_target_noob_beta.csv.gz',index_col=0);bepic=pd.read_csv(M/'GSE212449_EPIC_target_noob_beta.csv.gz',index_col=0)
q450=pd.read_csv(M/'GSE212449_HM450K_all_probe_QC.csv.gz');qepic=pd.read_csv(M/'GSE212449_EPIC_all_probe_QC.csv.gz');snp=pd.read_csv(M/'minfi_450K_hg19_SNP_annotation.csv').set_index('Probe_ID');cross=set(pd.read_csv(D/'Chen2013_crossreactive450K.csv').iloc[:,0])|set(pd.read_csv(D/'Pidsley2016_crossreactiveEPIC.csv').iloc[:,0])
available=set(b450.index)&set(bepic.index)&set(q450.loc[q450.pass95,'Probe_ID'])&set(qepic.loc[qepic.pass95,'Probe_ID'])
keep=[p for p in available if p.startswith('cg')and p not in cross and p in snp.index and snp.loc[p,'chr']not in ['chrX','chrY']and not(snp.loc[p,'CpG_maf']>=.05 or snp.loc[p,'SBE_maf']>=.05)]
B=pd.concat([b450.loc[keep],bepic.loc[keep]],axis=1)
pd.DataFrame({'Probe_ID':sorted(B.index)}).to_csv(OUT/'fresh_filtered_target_probe_ids.csv',index=False)
def ids(genes,ctx):
 a=A[A.Gene.isin(genes)&A.Probe_ID.isin(B.index)]
 if ctx=='nonTSS':a=a[~a.rset.map(lambda x:bool(x&TSS))]
 if ctx=='TSS':a=a[a.rset.map(lambda x:bool(x&TSS))]
 if ctx=='Body':a=a[a.rset.map(lambda x:'Body'in x)]
 if ctx in ['Island','OpenSea']:a=a[a.Island.eq(ctx)]
 if ctx in ['Shore','Shelf']:a=a[a.Island.str.endswith(ctx)]
 return sorted(a.Probe_ID.unique())
def score(genes,ctx='All',method='meanBeta'):
 ix=ids(genes,ctx);v=B.loc[ix,P.GSM].to_numpy()
 if method=='meanM':v=np.log2(np.clip(v,1e-4,1-1e-4)/(1-np.clip(v,1e-4,1-1e-4)))
 return v.mean(axis=0),ix
def calc(X,y,j=1):
 X=np.asarray(X,float);y=np.asarray(y,float);pinv=np.linalg.pinv(X);coef=pinv@y;res=y-X@coef;h=(X*pinv.T).sum(axis=1);rank=np.linalg.matrix_rank(X);df=len(y)-rank;se=np.sqrt(np.sum((pinv[j]*res/(1-h))**2));t=coef[j]/se;q=stats.t.ppf(.975,df);rss=float(res@res);tss=float(((y-y.mean())**2).sum())
 return dict(n=len(y),rank=int(rank),parameters=X.shape[1],df=int(df),beta=float(coef[j]),se_HC3=float(se),p_t=float(2*stats.t.sf(abs(t),df)),p_normal=float(2*stats.norm.sf(abs(t))),ci_low=float(coef[j]-q*se),ci_high=float(coef[j]+q*se),max_leverage=float(h.max()),condition_number=float(np.linalg.cond(X)),rss=rss,adj_R2=float(1-rss/tss*(len(y)-1)/df),AIC=float(len(y)*(np.log(2*np.pi)+1+np.log(rss/len(y)))+2*rank),BIC=float(len(y)*(np.log(2*np.pi)+1+np.log(rss/len(y)))+np.log(len(y))*rank)),(pinv,coef,res,h)
def Xcols(d,cols):return np.column_stack([np.ones(len(d))]+[d[c].astype(float).to_numpy()for c in cols])
base=['vertebra','Grade_High','Plat_EPIC','age','Sex_M'];cv=pd.read_csv(R19/'idat_genomics/Spinal65_rawIDAT_CNV_and_purity.csv');P=P.merge(cv.drop(columns=['Sample_Title','Array_Platform']),on='GSM',validate='1:1')
for name in ['psammomatous','transitional','meningothelial']:P['is_'+name]=P.histology.fillna('').str.lower().str.contains('meningothel' if name=='meningothelial' else name).astype(int)
P['is_ben1']=P['meth.subclass(heidelbergclassifier)'].eq('ben-1').astype(int);P['HOX_CNV_mean']=P[['CNV_HOXA_7p15','CNV_HOXB_17q21','CNV_HOXC_12q13','CNV_HOXD_2q31']].mean(axis=1)
y,main_ids=score(THOR,'nonTSS');P['score94']=y;P['meanCpGM'],_=score(THOR,'nonTSS','meanM');P['logitMeanBeta']=np.log2(y/(1-y));assert len(main_ids)==94
pd.DataFrame({'Probe_ID':main_ids}).to_csv(OUT/'fresh94_probe_ids.csv',index=False)
old42=pd.read_csv(R19/'spinal_deep/Spinal42_merged_analysis_table.csv').set_index('GSM');metadata_check=[]
for k in ['vertebra','Grade_High','Plat_EPIC','age','Sex_M']:
 metadata_check.append(dict(field=k,max_abs_error=float(np.max(abs(P[k].to_numpy()-old42.loc[P.GSM,k].to_numpy())))))
metadata_check.append(dict(field='score94',max_abs_error=float(np.max(abs(y-old42.loc[P.GSM,'HOX5_8_nonTSS'].to_numpy())))))
pd.DataFrame(metadata_check).to_csv(OUT/'primary42_new_metadata_scores_vs_v2.csv',index=False)
cluster_rows=[];context_values={}
cluster_specs={'HOXA5_9':['HOXA5','HOXA6','HOXA7','HOXA9'],'HOXB6_8':['HOXB6','HOXB7','HOXB8'],'HOXC5_9':['HOXC5','HOXC6','HOXC8','HOXC9'],'HOXD1_10':['HOXD1','HOXD3','HOXD4','HOXD8','HOXD9','HOXD10'],'HOXD8':['HOXD8'],'HOXA9':['HOXA9'],'HOXC9':['HOXC9'],'HOX9_13':[g for g in HOX if int(g[4:])>=9],'ALX3':['ALX3']}
for name,genes in cluster_specs.items():
 context='All'if name=='ALX3'else'nonTSS';yy,ii=score(genes,context);e,aux=calc(Xcols(P,base),yy);cluster_rows.append(dict(family=name,context=context,n_probes=len(ii),n_genes=len(genes),**e,rho=float(stats.spearmanr(P.vertebra,yy).statistic),p_spearman=float(stats.spearmanr(P.vertebra,yy).pvalue)))
for name,genes in [('HOX5_8',THOR),('HOXD1_10',cluster_specs['HOXD1_10'])]:
 for context in ['Island','Shore','Shelf','OpenSea']:
  yy,ii=score(genes,context);context_values[name,context]=yy;e,aux=calc(Xcols(P,base),yy);cluster_rows.append(dict(family=name,context=context,n_probes=len(ii),n_genes=len(genes),**e,rho=float(stats.spearmanr(P.vertebra,yy).statistic),p_spearman=float(stats.spearmanr(P.vertebra,yy).pvalue)))
pd.DataFrame(cluster_rows).to_csv(OUT/'independent_cluster_and_island_context_models.csv',index=False)
pair_rows=[]
import itertools
for name in ['HOX5_8','HOXD1_10']:
 for a,b in itertools.combinations(['Island','Shore','Shelf','OpenSea'],2):
  e,aux=calc(Xcols(P,base),context_values[name,b]-context_values[name,a]);pair_rows.append(dict(family=name,contrast=b+' minus '+a,**e))
pd.DataFrame(pair_rows).to_csv(OUT/'paired_island_context_slope_differences.csv',index=False)
# Denominators of CNV verification and recurrence.
allcv=S.merge(cv.drop(columns=['Sample_Title','Array_Platform']),on='GSM',validate='1:1');auc_rows=[]
for label,d in [('all65',allcv),('all64_QCpass_specimens',allcv[~allcv.sample_fail]),('SNP63_QCpass_profiles',allcv[~allcv.sample_fail&~allcv.Sample_Title.eq('SMH06rec')]),('legacy62_title_dedup',allcv[~allcv.sample_fail&~allcv.Sample_Title.isin(['SMH05rec','SMH06rec'])])]:
 z=d[d['22q_loss'].isin(['yes','no'])];v=-z.CNV_22q.to_numpy();lab=z['22q_loss'].eq('yes').to_numpy();auc_rows.append(dict(denominator=label,n=len(z),positive=int(lab.sum()),negative=int((~lab).sum()),AUC=float(stats.mannwhitneyu(v[lab],v[~lab],alternative='two-sided').statistic/(lab.sum()*(~lab).sum()))))
pd.DataFrame(auc_rows).to_csv(OUT/'CNV22q_AUC_denominator_audit.csv',index=False)
rec=P.recurrence.map({'yes':1,'no':0});r=P[rec.notna()];flag=rec[rec.notna()].eq(1).to_numpy();rr=[]
for name in ['vertebra','score94']:
 test=stats.mannwhitneyu(r.loc[flag,name],r.loc[~flag,name],alternative='two-sided');rr.append(dict(variable=name,n=len(r),events=int(flag.sum()),MW_p=float(test.pvalue)))
pd.DataFrame(rr).to_csv(OUT/'spinal_recurrence_recomputed.csv',index=False)
models=[]
for label,d in [('primary42',P),('actualNF2_23',P[P.nf2_yes]),('WHOI',P[P.who_grade.eq(1)]),('HM450K',P[P.Array_Platform.eq('HM450K')]),('EPIC',P[P.Array_Platform.eq('EPIC')]),('thoracic30',P[P.vertebra.between(7.5,19)]),('cervical9',P[P.vertebra.le(7)]),('midlower28',P[P.vertebra.ge(10)])]:
 cols=[c for c in base if c=='vertebra'or d[c].nunique()>1];est,aux=calc(Xcols(d,cols),d.score94)
 est.update(subset=label,covariates=';'.join(cols),rho=float(stats.spearmanr(d.vertebra,d.score94).statistic),p_spearman=float(stats.spearmanr(d.vertebra,d.score94).pvalue));models.append(est)
pd.DataFrame(models).to_csv(OUT/'independent_primary_and_stratum_HC3.csv',index=False)
specs=[('base',base,P),('histology3',base+['is_psammomatous','is_transitional','is_meningothelial'],P),('purity_global',base+['Meth_NonImmune_Purity','Global_Median_Beta'],P),('six_CNVs',base+['CNV_HOXA_7p15','CNV_HOXB_17q21','CNV_HOXC_12q13','CNV_HOXD_2q31','CNV_1p','CNV_22q'],P),('ben1_indicator',base+['is_ben1'],P),('claimedAll_reduced42',base+['is_psammomatous','Meth_NonImmune_Purity','Global_Median_Beta','HOX_CNV_mean','CNV_1p','is_ben1'],P),('claimedAll_NF2_actual3extra',base+['is_psammomatous','Meth_NonImmune_Purity','HOX_CNV_mean'],P[P.nf2_yes]),('literalAll_numeric42',base+['is_psammomatous','is_transitional','is_meningothelial','Meth_NonImmune_Purity','Global_Median_Beta','CNV_HOXA_7p15','CNV_HOXB_17q21','CNV_HOXC_12q13','CNV_HOXD_2q31','CNV_1p','CNV_22q','is_ben1'],P),('literalAll_numeric23',base+['is_psammomatous','is_transitional','is_meningothelial','Meth_NonImmune_Purity','Global_Median_Beta','CNV_HOXA_7p15','CNV_HOXB_17q21','CNV_HOXC_12q13','CNV_HOXD_2q31','CNV_1p','CNV_22q','is_ben1'],P[P.nf2_yes])]
extended=[]
for label,cols,d in specs:
 d=d.dropna(subset=cols+['score94']);est,aux=calc(Xcols(d,cols),d.score94);est.update(model=label,covariates=';'.join(cols));extended.append(est)
pd.DataFrame(extended).to_csv(OUT/'independent_extended_models_and_diagnostics.csv',index=False)
# All functional forms use explicitly constructed bases; both ordinary F and HC3 Wald tests are saved.
from scipy.linalg import null_space
function_rows=[]
for response in ['score94','logitMeanBeta','meanCpGM']:
 yy=P[response].to_numpy();x=P.vertebra.to_numpy();cov=Xcols(P,base[1:]);lin=np.column_stack([cov,x]);disc=np.column_stack([cov,(x>7)&(x<=19),x>19]);designs={'covariates':cov,'linear':lin,'discrete':disc,'linear_plus_discrete':np.column_stack([lin,(x>7)&(x<=19),x>19]),'hinge7p5':np.column_stack([lin,np.maximum(x-7.5,0)]),'hinge10':np.column_stack([lin,np.maximum(x-10,0)]),'bs3_actual_global_cubic':np.column_stack([cov,np.asarray(dmatrix('bs(x,df=3)-1',{'x':x}))]),'cr3_claimed_natural':np.column_stack([cov,np.asarray(dmatrix('cr(x,df=3)-1',{'x':x}))])}
 for name,X in designs.items():
  e,aux=calc(X,yy,j=X.shape[1]-1);red=disc if name=='linear_plus_discrete'else lin
  rr=np.linalg.matrix_rank(red);rf=np.linalg.matrix_rank(X);dr=rf-rr;resred=yy-red@np.linalg.pinv(red)@yy;RSSr=resred@resred;F=((RSSr-e['rss'])/dr)/(e['rss']/e['df'])if dr>0 else np.nan
  # Nonlinear basis projected orthogonally to the reduced linear column space gives a direct Wald test.
  if dr>0:
   z=X-red@np.linalg.pinv(red)@X;u,sv,vh=np.linalg.svd(z,full_matrices=False);Z=u[:,:dr];XX=np.column_stack([red,Z]);pp=np.linalg.pinv(XX);bb=pp@yy;res=yy-XX@bb;hh=(XX*pp.T).sum(axis=1);V=(pp*(res/(1-hh))**2)@pp.T;cc=bb[-dr:];wald=float(cc@np.linalg.pinv(V[-dr:,-dr:])@cc/dr);waldp=float(stats.f.sf(wald,dr,len(yy)-np.linalg.matrix_rank(XX)))
  else:wald=waldp=np.nan
  function_rows.append(dict(response=response,model=name,**e,nested_F=float(F),nested_F_p=float(stats.f.sf(F,dr,e['df']))if dr>0 else np.nan,added_df=int(dr),HC3_Wald_F=wald,HC3_Wald_p=waldp))
pd.DataFrame(function_rows).to_csv(OUT/'independent_functional_forms.csv',index=False)
# Directly fitted curves in Figure1 are unadjusted. Their R2/CI method is audited separately.
unadj=[]
for name,formula in [('linear','1+vertebra'),('bs3_actual','1+bs(vertebra,df=3)'),('cr3_natural','1+cr(vertebra,df=3)')]:
 X=np.asarray(dmatrix(formula,P));e,aux=calc(X,y,j=X.shape[1]-1);e['model']=name;unadj.append(e)
pd.DataFrame(unadj).to_csv(OUT/'Figure1a_actual_unadjusted_fit_statistics.csv',index=False)
# Hinge/spline choices are exploratory: show both examined knots, plus slope uncertainty.
hinge=[]
for knot in [7.5,10]:
 X=np.column_stack([Xcols(P,base),np.maximum(P.vertebra.to_numpy()-knot,0)]);e,(pin,coef,res,h)=calc(X,y);V=(pin*(res/(1-h))**2)@pin.T
 for label,c in [('rostral',np.array([0,1,0,0,0,0,0])),('caudal',np.array([0,1,0,0,0,0,1]))]:
  be=float(c@coef);se=float(np.sqrt(c@V@c));q=stats.t.ppf(.975,e['df']);hinge.append(dict(knot=knot,segment=label,beta=be,se_HC3=se,ci_low=be-q*se,ci_high=be+q*se,p_t=2*stats.t.sf(abs(be/se),e['df'])))
pd.DataFrame(hinge).to_csv(OUT/'hinge_segment_slopes_and_CIs.csv',index=False)
# Fresh 39-gene/context and patient-level within-cluster paralog regressions.
gene_rows=[];par_rows=[];gene_scores={}
for ctx in ['All','TSS','nonTSS','Body']:
 arr=np.vstack([score([g],ctx)[0]for g in HOX]);gene_scores[ctx]=arr
 for subset,d in [('NF2_22q42',P),('actualNF2_23',P[P.nf2_yes])]:
  ix=np.array([P.index[P.GSM.eq(g)][0]for g in d.GSM]);X=Xcols(d,base)
  grows=[]
  for j,g in enumerate(HOX):
   est,aux=calc(X,arr[j,ix]);grows.append(dict(context=ctx,subset=subset,Gene=g,n_probes=len(ids([g],ctx)),**est))
  qq=bh([g['p_t']for g in grows]);[g.update(q_BH39=float(q))for g,q in zip(grows,qq)];gene_rows.extend(grows)
  pn=np.array([int(g[4:])for g in HOX],float);cl=np.array([g[3]for g in HOX]);pc=pn.copy()
  for cluster in 'ABCD':pc[cl==cluster]-=pn[cl==cluster].mean()
  patient=(pc[:,None]*arr).sum(axis=0)/(pc@pc);est,(pin,coef,res,h)=calc(X,patient[ix]);X0=X[:,[0]+list(range(2,X.shape[1]))];p0=np.linalg.pinv(X0);f0=X0@p0@patient[ix];r0=patient[ix]-f0;h0=(X0*p0.T).sum(axis=1);rng=np.random.default_rng(20261117);obs=abs(est['beta']/est['se_HC3']);exceed=0
  for start in range(0,19999,1000):
   bs=min(1000,19999-start);Y=f0[:,None]+(r0/np.sqrt(1-h0))[:,None]*rng.choice([-1.,1.],size=(len(d),bs));C=pin@Y;E=Y-X@C;se=np.sqrt(np.sum(((pin[1]/(1-h))[:,None]*E)**2,axis=0));exceed+=int(np.sum(abs(C[1]/se)>=obs-1e-12))
  par_rows.append(dict(context=ctx,subset=subset,**est,wild_B=19999,wild_p=(exceed+1)/20000))
pd.DataFrame(gene_rows).to_csv(OUT/'independent_39HOX_models.csv',index=False);PP=pd.DataFrame(par_rows);PP['wild_BH8']=bh(PP.wild_p);PP['HC3_BH8']=bh(PP.p_t);PP.to_csv(OUT/'independent_paralog_alternative_MC_stream.csv',index=False)
P.to_csv(OUT/'fresh42_full_audit_table.csv',index=False)
with open(OUT/'python_recomputation_summary.json','w',encoding='utf8')as f:json.dump(dict(primary_n=len(P),actualNF2_n=int(P.nf2_yes.sum()),n_HOX5_8_nonTSS_probes=len(main_ids),qc_target_n=len(B),fresh_metadata_max_abs_score_difference=max(g['max_abs_error']for g in metadata_check)),f,indent=2)
print('COMPLETE independent Python models:',len(gene_rows),'HOX +',len(PP),'paralog; output',OUT,flush=True)
