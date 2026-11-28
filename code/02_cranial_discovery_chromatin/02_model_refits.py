"""Independent current model refits with normal and residual-df t HC3 inference."""
from pathlib import Path
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import sys,json,warnings
import numpy as np,pandas as pd
from scipy import stats,signal
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from sklearn.mixture import GaussianMixture
sys.stdout.reconfigure(encoding='utf-8');warnings.filterwarnings('ignore')
ROOT=Path(__file__).resolve().parents[3];O=ROOT/'results/manuscript_audit_20261120_v2/bulk';b=pd.read_csv(O/'Baylor110_fresh_inputs.csv');u=b[~b['drop']&b.site.ne('Excluded')].copy();ap=u[u.site.isin(['Anterior','Posterior'])].copy();ap['is_ant']=ap.site.eq('Anterior').astype(int);nf=ap[ap.mut_NF2].copy();rows=[]
def fit(dd,y,terms,label,focus=None):
 dd=dd[[y]+list(dict.fromkeys(terms))].dropna().copy();X=sm.add_constant(dd[terms].astype(float),has_constant='add');f=sm.OLS(dd[y].astype(float),X).fit();z=f.get_robustcov_results(cov_type='HC3',use_t=False);t=f.get_robustcov_results(cov_type='HC3',use_t=True);h=f.get_influence().hat_matrix_diag
 for k in (focus or terms):
  j=list(X.columns).index(k);iz=z.conf_int()[j];it=t.conf_int()[j];rows.append(dict(model=label,outcome=y,term=k,n=len(dd),columns=X.shape[1],rank=int(np.linalg.matrix_rank(X)),df_residual=f.df_resid,max_leverage=float(max(h)),constant_predictors=';'.join(k for k in terms if dd[k].nunique()<2),beta=t.params[j],SE=t.bse[j],stat=t.tvalues[j],p_z=z.pvalues[j],p_t=t.pvalues[j],CI_z_low=iz[0],CI_z_high=iz[1],CI_t_low=it[0],CI_t_high=it[1]))
 return f
for y in ['RNA_ALX3','ALX3_All_Beta']:
 fit(nf,y,['is_ant'],'NF2mut_unadjusted',['is_ant']);fit(nf,y,['is_ant','Grade_High','Loss1p','Age_num','Sex_M','Platform_Illumina'],'NF2mut_adjusted',['is_ant']);fit(nf,y,['is_ant','Grade_High','CNV_ALX3_1p13','Meth_NonImmune_Purity','Age_num','Sex_M','Platform_Illumina'],'NF2mut_CNV_purity',['is_ant'])
 for lab,dd in [('NF2mut_WHOI',nf[nf.Grade_High.eq(0)]),('NF2mut_1pIntact',nf[nf.Loss1p.eq(0)]),('NF2q_1pIntact',ap[ap.NF2_22q.eq(1)&ap.Loss1p.eq(0)]),('NF2q_1pLoss',ap[ap.NF2_22q.eq(1)&ap.Loss1p.eq(1)])]:fit(dd,y,['is_ant'],lab,['is_ant'])
u['is_int']=u.site.eq('Interface').astype(int);u['is_other']=u.subsite.eq('Other_Posterior').astype(int);u['is_clival']=u.subsite.eq('Clival_FM').astype(int);u['DrvNon']=u.Driver.eq('NonNF2').astype(int);u['DrvUncl']=u.Driver.eq('Unclassified').astype(int);base=['is_int','is_other','is_clival','DrvNon','DrvUncl','Grade_High','Loss1p','Platform_Illumina']
fit(u,'RNA_ALX3',['ALX3_All_Beta']+base,'ALX3_coupling104',['ALX3_All_Beta'])
for label,extra in [('Clival_base',[]),('Clival_Endo',['Endo_Z']),('Clival_fourstroma',['Endo_Z','Mac_Z','Peri_Z','Dura_Z']),('Clival_Endo_purity',['Endo_Z','Meth_NonImmune_Purity'])]:fit(u,'HOX_Anterior_1_4_Z',base+extra,label,['is_clival']+(['Endo_Z'] if 'Endo_Z' in extra else []))
a=u[u.site.eq('Anterior')].copy();a['Eroded']=((a.ALX3_CPM<10)|(a.ALX3_All_Beta>.45)).astype(int);a['Hyper']=a.ALX3_All_Beta.gt(.45).astype(int);a['Interaction']=a.Loss1p*a.Hyper;an=a[a.NF2_22q.eq(1)].copy();a.to_csv(O/'Anterior58_fresh_inputs.csv',index=False)
for label,dd,y,terms in [('AnteriorNF2q_beta',an,'ALX3_All_Beta',['Loss1p','Grade_High','CellCycle_Z','Meth_NonImmune_Purity']),('AnteriorNF2q_RNA',an,'RNA_ALX3',['Loss1p','Grade_High','CellCycle_Z','Meth_NonImmune_Purity']),('AnteriorNF2q_RNA_CNV_beta',an,'RNA_ALX3',['CNV_ALX3_1p13','ALX3_All_Beta','Grade_High','CellCycle_Z'])]:fit(dd,y,terms,label)
for y in ['RNA_ALX3','ALX3_CPM']:fit(a,y,['Loss1p','Hyper','Interaction'],'Formal_twohit_interaction_'+y)
pd.DataFrame(rows).to_csv(O/'HC3_new_models_z_vs_t.csv',index=False)
gmm=[]
for y in ['RNA_ALX3','ALX3_All_Beta']:
 xx=a[[y]].values;g1=GaussianMixture(1,n_init=10,random_state=42).fit(xx);g2=GaussianMixture(2,n_init=10,random_state=42).fit(xx);grid=np.linspace(xx.min()-np.std(xx),xx.max()+np.std(xx),10000);pk=signal.find_peaks(np.exp(g2.score_samples(grid[:,None])))[0];gmm.append(dict(outcome=y,BIC1=g1.bic(xx),BIC2=g2.bic(xx),deltaBIC=g2.bic(xx)-g1.bic(xx),means=g2.means_.ravel().tolist(),variances=g2.covariances_.ravel().tolist(),weights=g2.weights_.ravel().tolist(),n_density_modes=len(pk),density_modes=grid[pk].tolist()))
(O/'GMM_parameters_actual_density_modes.json').write_text(json.dumps(gmm,indent=2),encoding='utf-8')
two=[]
for (lo,hy),q in a.groupby(['Loss1p','Hyper']):
 f=q[q.MonthsFU>0];two.append(dict(Loss1p=lo,Hyper=hy,n=len(q),medianCPM=q.ALX3_CPM.median(),meanLog=q.RNA_ALX3.mean(),gradeII=int(q.Grade_High.sum()),followup_n=len(f),events=int(f.Event_Rec.sum())))
pd.DataFrame(two).to_csv(O/'Twohit_2x2_fresh.csv',index=False)
cat=[]
for lab,dd in [('Anterior58',a),('StrictAnterior50',a[~a.Location_Clean.isin(['occipital','parietal'])]),('AnteriorFollowup56',a[a.MonthsFU>0])]:
 for feat in ['Grade_High','Loss1p','NF2_22q','MenGC','Event_Rec']:
  q=dd.copy()
  if feat=='MenGC':q=q[q.MenG.isin(['MenG A','MenG B','MenG C'])];q['MenGC']=q.MenG.eq('MenG C').astype(int)
  t=pd.crosstab(q.Eroded,q[feat]).reindex(index=[1,0],columns=[1,0],fill_value=0);od,p=stats.fisher_exact(t.values);cat.append(dict(cohort=lab,feature=feat,n=len(q),eroded_pos=int(t.iloc[0,0]),eroded_neg=int(t.iloc[0,1]),retained_pos=int(t.iloc[1,0]),retained_neg=int(t.iloc[1,1]),OR=od,p=p))
pd.DataFrame(cat).to_csv(O/'Erosion_Fisher_fresh.csv',index=False)
cox=[];fu=[]
for label,dd in [('AllCranial',u),('Anterior',a)]:
 fu.append(dict(cohort=label,n=len(dd),followup_positive=int(dd.MonthsFU.gt(0).sum()),events=int(dd.loc[dd.MonthsFU.gt(0),'Event_Rec'].sum()),followup_at_most1month=int(dd.MonthsFU.between(0,1,inclusive='right').sum()),median_FU=dd.loc[dd.MonthsFU.gt(0),'MonthsFU'].median(),unknown_resection=int(dd.STR_known.isna().sum()),unknown_case=';'.join(dd.loc[dd.STR_known.isna(),'Sample'])))
 dd=dd[dd.MonthsFU>0].copy()
 for name in ['RNA_ALX3','ALX3_All_Beta','HOX_Anterior_1_4_Z','HOX_Caudal_9_13_Z','Vinsland_Topic17_OuterDura_Z','Vinsland_Topic20_ArachnoidBarrier_Z','Vinsland_Topic30_InnerDura_Z']+(['Eroded'] if label=='Anterior' else []):
  dd['exposure']=dd[name] if name=='Eroded' else (dd[name]-dd[name].mean())/dd[name].std(ddof=1)
  for ties in ['breslow','efron']:
   for adj in [False,True]:
    xx=['exposure']+(['Grade_High','Loss1p','STR_published'] if adj else []);f=sm.PHReg(dd.MonthsFU,dd[xx].astype(float),status=dd.Event_Rec,ties=ties).fit();ci=f.conf_int()[0];cox.append(dict(cohort=label,feature=name,adjusted=adj,ties=ties,n=len(dd),events=int(dd.Event_Rec.sum()),n_parameters=len(xx),HR=np.exp(f.params[0]),CI_low=np.exp(ci[0]),CI_high=np.exp(ci[1]),p=f.pvalues[0],events_per_parameter=dd.Event_Rec.sum()/len(xx)))
 dd.to_csv(O/f'{label}_Cox_input_fresh.csv',index=False)
pd.DataFrame(cox).to_csv(O/'Cox_fresh_both_ties.csv',index=False);pd.DataFrame(fu).to_csv(O/'Survival_endpoint_missingness.csv',index=False)
# Joint UCSF exposed group versus measured NF2: fresh model fitting, original audited clinical flags.
v=pd.read_csv(ROOT/'results/reaudit_20261118/bulk_logic/UCSF185_fresh_scores_metadata.csv');v['IE_HM']=v.Group.ne('Merlin-intact').astype(int);v['grade_num']=v.WHO_Grade.str.extract('(\\d+)')[0].astype(int);v['sex_num']=pd.to_numeric(v.Sex);v['NF2_alt']=np.where(v.NF2_SSV.eq(1)|v.NF2_CNV.eq(1),1,np.where(v.NF2_SSV.eq(0)&v.NF2_CNV.eq(0),0,np.nan));ur=[]
for name in ['Vinsland_Topic17_OuterDura','Vinsland_Topic20_ArachnoidBarrier','Vinsland_Topic30_InnerDura','HOX_Caudal_9_13','HOX_Anterior_1_4','NC_Canonical']:
 for lab,dd,xx in [('Full185',v,['IE_HM','grade_num','Age','sex_num']),('Sub64_group',v.dropna(subset=['NF2_alt']),['IE_HM','grade_num','Age','sex_num']),('Sub64_NF2',v.dropna(subset=['NF2_alt']),['NF2_alt','grade_num','Age','sex_num']),('Joint64',v.dropna(subset=['NF2_alt']),['IE_HM','NF2_alt','grade_num','Age','sex_num'])]:
  X=sm.add_constant(dd[xx].astype(float));f=sm.OLS(dd[name+'_Z'],X).fit();ft=f.get_robustcov_results(cov_type='HC3',use_t=True);fz=f.get_robustcov_results(cov_type='HC3',use_t=False)
  for term in [x for x in xx if x in ['IE_HM','NF2_alt']]:
   j=list(X.columns).index(term);ci=ft.conf_int()[j];ur.append(dict(program=name,model=lab,term=term,n=len(dd),beta=ft.params[j],p_z=fz.pvalues[j],p_t=ft.pvalues[j],CI_t_low=ci[0],CI_t_high=ci[1],SE_OLS=f.bse[term],MDE_approx_actual_design=(stats.norm.ppf(.975)+stats.norm.ppf(.8))*f.bse[term]))
pd.DataFrame(ur).to_csv(O/'UCSF_joint_exposure_z_vs_t_fresh.csv',index=False)
print('DONE');print('GMM',gmm);print('INTERACTION',[r for r in rows if 'Formal_twohit' in r['model'] and r['term']=='Interaction'])
