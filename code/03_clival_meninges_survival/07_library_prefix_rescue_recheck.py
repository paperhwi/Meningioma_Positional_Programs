from pathlib import Path
import itertools,json
import numpy as np,pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
R=Path(__file__).resolve().parents[3];O=R/'results/manuscript_audit_20261120_v2/cell_external';D=R/'results/revision_20261117/rescue'
a=pd.read_csv(D/'program_scores_per_library.csv');a=a[(a.scheme=='primary99')&(a.score_type=='mean_log2CPM1')]
w=a.pivot(index='GSM',columns='program',values='score');meta=a[['GSM','condition','title_prefix']].drop_duplicates().set_index('GSM').loc[w.index]
t=pd.read_csv(D/'target_gene_expression_per_library.csv');t=t[t.scheme=='primary99']
for g in ['NF2','TFAP2B']:w[g]=np.log2(t[t.gene.eq(g)].set_index('GSM').CPM.reindex(w.index)+1)
flag=meta.condition.eq('WTrescue').astype(int).to_numpy()
if flag.sum()!=7:flag=meta.condition.ne('deficient').astype(int).to_numpy()
prefix=meta.title_prefix.to_numpy();X=np.c_[np.ones(len(flag)),flag,prefix==287]
parts=[np.flatnonzero(prefix==v) for v in np.unique(prefix)];allocs=[list(itertools.combinations(ix,int(flag[ix].sum()))) for ix in parts]
patterns=[]
for choices in itertools.product(*allocs):
 z=np.zeros(len(flag));z[np.concatenate(choices).astype(int)]=1
 for ix in parts:z[ix]-=z[ix].mean()
 patterns.append(z)
patterns=np.array(patterns);assert len(patterns)==350
rows=[]
for g in w:
 y=w[g].to_numpy();fit=sm.OLS(y,X).fit();ci=fit.conf_int()[1];yr=y.copy()
 for ix in parts:yr[ix]-=yr[ix].mean()
 estimates=(patterns@yr)/(patterns*patterns).sum(axis=1)
 p=np.mean(abs(estimates)>=abs(fit.params[1])-1e-12)
 rows.append(dict(outcome=g,n_libraries=len(flag),n_rescue=int(flag.sum()),n_control=int(len(flag)-flag.sum()),prefix_adjusted_beta=fit.params[1],CI_low=ci[0],CI_high=ci[1],OLS_P=fit.pvalues[1],stratified_allocations=350,stratified_exact_P=p))
df=pd.DataFrame(rows);primary=['HOX_Anterior_1_4','HOX_Thoracic_5_8','HOX_Caudal_9_13','NC_Canonical','Vinsland_Topic17_OuterDura','Vinsland_Topic20_ArachnoidBarrier','Vinsland_Topic30_InnerDura','ALX3','TFAP2A'];m=df.outcome.isin(primary);assert m.sum()==9
df.loc[m,'primary9_exact_BH_q']=multipletests(df.loc[m,'stratified_exact_P'],method='fdr_bh')[1]
df.to_csv(O/'GSE224347_independent_prefix350_and_primary9_BH.csv',index=False)
meta.to_csv(O/'GSE224347_prefix_condition_mapping.csv')
old=pd.read_csv(R/'results/revision_20261119/yale_ucsf_rescue_magill/GSE224347_BatchAdjusted_and_MDE.csv');j=df.merge(old,left_on='outcome',right_on='Outcome');j['beta_error']=j.prefix_adjusted_beta-j.BatchAdj_Diff;j['exact_P_error']=j.stratified_exact_P-j.StratExact350_P;j.to_csv(O/'GSE224347_prefix350_vs_current_source.csv',index=False)
summary={'n_libraries':len(flag),'n_rescue':int(flag.sum()),'prefix_x_condition':pd.crosstab(meta.title_prefix,meta.condition).to_dict(),'exact_allocations':len(patterns),'max_beta_error':float(j.beta_error.abs().max()),'max_exact_P_error':float(j.exact_P_error.abs().max()),'primary9_family':primary,'minimum_primary9_BH':float(df.primary9_exact_BH_q.min()),'interpretation':'prefix 241/287 are observable identifiers; designation as technical batch requires source documentation; Dox and NF2 restoration remain inseparable'}
(O/'GSE224347_prefix350_summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
