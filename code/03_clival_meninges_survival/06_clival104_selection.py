"""Fresh posthoc clival partition audit with vectorized FWL/HC3 wild bootstrap.
The selected contrast is within posterior tumors (clival/FM vs otherposterior),
not the main clival/FM vs anterior coefficient. That estimand difference is explicit.
"""
from pathlib import Path
import os
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[k]='1'
import itertools,json,sys
import numpy as np,pandas as pd,patsy
from scipy import stats
import statsmodels.formula.api as smf
sys.stdout.reconfigure(encoding='utf-8');ROOT=Path(__file__).resolve().parents[3];O=ROOT/'results/manuscript_audit_20261120_v2/bulk';b=pd.read_csv(ROOT/'results/reaudit_20261118/bulk_logic/Baylor110_fresh_scores_metadata.csv');d=b[b.Embryo_Tier.isin(['Core_NC','Core_MES_Cranial','Interface_NC_MES']) & b.Sample.ne('17-34')].reset_index(drop=True);y=d.HOX_Anterior_1_4_Z.to_numpy();COV='C(Driver_Group)+C(WHO_Grade_Clean)+C(Ch1pLoss_Clean)+C(RNAseq_Platform)';Z=np.asarray(patsy.dmatrix('C(Embryo_Tier)+'+COV,d));Q=np.linalg.qr(Z,mode='reduced')[0];M=np.eye(len(d))-Q@Q.T;h0=(Q*Q).sum(1);ey=M@y;sites=sorted(d.loc[d.Embryo_Tier.eq('Core_MES_Cranial'),'Location_Clean'].unique());assert len(sites)==6
sets=[]
for n in range(6):
 for s in itertools.combinations([s for s in sites if s!='Clival'],n):
  chosen=('Clival',)+s
  if len(chosen)<6:sets.append(chosen)
assert len(sets)==31
X=np.column_stack([d.Location_Clean.isin(s).astype(float)for s in sets]);V=M@X;norm=(V*V).sum(0);AA=V/norm;coef=AA.T@y;res=ey[:,None]-V*coef;H=h0[:,None]+V*V/norm;valid=(1-H).min(0)>1e-8;se=np.sqrt(np.sum((AA[:,valid]*res[:,valid]/(1-H[:,valid]))**2,axis=0));tobs=np.full(31,np.nan);tobs[valid]=coef[valid]/se;nsel=X.sum(0).astype(int);minside=np.minimum(nsel,25-nsel);target=next(i for i,s in enumerate(sets)if set(s)=={'Clival','Foramen magnum'});df=len(d)-Z.shape[1]-1;ols_t=coef[target]/np.sqrt((res[:,target]**2).sum()/df*(AA[:,target]**2).sum())
# Check main effects and the distinct posterior contrast directly in statsmodels.
fit=smf.ols("HOX_Anterior_1_4_Z~C(Sub,Treatment('Core_NC'))+"+COV,d).fit(cov_type='HC3',use_t=True);pn=fit.params.index;tc=next(t for t in pn if t.endswith('[T.Clival_FM]'));to=next(t for t in pn if t.endswith('[T.Other_posterior]'));contrast=np.zeros(len(pn));contrast[list(pn).index(tc)]=1;contrast[list(pn).index(to)]=-1;test=fit.t_test(contrast);assert abs(coef[target]-float(test.effect[0]))<1e-10;assert abs(tobs[target]-float(np.asarray(test.tvalue).ravel()[0]))<1e-10
B=20000;rng=np.random.default_rng(20261116);mx=[];mx5=[];selected=[];flmax=[]
for start in range(0,B,500):
 nb=min(500,B-start);sign=rng.choice([-1.,1.],size=(len(d),nb));E=M@(ey[:,None]/np.sqrt(1-h0)[:,None]*sign);bet=AA[:,valid].T@E;er=E[:,None,:]-V[:,valid,None]*bet[None,:,:];ses=np.sqrt(np.sum((AA[:,valid,None]*er/(1-H[:,valid,None]))**2,axis=0));ts=np.abs(bet/ses);mx.extend(ts.max(0));mx5.extend(ts[minside[valid]>=5].max(0));selected.extend(ts[np.flatnonzero(np.flatnonzero(valid)==target)[0]])
 EP=M@np.column_stack([rng.permutation(ey)for _ in range(nb)]);bb=AA.T@EP;er=EP[:,None,:]-V[:,:,None]*bb[None,:,:];ses=np.sqrt(np.sum(er*er,axis=0)/df*np.sum(AA*AA,axis=0)[:,None]);flmax.extend(np.abs(bb/ses).max(0))
rows=[]
for i,s in enumerate(sets):rows.append(dict(selected=' | '.join(s),n_selected=int(nsel[i]),n_complement=25-int(nsel[i]),beta=coef[i],HC3_t=tobs[i],HC3_estimable=bool(valid[i]),minimum_one_minus_leverage=float((1-H[:,i]).min()),wild_maxT_p=(1+int(np.sum(np.array(mx)>=abs(tobs[i]))))/(B+1)if valid[i]else np.nan,contrast='Selectedposterior subset minus otherposterior; base includes original3sitegroups plus driver,grade,1p,RNAplatform.'))
pd.DataFrame(rows).to_csv(O/'clival104_fresh31_partition_scan.csv',index=False);summary=dict(selected='Clival | Foramen magnum',n_selected=11,n_complement=14,posterior_contrast_beta=float(coef[target]),posterior_HC3_t=float(tobs[target]),main_clival_minus_anterior_beta=float(fit.params[tc]),otherposterior_minus_anterior_beta=float(fit.params[to]),main_clival_minus_anterior_HC3_p=float(fit.pvalues[tc]),posterior_unadjusted_wild_p=(1+int(np.sum(np.array(selected)>=abs(tobs[target]))))/(B+1),posterior_wild_maxT29_p=(1+int(np.sum(np.array(mx)>=abs(tobs[target]))))/(B+1),posterior_wild_maxT19_min5_p=(1+int(np.sum(np.array(mx5)>=abs(tobs[target]))))/(B+1),posterior_FL_maxT31_p=(1+int(np.sum(np.array(flmax)>=abs(ols_t))))/(B+1),n_partitions=31,n_HC3_estimable=int(valid.sum()),n_min5=int((minside>=5).sum()),n_bootstrap=B,seed=20261116,important_interpretation='The maxT pvalues test a search over within-posterior binarysplits for a fixedHOX1–4 endpoint. They are not an adjusted pvalue for the clival-versus-anterior coefficient and do not correct the entire17program/location-analysis search. Rademacherwild and homoskedasticFL have different assumptions.')
old=json.loads((ROOT/'results/audit_20261116/sublocation_selection_adjusted.json').read_text());summary['release_maxT29_p']=old['wild_maxT_p_estimable_partitions'];summary['absolute_maxT_p_difference']=abs(summary['posterior_wild_maxT29_p']-summary['release_maxT29_p']);(O/'clival104_fresh_selection_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8');np.savez_compressed(O/'clival104_fresh_maxT_nulls.npz',wild_maxT29=mx,wild_maxT19=mx5,FLmaxT31=flmax);print(json.dumps(summary,indent=2))
