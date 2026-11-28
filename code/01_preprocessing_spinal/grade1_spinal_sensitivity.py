"""Exploratory audit sensitivity for the explicit driver/WHO-grade question."""
import sys
from pathlib import Path
import pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests
sys.stdout.reconfigure(encoding='utf-8')
ROOT=Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
OUT=ROOT/'results/manuscript_audit_20261120_v2/spinal'
d=pd.read_csv(OUT/'fresh42_full_audit_table.csv')
assert set(d.who_grade.unique())=={1,2}
ans=[]
for name,sub in [('NF2_or22q_WHOI',d[d.who_grade.eq(1)]),('NF2_sequence_mut_WHOI',d[d.who_grade.eq(1)&d.nf2_yes.eq(True)])]:
 cov=['vertebra','Plat_EPIC','age','Sex_M']
 cov=[c for c in cov if sub[c].nunique()>1]
 X=sm.add_constant(sub[cov].astype(float));m=sm.OLS(sub.score94,X).fit(cov_type='HC3',use_t=True)
 ci=m.conf_int().loc['vertebra'];rho,p=stats.spearmanr(sub.vertebra,sub.score94)
 ans.append(dict(subset=name,n=len(sub),grade='WHO I',score='raw-Noob94 gene-aligned nonTSS mean beta',covariates=';'.join(cov),df_resid=m.df_resid,slope=m.params.vertebra,HC3_SE=m.bse.vertebra,CI95_low=ci.iloc[0],CI95_high=ci.iloc[1],HC3_t_P=m.pvalues.vertebra,rho=rho,Spearman_P=p,max_leverage=m.get_influence().hat_matrix_diag.max(),interpretation='exploratory audit sensitivity; not prespecified original primary'))
o=pd.DataFrame(ans);o['exploratory_BH2_q']=multipletests(o.HC3_t_P,method='fdr_bh')[1]
o.to_csv(OUT/'GRADE_I_spinal_HC3_audit_sensitivity.csv',index=False)
print(o.to_string(index=False))
