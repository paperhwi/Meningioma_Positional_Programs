"""Fresh low-load ICC estimates; RNA original expression and source RNG replay."""
from pathlib import Path
from collections import Counter
import gzip,re,json,warnings,hashlib
import numpy as np,pandas as pd,xlrd
import statsmodels.formula.api as smf
R=Path(__file__).resolve().parents[3];O=R/'results/manuscript_audit_20261120_v2/cell_external';D=R/'data'
sets={'HOX1_4':['HOXA1','HOXA2','HOXA3','HOXA4','HOXB1','HOXB2','HOXB3','HOXB4','HOXC4','HOXD1','HOXD3','HOXD4'],'Canonical_NC':['FOXC1','FOXC2','FOXD3','SOX9','SOX10','TWIST1','TWIST2','ALX1','ALX3','ALX4','MSX1','MSX2','PRRX1','PRRX2','ETS1','TFAP2A','TFAP2B','PAX3','DLX2','DLX5','SIX1','SIX2','EYA1','EYA2','EYA4','CRABP1','NGFR','SNAI1','SNAI2'],'Dura_ECM':['COL1A1','COL1A2','COL3A1','DCN','LUM','POSTN','PDGFRA','FBLN1','CLEC3B','DPEP1'],'Macrophage_Pure':['CD68','CD163','CSF1R','AIF1','C1QA','C1QB','C1QC','TYROBP','PTPRC','ITGAM'],'Tcell_CD3':['CD3D','CD3E']}
sets['Macrophage_Immune_12g']=sets['Macrophage_Pure']+sets['Tcell_CD3']
with gzip.open(D/'GSE151921_NormalizedCounts_DESeq_ForGEO.xls.gz','rb') as f:wb=xlrd.open_workbook(file_contents=f.read())
sh=wb.sheet_by_index(0);columns=[str(sh.cell_value(0,c)).strip() for c in range(1,sh.ncols)];wanted=set().union(*map(set,sets.values()))|{'ALX3'};rows={}
for i in range(1,sh.nrows):
 g=str(sh.cell_value(i,0)).strip()
 if g in wanted:
  assert g not in rows
  rows[g]=[float(sh.cell_value(i,c)) if sh.cell_value(i,c)!='' else 0 for c in range(1,sh.ncols)]
expr=pd.DataFrame.from_dict(rows,orient='index',columns=columns)
# Read public GSM title/source pairing and independently identify extra-cranial biopsy.
with gzip.open(D/'GSE151921_series_matrix.txt.gz','rt') as f:
 for line in f:
  if line.startswith('!Sample_title\t'):titles=[v.strip('"') for v in line.rstrip('\n').split('\t')[1:]]
  if line.startswith('!Sample_source_name_ch1\t'):sources=[v.strip('"') for v in line.rstrip('\n').split('\t')[1:]]
liver=[t for t,s in zip(titles,sources) if re.search('liv|met',t+' '+s,re.I)]
ids=[c for c in columns if c not in liver and not re.search('liv|met',c,re.I)]
canonical=pd.read_csv(R/'results/revision_20261117/support/Magill77_canonical_RNA_scores.csv')
expected=[b for b in canonical.biopsy if b not in liver and not re.search('liv|met',b,re.I)]
assert set(ids)==set(expected) and len(ids)==76
# Reproduce the deposited source column order, explicitly checked against expression.
ids=expected
log=np.log2(expr[ids]+1);z=log.sub(log.mean(axis=1),axis=0).div(log.std(axis=1,ddof=1).replace(0,np.nan),axis=0)
scores=pd.DataFrame(index=ids);scores['tumor']=[re.match(r'^(M\d+)',s).group() for s in ids];scores['ALX3_log2']=log.loc['ALX3'].to_numpy()
coverage=[]
for k,genes in sets.items():
 found=[g for g in genes if g in z.index];scores[k]=z.loc[found].mean(axis=0).to_numpy();coverage.append(dict(feature=k,n_intended=len(genes),n_present=len(found)))
scores.to_csv(O/'Magill76_RNA_fresh_scores_from_original_expression.csv',index_label='biopsy');pd.DataFrame(coverage).to_csv(O/'Magill76_RNA_target_coverage.csv',index=False)

# Source script starts RNG once, then consumes 20k label permutations for each
# of 3 outcomes in each non-exact Yale subset, before any RNA bootstrap draw.
rng=np.random.default_rng(20261119)
for n in [56,52,43]:
 for _outcome in range(3):
  for _rep in range(20000):rng.permutation(n)
tumors=scores.tumor.unique();K=len(tumors)
def icc_sufficient(n,s,q):
 N=n.sum(axis=-1);sumS=s.sum(axis=-1);between=(s*s/n).sum(axis=-1)-sumS*sumS/N;within=q.sum(axis=-1)-(s*s/n).sum(axis=-1);n0=(N-(n*n).sum(axis=-1)/N)/(K-1);MSB=between/(K-1);MSW=within/(N-K)
 return np.maximum(0,(MSB-MSW)/(MSB+(n0-1)*MSW))
rec=[];bootrows=[]
for feat in ['ALX3_log2','HOX1_4','Canonical_NC','Dura_ECM','Macrophage_Pure','Tcell_CD3','Macrophage_Immune_12g']:
 groups=[scores.loc[scores.tumor.eq(t),feat].to_numpy() for t in tumors];n=np.array([len(x) for x in groups]);s=np.array([x.sum() for x in groups]);q=np.array([(x*x).sum() for x in groups]);est=float(icc_sufficient(n,s,q))
 draw=np.array([rng.choice(K,size=K,replace=True) for _ in range(2000)]);vals=icc_sufficient(n[draw],s[draw],q[draw]);lo,hi=np.quantile(vals,[.025,.975])
 rec.append(dict(Feature=feat,N_Biopsies=len(scores),N_Tumors=K,ICC1=est,CI95_low=lo,CI95_high=hi,bootstrap_replicates=2000))
 bootrows.extend(dict(feature=feat,draw=i+1,ICC=float(v)) for i,v in enumerate(vals))
new=pd.DataFrame(rec);new.to_csv(O/'Magill76_RNA_independent_ICC_2000bootstrap.csv',index=False);pd.DataFrame(bootrows).to_csv(O/'Magill76_RNA_2000bootstrap_draws.csv.gz',index=False,compression='gzip')
old=pd.read_csv(R/'results/revision_20261119/atlas_chip_sn_spatial/Magill76_RNA_ICC1_exact76_ALX3_and_PureMac.csv');j=new.merge(old,on='Feature',suffixes=['_new','_old'],validate='one_to_one')
for c in ['ICC1','CI95_low','CI95_high']:j[c+'_error']=j[c+'_new']-j[c+'_old']
j.to_csv(O/'Magill76_RNA_fresh_vs_source.csv',index=False)
summary={'RNA_n_biopsies':len(scores),'RNA_n_tumors':K,'RNA_liver_exclusions':liver,'RNA_original_expression_biopsy_set_matches_source':True,'RNA_source_RNG_replay':'seed20261119; 3x20000 permutation draws each for n56,n52,n43; sequential2000 cluster bootstrap per feature','RNA_max_ICC_error':float(j.ICC1_error.abs().max()),'RNA_max_CI_error':float(j[['CI95_low_error','CI95_high_error']].abs().to_numpy().max())}
print('RNA bootstrap complete',summary,flush=True)

# DNA point-estimator check from full cached processed target-probe matrix.
# This is a matrix input, not the previously fitted ICC or summary table.
npzpath=R/'results/manuscript_audit_20261117/root_Magill_target_probe_cache.npz';a=np.load(npzpath);beta=pd.DataFrame(a['beta'],index=a['probe_ids'],columns=a['array_ids'])
ann=pd.read_csv(R/'results/target_cpg_probe_annotation.csv')
dnsets={'ALX3':['ALX3'],'TFAP2A':['TFAP2A'],'TFAP2B':['TFAP2B'],'ALX1':['ALX1'],'HOX1_4':sets['HOX1_4'],'HOX5_8':['HOXA5','HOXA6','HOXA7','HOXB5','HOXB6','HOXB7','HOXB8','HOXC5','HOXC6','HOXC8','HOXD8'],'HOX9_13':['HOXA9','HOXA10','HOXA11','HOXA13','HOXB9','HOXB13','HOXC9','HOXC10','HOXC11','HOXC12','HOXC13','HOXD9','HOXD10','HOXD11','HOXD12','HOXD13']}
values={}
for k,gl in dnsets.items():
 weights=Counter(ann.loc[ann.Gene.isin(gl),'Probe_ID']);pi=[p for p in weights if p in beta.index];ww=pd.Series({p:weights[p] for p in pi});x=beta.loc[pi];values[k]=x.mul(ww,axis=0).sum(min_count=1)/x.notna().mul(ww,axis=0).sum()
score=pd.DataFrame(values);score['biopsy']=score.index.str.split('|').str[0];score['run']=score.index.str.split('|').str[1];score['tumor']=score.biopsy.str.extract(r'^(M\d+)',expand=False).to_numpy();score.to_csv(O/'Magill_DNA_cached_matrix_fresh_scores.csv',index_label='array_id')
fits=[]
for policy in ['last','first']:
 d=score.drop_duplicates('biopsy',keep=policy);d=d[~d.biopsy.str.contains('Liv',case=False)]
 for feat in dnsets:
  with warnings.catch_warnings():
   warnings.simplefilter('ignore');m=smf.mixedlm(f'{feat} ~ C(run)',d,groups=d.tumor).fit(reml=True)
  vt=float(m.cov_re.iloc[0,0]);ve=float(m.scale);fits.append(dict(feature=feat,duplicate_policy=policy,n_biopsies=len(d),n_tumors=d.tumor.nunique(),ICC=vt/(vt+ve),between_variance=vt,residual_variance=ve,converged=bool(m.converged)))
f=pd.DataFrame(fits);f.to_csv(O/'Magill_DNA_independent_MixedLM_points.csv',index=False)
old=pd.read_csv(R/'results/reaudit_20261118/root/Magill_DNA_ICC_recomputed.csv');old=old[old.definition.eq('annotation_weighted')];v=f[f.duplicate_policy.eq('last')].merge(old,on='feature',suffixes=['_new','_old']);summary['DNA_primary_max_ICC_error']=float((v.ICC_new-v.ICC_old).abs().max());summary['DNA_point_fit_biopsies']=int(v.n_biopsies_new.iloc[0]);summary['DNA_point_fit_tumors']=int(v.n_tumors_new.iloc[0]);summary['DNA_input_cache_sha256']=hashlib.sha256(npzpath.read_bytes()).hexdigest();summary['DNA_bootstrap300_recomputed']=False;summary['DNA_purity_score_not_reconstructed']=True
summary['DNA_ALX3_duplicate_policy_points']=f[f.feature.eq('ALX3')][['duplicate_policy','ICC','n_biopsies','n_tumors']].to_dict('records')
(O/'Magill_additional_ICC_recalculation_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8');print(json.dumps(summary,indent=2))
