"""Fresh whole-transcriptome partialRDA/FL replication; no cached old Gram/nulls used."""
from pathlib import Path
import os
for k in ['OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS']:os.environ[k]='1'
import json,sys
import numpy as np,pandas as pd,patsy
from statsmodels.stats.multitest import multipletests
sys.stdout.reconfigure(encoding='utf-8');ROOT=Path(__file__).resolve().parents[3];O=ROOT/'results/manuscript_audit_20261120_v2/bulk';OLD=ROOT/'results/audit_20261116';b=pd.read_csv(O/'Baylor110_fresh_inputs.csv');b['Embryo_Tier']=b.site.map({'Anterior':'Core_NC','Interface':'Interface_NC_MES','Posterior':'Core_MES_Cranial'});b['Sub']=b.subsite.map({'Anterior':'Core_NC','Interface':'Interface_NC_MES','Clival_FM':'Clival_FM','Other_Posterior':'Other_posterior'});b['Driver_Group']=b.Driver;b['WHO_Grade_Clean']=b['WHO grade'];b['Ch1pLoss_Clean']=b.Ch1pLoss;b['RNAseq_Platform']=b['RNA-seq'];b['Has_Chr22Loss']=b.Ch22Loss.eq('Y');d=b[b.site.ne('Excluded') & b.Sample.ne('17-34')].reset_index(drop=True);cpmall=pd.read_pickle(O/'Baylor110_fresh_CPM.pkl');source105=b.loc[b.site.ne('Excluded'),'Sample'];keep=(cpmall.loc[:,source105]>1).sum(axis=1)>=10;cpm=cpmall.loc[keep,d.Sample];log=np.log2(cpm+1);z=log.sub(log.mean(axis=1),axis=0).div(log.std(axis=1),axis=0);assert np.isfinite(z.to_numpy()).all();(O/'RDA104_filter_definition.json').write_text(json.dumps({'analysis_n':len(d),'frozen_original105_gene_filter':int(keep.sum()),'if_refiltered104':int(((cpmall.loc[:,d.Sample]>1).sum(axis=1)>=10).sum()),'Z_reference':'within104','reason':'Preserve historical15826outcomeuniverse before donor removal, explicitly; current104refilter count supplied separately.'},indent=2),encoding='utf-8')
alias={'NOV':'CCN3','FAM129A':'NIBAN1','PLA2G16':'PLAAT3','FAM19A1':'TAFA1','C10orf54':'VSIR','C8orf22':'PPDPFL'};spec=json.loads((OLD/'primary_audit_genesets.json').read_text());sig=set(alias.get(g,g)for panel in spec.values()for gg in panel.values()for g in gg);universe={'all_expressed_genes':z.index.tolist(),'exclude_all_implemented_and_plan_signatures':[g for g in z.index if g not in sig]};pd.DataFrame(dict(gene=z.index,excluded_signature=z.index.isin(sig))).to_csv(O/'RDA104_fresh_gene_universe.csv',index=False)
for gene in ['NF2','TRAF7','KLF4','AKT1','PIK3CA','SMO','POLR2A']:d['mut_'+gene]=d[gene].fillna('').ne('').astype(int)
d['loss22']=d.Has_Chr22Loss.astype(int);n=len(d);I=np.eye(n);SEED=20261116;NPERM=5000
base='C(WHO_Grade_Clean)+C(Ch1pLoss_Clean)+C(RNAseq_Platform)+Age+C(Gender)';formulas={'broad_driver':'C(Driver_Group)+'+base,'individual_driver':'mut_NF2+loss22+mut_TRAF7+mut_KLF4+mut_AKT1+mut_PIK3CA+mut_SMO+mut_POLR2A+'+base}
def projector(form):
 x=np.asarray(patsy.dmatrix(form,d));assert np.linalg.matrix_rank(x)==x.shape[1];q=np.linalg.qr(x,mode='reduced')[0];return q@q.T,x
rows=[];nulls=[];disp=[];explicit=[];outIDs=[]
for geno,baseform in formulas.items():
 H0,X0=projector(baseform);M0=I-H0;cases=[];grams={}
 for outcome,genes in universe.items():
  Y=z.loc[genes].T.to_numpy();K=Y@Y.T;K0=M0@K@M0;grams[outcome]=K0;total=float(np.trace(K));R0=M0@Y
  for site,term in [('three_location_tiers','Embryo_Tier'),('four_location_levels_clival_split','Sub')]:
   H1,X1=projector(baseform+'+C('+term+')');Dlt=H1-H0;E=I-H1;ss=float(np.einsum('ij,ji',Dlt,K));sse=float(np.einsum('ij,ji',E,K));dfadd=X1.shape[1]-X0.shape[1];dfres=n-X1.shape[1];F=(ss/dfadd)/(sse/dfres)
   # Direct QR least squares independentlychecks the Gram implementation.
   e0=Y-X0@np.linalg.lstsq(X0,Y,rcond=None)[0];e1=Y-X1@np.linalg.lstsq(X1,Y,rcond=None)[0];fd=((e0**2).sum()-(e1**2).sum())/dfadd/((e1**2).sum()/dfres);assert abs(F-fd)<1e-10
   row=dict(genetic_adjustment=geno,outcome=outcome,location_model=site,n=n,n_genes=len(genes),rank_reduced=X0.shape[1],rank_full=X1.shape[1],df_location=dfadd,df_residual=dfres,total_variation=total,SS_location_increment=ss,delta_R2=ss/total,partial_R2=ss/np.sum(e0**2),pseudo_F=F,independent_lstsq_F=fd,max_full_leverage=float(np.diag(H1).max()))
   cases.append((row,Dlt,E,K0));
   for group,ii in d.groupby(term).groups.items():
    ix=np.array(list(ii));v=R0[ix];q=((v-v.mean(axis=0))**2).sum(axis=1)*len(ix)/(len(ix)-1)/len(genes);disp.append(dict(genetic_adjustment=geno,outcome=outcome,location_model=site,group=group,n=len(ix),biasadjusted_mean_squared_residual_distance=q.mean(),note='Descriptive residual group dispersion, not a formal adjusted PERMDISP test.'))
 rng=np.random.default_rng(SEED);count=np.zeros(len(cases),int);vals=np.empty((NPERM,len(cases)))
 for ib in range(NPERM):
  perm=rng.permutation(n);ks={k:g[np.ix_(perm,perm)]for k,g in grams.items()}
  for ic,(row,Dlt,E,K0)in enumerate(cases):
   kp=ks[row['outcome']];fp=(np.einsum('ij,ji',Dlt,kp)/row['df_location'])/(np.einsum('ij,ji',E,kp)/row['df_residual']);vals[ib,ic]=fp;count[ic]+=fp>=row['pseudo_F']
   if ib==0:
    Y=z.loc[universe[row['outcome']]].T.to_numpy();ystar=H0@Y+(M0@Y)[perm];_,X1=projector(baseform+'+C('+('Embryo_Tier'if row['location_model']=='three_location_tiers'else'Sub')+')');er0=ystar-X0@np.linalg.lstsq(X0,ystar,rcond=None)[0];er1=ystar-X1@np.linalg.lstsq(X1,ystar,rcond=None)[0];ff=((er0**2).sum()-(er1**2).sum())/row['df_location']/((er1**2).sum()/row['df_residual']);assert abs(fp-ff)<1e-10;explicit.append(dict(genetic_adjustment=geno,outcome=row['outcome'],location_model=row['location_model'],Gram_FL_F=fp,explicit_refit_FL_F=ff))
 for ic,(row,*_)in enumerate(cases):row.update(FL_permutation_p=(1+count[ic])/(NPERM+1),permutations=NPERM,seed=SEED,null_exceedances=int(count[ic]));rows.append(row)
 nulls.append(vals)
r=pd.DataFrame(rows);r['BH8_q']=multipletests(r.FL_permutation_p,method='fdr_bh')[1]
for typ,ix in r.groupby('genetic_adjustment').groups.items():r.loc[ix,'BH4_within_genetic_model_q']=multipletests(r.loc[ix,'FL_permutation_p'],method='fdr_bh')[1]
r.to_csv(O/'RDA104_fresh_5000FL.csv',index=False);pd.DataFrame(disp).to_csv(O/'RDA104_fresh_residual_dispersion.csv',index=False);pd.DataFrame(explicit).to_csv(O/'RDA104_fresh_explicit_FL_crosscheck.csv',index=False);np.savez_compressed(O/'RDA104_fresh_nulls.npz',broad=nulls[0],individual=nulls[1]);comparisons=[]
for geno,fn in [('broad_driver','global_identity_RDA_FL.csv'),('individual_driver','global_driver_identity_RDA_FL.csv')]:
 old=pd.read_csv(OLD/fn);j=r[r.genetic_adjustment.eq(geno)].merge(old,on=['outcome','location_model'],suffixes=('_fresh','_release'))
 for f in ['n_genes','delta_R2','partial_R2','pseudo_F','FL_permutation_p']:comparisons.append(dict(genetic_adjustment=geno,field=f,maximum_absolute_difference=float(np.max(abs(j[f+'_fresh']-j[f+'_release'])))))
pd.DataFrame(comparisons).to_csv(O/'RDA104_fresh_release_comparison.csv',index=False);(O/'RDA104_scope_limitations.json').write_text(json.dumps(dict(status='freshCPMgeneZand5000permutationsreproduced',B=NPERM,seed=SEED,covariates=formulas,unit='SNP-selected104cranialdonors',variation='In-sample standardizedexpressionmatrix only; not molecularidentityfraction or externalprediction',selection='Four-subsite/clival split posthoc; FLpnotadjustedforsplitsearch',assumptions='Reduced-residual exchangeability underFL; arbitraryheteroscedasticity/clustering not solved by addingmeasuredcovariates',driver_missingness='WESnotavailablefor20/110; blankvariantsareunreported,notconfirmedwildtype',outcomes='All15826expressedgenes and signature-excluded15627genes expected; exactfreshcountsCSV.'),indent=2),encoding='utf-8');print(r[['genetic_adjustment','outcome','location_model','n_genes','delta_R2','FL_permutation_p','BH8_q']].to_string(index=False));print('Maxdifference',max(x['maximum_absolute_difference']for x in comparisons))