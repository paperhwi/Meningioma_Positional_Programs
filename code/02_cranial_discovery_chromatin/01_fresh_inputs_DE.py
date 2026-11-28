"""Independent 2026-11-20 bulk audit from original counts/workbook; no old analysis imports."""
from pathlib import Path
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import sys,re,json,itertools,warnings
import numpy as np,pandas as pd
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests
sys.stdout.reconfigure(encoding='utf-8');warnings.filterwarnings('ignore')
ROOT=Path(__file__).resolve().parents[3];O=ROOT/'results/manuscript_audit_20261120_v2/bulk';D=ROOT/'data';R19=ROOT/'results/revision_20261119';M17=ROOT/'results/revision_20261117/methylation'
A={'NOV':'CCN3','FAM129A':'NIBAN1','PLA2G16':'PLAAT3','FAM19A1':'TAFA1','C10orf54':'VSIR','C8orf22':'PPDPFL'};GS=json.loads((ROOT/'results/revision_20261117/core/canonical_gene_sets.json').read_text(encoding='utf-8'))
b=pd.read_excel(D/'GSE189521_Clinical_data.xlsx',header=2).dropna(subset=['Sample']);b['Sample']=b.Sample.astype(str).str.strip();assert len(b)==110
raw=pd.read_csv(D/'GSE189672_RNAseq_raw_counts.csv.gz',index_col=0)
def cs(s):
 m=re.fullmatch(r'(\d+)-01-(\d+)',str(s));return f'{m[1]}-{int(m[2]):02d}' if m else str(s)
raw.columns=[cs(c) for c in raw.columns];feat=pd.read_csv(D/'GSE278452_features.tsv.gz',sep='\t',header=None);mp=dict(zip(feat[0],feat[1]));raw.index=[A.get(mp.get(str(x).split('.')[0],str(x).split('.')[0]),mp.get(str(x).split('.')[0],str(x).split('.')[0])) for x in raw.index];cnt=raw.groupby(level=0).sum().loc[:,b.Sample];cpm=cnt.div(cnt.sum(),axis=1)*1e6;log=np.log2(cpm+1);z=log.sub(log.mean(axis=1),axis=0).div(log.std(axis=1).replace(0,np.nan),axis=0).fillna(0)
for k,gg in GS.items():b[k+'_Z']=z.loc[[g for g in gg if g in z.index],b.Sample].mean().values
b['HOX_Total_Log2SumCPM']=np.log2(cpm.loc[GS['HOX_Total_39'],b.Sample].sum()+1).values
par=np.array([int(re.search(r'\d+',g).group()) for g in GS['HOX_Total_39']]);b['HOX_AP_Colinearity_Index']=(par[:,None]*cpm.loc[GS['HOX_Total_39'],b.Sample]).sum().values/cpm.loc[GS['HOX_Total_39'],b.Sample].sum().values
b['Polarity_NC_minus_MES_Canonical_Z']=b.NC_Canonical_Z-b.MES_Canonical_Z;b['Polarity_Forebrain_minus_Hindbrain_Fetal_Z']=b.NC_Fetal_Forebrain_Z-b.MES_Fetal_Hindbrain_NonHOX_Z
loc=b.Location.astype(str).str.replace('\xa0',' ').str.replace('á','').str.strip().str.lower();b['Location_Clean']=loc
b['site']=np.select([loc.isin(['parafalcine','frontal','frontal convexity','parietal','occipital','temporal','anterior skull base']),loc.isin(['sphenoid wing','cavernous sinus/middle fossa']),loc.isin(['clival','foramen magnum','petroclival','cerebellar','tentorial/cerebellar','posterior fosa','posterior fossa'])],['Anterior','Interface','Posterior'],default='Excluded');b['subsite']=b.site;b.loc[b.site.eq('Posterior'),'subsite']='Other_Posterior';b.loc[loc.isin(['clival','foramen magnum']),'subsite']='Clival_FM'
for g in ['NF2','SMARCB1','TRAF7','KLF4','AKT1','PIK3CA','SMO','POLR2A','ARID1A']:b['mut_'+g]=b[g].notna()&b[g].astype(str).str.strip().ne('')
b['NF2_22q']=(b.mut_NF2|b.Ch22Loss.eq('Y')).astype(int);b['Driver']=np.select([b.NF2_22q.eq(1),b[['mut_'+g for g in ['TRAF7','KLF4','AKT1','PIK3CA','SMO','POLR2A']]].any(axis=1)],['NF2_22q','NonNF2'],default='Unclassified')
for k,v in {'Grade_High':b['WHO grade'].eq('WHO II'),'Loss1p':b.Ch1pLoss.eq('Y'),'Sex_M':b.Gender.eq('M'),'Platform_Illumina':b['RNA-seq'].astype(str).str.contains('Illumina'),'Event_Rec':b.Recurrence.eq('Y'),'STR_published':b.ResectionType.astype(str).str.upper().ne('GTR')}.items():b[k]=v.astype(int)
b['Age_num']=pd.to_numeric(b.Age);b['MonthsFU']=pd.to_numeric(b.MonthsFollowUp,errors='coerce');b['STR_known']=b.ResectionType.map({'GTR':0.,'STR':1.});b['MIB_num']=pd.to_numeric(b.MIB,errors='coerce')
for g in ['ALX3','ALX1','ALX4','TFAP2A','TFAP2B','UBL4B','SLC6A17']:b['RNA_'+g]=log.loc[g,b.Sample].values
b['ALX3_CPM']=cpm.loc['ALX3',b.Sample].values
mk={'Endo':['PECAM1','CDH5','VWF','CLDN5','KDR','FLT1','ERG','TIE1','TEK','ESAM'],'Mac':['CD68','CD163','CSF1R','AIF1','C1QA','C1QB','C1QC','TYROBP','PTPRC','ITGAM'],'Peri':['RGS5','PDGFRB','CSPG4','ACTA2','MYH11','TAGLN','MCAM','NOTCH3'],'Dura':['COL1A1','COL1A2','COL3A1','DCN','LUM','POSTN','PDGFRA','FBLN1','CLEC3B','DPEP1'],'CellCycle':['MKI67','TOP2A','BIRC5','CCNB1','CCNB2','CDC20','AURKA','AURKB','FOXM1','PCNA']}
for k,gg in mk.items():b[k+'_Z']=z.loc[gg,b.Sample].mean().values
cnv=pd.read_csv(R19/'idat_genomics/Baylor110_rawIDAT_CNV_and_purity.csv');b=b.merge(cnv,left_on='Sample',right_on='Sample_Title',validate='one_to_one');m=pd.read_csv(M17/'baylor_raw_IDAT_probe_context_sample_scores.csv');b=b.merge(m[['GSM']+[x for x in ['ALX3_All_Beta','ALX3_TSS_Beta','HOX1_4_TSS_Beta'] if x in m]],on='GSM',validate='one_to_one')
snp=pd.read_csv(R19/'idat_genomics/Baylor110_SNP_betas.csv',index_col=0);idmap=dict(zip(cnv.GSM,cnv.Sample_Title));pairs=[]
for i,j in itertools.combinations(range(snp.shape[1]),2):
 x=snp.iloc[:,i].values;y=snp.iloc[:,j].values;ok=np.isfinite(x)&np.isfinite(y);r=np.corrcoef(x[ok],y[ok])[0,1];mad=np.mean(abs(x[ok]-y[ok]));pairs.append(dict(sample1=idmap[snp.columns[i]],sample2=idmap[snp.columns[j]],r=r,MAD=mad,n=int(ok.sum()),matched=bool(r>.9 and mad<.08)))
pairs=pd.DataFrame(pairs).sort_values('r',ascending=False);pairs.to_csv(O/'SNP59_all5995_pairs.csv',index=False);ma=pairs[pairs.matched];assert len(ma)==2
b['drop']=b.Sample.isin(['17-09','17-34']);u=b[~b['drop']&b.site.ne('Excluded')].copy();assert len(u)==104
b.to_csv(O/'Baylor110_fresh_inputs.csv',index=False);u.to_csv(O/'Baylor104_fresh_inputs.csv',index=False);cpm.to_pickle(O/'Baylor110_fresh_CPM.pkl')
b[b.Sample.isin(ma.sample1.tolist()+ma.sample2.tolist())][['Sample','GSM','Location','Gender','Age','MonthsFU','Recurrence','WHO grade','MenG','WES','Ch1pLoss','Ch22Loss']].to_csv(O/'SNP_matched_donor_clinical_rows.csv',index=False)
cl={c:{str(k):int(v) for k,v in b[c].value_counts(dropna=False).items()} for c in ['WHO grade','Ch1pLoss','Ch22Loss','Recurrence','ResectionType','Brain Invasion','WES']};cl.update({'surgery_date_fields':[str(c) for c in b.columns if 'date' in str(c).lower()],'cranial_sites':u.site.value_counts().to_dict(),'unmatched_max_r':float(pairs.loc[~pairs.matched,'r'].max()),'matched_pairs':ma.to_dict('records')});(O/'clinical_denominator_audit.json').write_text(json.dumps(cl,indent=2),encoding='utf-8')
expr=cpm.index[(cpm.loc[:,b.loc[b.site.ne('Excluded'),'Sample']]>1).sum(axis=1)>=10];assert len(expr)==15826
log.loc[expr].to_csv(O/'RNA15826_logCPM.csv.gz');b.to_csv(O/'metadata_for_R.csv',index=False)
de=[];ap=u[u.site.isin(['Anterior','Posterior'])].copy();ap['is_ant']=ap.site.eq('Anterior').astype(int)
for label,dd,extra in [('NF2mut27',ap[ap.mut_NF2],[]),('AP83',ap,['DrvNon','DrvUncl'])]:
 dd=dd.copy();dd['DrvNon']=dd.Driver.eq('NonNF2').astype(int);dd['DrvUncl']=dd.Driver.eq('Unclassified').astype(int);cov=['is_ant','Grade_High','Loss1p','Age_num','Sex_M','Platform_Illumina']+extra;X=sm.add_constant(dd[cov].astype(float)).values;Y=log.loc[expr,dd.Sample].T.values;Q,R=np.linalg.qr(X,mode='reduced');B=np.linalg.solve(R,Q.T@Y);E=Y-X@B;df=len(dd)-np.linalg.matrix_rank(X);Ri=np.linalg.inv(R);se=np.sqrt((E*E).sum(axis=0)/df*(Ri@Ri.T)[1,1]);pv=2*stats.t.sf(abs(B[1]/se),df);r=pd.DataFrame({'Gene':expr,'beta':B[1],'SE':se,'t':B[1]/se,'p':pv,'q_BH15826':multipletests(pv,method='fdr_bh')[1]}).sort_values('p');r['rank']=np.arange(1,len(r)+1);r.to_csv(O/f'RNA_DE_OLS_QR_{label}_all15826.csv',index=False);de.append({'cohort':label,'n':len(dd),'df':int(df),'sig05':int((r.q_BH15826<.05).sum()),'ALX3':r[r.Gene.eq('ALX3')].to_dict('records')[0]})
(O/'RNA_DE_fresh_summary.json').write_text(json.dumps(de,indent=2),encoding='utf-8');print(json.dumps({'DE':de,'SNP':cl['matched_pairs'],'unmatched_max_r':cl['unmatched_max_r']},indent=2))
