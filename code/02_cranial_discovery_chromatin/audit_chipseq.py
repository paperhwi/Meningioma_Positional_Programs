"""Independent BED parsing / half-open union overlaps / original clinical joins."""
import ast,gzip,json,re,sys
from pathlib import Path
import pandas as pd
import requests
from scipy.stats import fisher_exact

sys.stdout.reconfigure(encoding='utf-8')
ROOT=Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
OUT=ROOT/'results/manuscript_audit_20261120_v2/chipseq';OUT.mkdir(parents=True,exist_ok=True)
src=ROOT/'scripts/revision_20261119/04a_atlas_chipseq_sn_spatial_icc.py'
tree=ast.parse(src.read_text(encoding='utf-8-sig'))
# Read the declared windows as data; do not import/re-execute the production script.
node=next(n for n in tree.body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='LOCI_HG19' for t in n.targets))
windows=eval(compile(ast.Expression(node.value),'<constant locus windows>','eval'),{'__builtins__':{}})
pd.DataFrame([(k,*v) for k,v in windows.items()],columns=['locus','chrom','start','end']).to_csv(OUT/'declared_windows.csv',index=False)
clinical=pd.read_excel(ROOT/'data/revision_20261117/external_last_search/Harmanci2017_Data1.xlsx',sheet_name='Table S1A',skiprows=1)
clinical['Sample_ID']=clinical.iloc[:,0].astype(str).str.upper().str.replace('_','-',regex=False).str.strip()
recs=[]
for folder in (ROOT/'data/revision_20261119/chipseq').iterdir():
 for p in sorted(folder.glob('*.bed.gz')):
  m=re.search(r'mn[_-]?(\d+)',p.name,re.I)
  tissue='Meningioma' if m else 'Normal_Dura'
  if m: sample='MN-'+m[1]
  else: sample='DURA-'+re.search(r'(?:control|dura)[_-]?(\d+)',p.name,re.I)[1]
  intervals=[]
  with gzip.open(p,'rt') as f:
   for line in f:
    if line.startswith(('#','track','browser')):continue
    v=line.rstrip().split('\t')
    if len(v)<3:continue
    try: intervals.append((v[0] if v[0].startswith('chr') else 'chr'+v[0],int(v[1]),int(v[2])))
    except ValueError: continue
  rec={'Dataset':folder.name,'Sample_ID':sample,'Tissue_Type':tissue,'Total_Peaks':len(intervals),'file':p.name}
  hits=clinical.loc[clinical.Sample_ID.eq(sample)]
  rec['clinical_matching_rows']=len(hits)
  if len(hits):
   for col in ['Location','Mutation','Chr1p','Chr22','WHO grade','WHO Grade','Grade']:
    if col in hits:rec['Clin_'+col]=str(hits.iloc[0][col])
  for name,(chrom,start,end) in windows.items():
   overlap=sorted((max(start,s),min(end,e)) for c,s,e in intervals if c==chrom and min(end,e)>max(start,s))
   merged=[]
   for s,e in overlap:
    if merged and s<=merged[-1][1]:merged[-1]=(merged[-1][0],max(e,merged[-1][1]))
    else:merged.append((s,e))
   rec[name+'_nPeaks']=len(overlap)
   rec[name+'_present']=int(bool(overlap))
   rec[name+'_bp']=sum(e-s for s,e in merged)
  recs.append(rec)
new=pd.DataFrame(recs)
new.to_csv(OUT/'independent_locus_occupancy.csv',index=False)
old=pd.read_csv(ROOT/'results/revision_20261119/atlas_chip_sn_spatial/Yale_ChIPseq_H3K27me3_H3K27ac_locus_occupancy.csv')
merged=new.merge(old,on=['Dataset','Sample_ID'],suffixes=('_audit','_old'),validate='one_to_one')
changes=[]
for c in ['Total_Peaks']+[k+s for k in windows for s in ['_nPeaks','_present','_bp']]:
 bad=merged[c+'_audit'].ne(merged[c+'_old'])
 for _,r in merged.loc[bad].iterrows():changes.append({'Dataset':r.Dataset,'Sample_ID':r.Sample_ID,'field':c,'audit':r[c+'_audit'],'old':r[c+'_old']})
pd.DataFrame(changes,columns=['Dataset','Sample_ID','field','audit','old']).to_csv(OUT/'occupancy_differences.csv',index=False)
ac=new.loc[new.Dataset.isin(['GSE85132','GSE91372']) & new.Tissue_Type.eq('Meningioma')]
agg={'Clin_Location':'first','Clin_Mutation':'first',**{n+'_present':'max' for n in windows}}
unique=ac.groupby('Sample_ID',as_index=False).agg(agg)
unique.to_csv(OUT/'unique_tumors.csv',index=False)
loc=unique.Clin_Location.fillna('')
groups={'ASB':loc.eq('ASB'),'Ant_MSB':loc.isin(['ASB','ST_ant','ST_mid_ant']) | loc.str.startswith('MSB'),
 'Ant_MSB_legacy_code':loc.isin(['ASB','ST_ant','ST_mid_ant','MSB_lat','MSB_med','MSB']),
 'Ant_strict':loc.isin(['ASB','ST_ant','ST_mid_ant']),'PF':loc.str.startswith('PF'),
 'Post_vent':loc.str.startswith('PF') | loc.isin(['ST_post','Ventricular']),'NonPF':~loc.str.startswith('PF')}
tests=[]
for gene,g1,g2 in [('ALX3','Ant_MSB','PF'),('ALX3','Ant_MSB_legacy_code','PF'),('ALX3','ASB','PF'),('ALX3','Ant_strict','Post_vent'),('HOXB1_4','PF','NonPF')]:
 a=unique.loc[groups[g1],gene+'_present'];b=unique.loc[groups[g2],gene+'_present']
 tab=[[int(a.sum()),int(len(a)-a.sum())],[int(b.sum()),int(len(b)-b.sum())]]
 odds,p=fisher_exact(tab)
 tests.append({'locus':gene,'group1':g1,'group2':g2,'positive1':int(a.sum()),'n1':len(a),'positive2':int(b.sum()),'n2':len(b),'OR':float(odds),'p':float(p)})
pd.DataFrame(tests).to_csv(OUT/'independent_fisher_tests.csv',index=False)
# The misleading AllEnhancers file stem does NOT imply all typical enhancers are included.
# Verify the original depositor explicitly describes these BED files as super-enhancer calls.
u='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2258163&targ=self&form=text&view=full'
try:
 response=requests.get(u,timeout=30);response.raise_for_status()
 (OUT/'GSM2258163_source_metadata.txt').write_text(response.text,encoding='utf-8')
 se_source='Super-enhancer calls' in response.text
except Exception as e:se_source=str(e)
summary={'bed_files':len(new),'tumors_h3k27ac_unique':len(unique),'clinical_missing':new.loc[new.Tissue_Type.eq('Meningioma') & new.clinical_matching_rows.ne(1),['Dataset','Sample_ID','clinical_matching_rows']].to_dict('records'),'overlap_differences_count':len(changes),'tests':tests,'GSE85132_super_enhancer_calls_confirmed_by_depositor':se_source,'limitations':['same MN tumor can occur in both ChIP accessions and RNA/DNA series; modalities are not independent patients','negative super-enhancer calls do not establish absence of ordinary active enhancers','gene-window occupancy and observational correlation do not establish a direct PRC2 causal mechanism','actual HOX cluster windows vary 10-15kb from approximate cluster bounds, not uniformly gene +/-25kb','Fisher comparisons are nominal, unadjusted across several loci and anatomic contrasts']}
(OUT/'summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(summary,ensure_ascii=False,indent=2))
