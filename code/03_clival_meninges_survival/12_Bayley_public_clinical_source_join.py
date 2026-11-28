"""Read-only reconciliation of public author clinical deposit; no models."""
from pathlib import Path
import re,json,hashlib
from datetime import datetime,timezone
import numpy as np,pandas as pd
R=Path(__file__).resolve().parents[3];O=R/'results/manuscript_audit_20261120_v2/root/clinical_endpoint_sources'
src=O/'Sample_Data_Bayley_et_al_public.csv';box=pd.read_csv(src);geo=pd.read_csv(R/'results/reaudit_20261118/bulk_logic/Baylor110_fresh_scores_metadata.csv')
def norm(s):
 m=re.fullmatch(r'(\d\d)-\d\d-(\d+)',str(s));return f'{m[1]}-{int(m[2]):02d}' if m else str(s)
box['Sample']=box['Sample Name'].map(norm);assert box.Sample.is_unique and geo.Sample.is_unique
j=box.rename(columns={c:'BOX__'+c for c in box if c!='Sample'}).merge(geo.rename(columns={c:'GEO__'+c for c in geo if c!='Sample'}),on='Sample',how='outer',validate='one_to_one',indicator=True)
assert len(j)==110 and j._merge.eq('both').all();j=j.drop(columns='_merge')
j['GEO_FU_months']=pd.to_numeric(j['GEO__MonthsFollowUp'],errors='coerce');j['Box_RFS_days']=pd.to_numeric(j['BOX__Recurrence_free_survival'],errors='coerce');j['Box_RFS_months30']=j.Box_RFS_days/30
j['GEO_Event']=j['GEO__Recurrence'].astype(str).str.upper().eq('Y').astype(int);j['Box_Event']=j['BOX__Tumor_recurred'].astype(str).str.upper().eq('Y').astype(int)
start=pd.to_datetime(j['BOX__Date_of_Surgery'],format='%m/%d/%Y',errors='coerce');end=pd.to_datetime(j['BOX__Last_follow_up_or_recurrence'],format='%m/%d/%Y',errors='coerce');j['calendar_days']=(end-start).dt.days
j['days_minus_30months']=j.Box_RFS_days-30*j.GEO_FU_months;j['time_changed']=j.days_minus_30months.abs().gt(1e-5);j['event_changed']=j.Box_Event.ne(j.GEO_Event)
j['GEO_positive_FU']=j.GEO_FU_months.gt(0);j['Box_positive_FU']=j.Box_RFS_days.gt(0)
loc=j['GEO__Location'].astype(str).str.replace('\u00a0','',regex=False).str.replace('\u00e1','',regex=False).str.strip()
ANT={'Frontal','Frontal Convexity','Anterior Skull Base','Parafalcine','Parietal','Occipital','Temporal'};INT={'Sphenoid Wing','Cavernous Sinus/Middle Fossa'};POST={'Clival','Foramen magnum','Petroclival','Cerebellar','Tentorial/Cerebellar','posterior fosa'}
j['frozen_site_stratum']=np.select([loc.isin(ANT),loc.isin(INT),loc.isin(POST)],['Anterior','Interface','Posterior'],default='Excluded_NonCranial');j['frozen_cranial104']=j.frozen_site_stratum.ne('Excluded_NonCranial')&~j.Sample.isin(['17-09','17-34'])
assert j.frozen_cranial104.sum()==104 and (j.frozen_cranial104&j.frozen_site_stratum.eq('Anterior')).sum()==58
j.to_csv(O/'Box_vs_GEO_RFS_covariate_join.csv',index=False)
keys=['Sample','frozen_site_stratum','frozen_cranial104','BOX__Date_of_Surgery','BOX__Last_follow_up_or_recurrence','GEO_FU_months','Box_RFS_days','Box_RFS_months30','GEO_Event','Box_Event','days_minus_30months','time_changed','event_changed','GEO_positive_FU','Box_positive_FU']
j[keys].to_csv(O/'RFS_clinical_version_comparison_110.csv',index=False);j.loc[j.time_changed|j.event_changed,keys].to_csv(O/'RFS_clinical_changed_records.csv',index=False)
counts=[]
for label,m in [('all110',pd.Series(True,index=j.index)),('frozen_cranial104',j.frozen_cranial104),('frozen_anterior58',j.frozen_cranial104&j.frozen_site_stratum.eq('Anterior'))]:
 d=j[m];counts.append(dict(subset=label,n=len(d),GEO_positive_FU=int(d.GEO_positive_FU.sum()),Box_positive_FU=int(d.Box_positive_FU.sum()),GEO_events_all=int(d.GEO_Event.sum()),Box_events_all=int(d.Box_Event.sum()),GEO_events_positive_FU=int(d.loc[d.GEO_positive_FU,'GEO_Event'].sum()),Box_events_positive_FU=int(d.loc[d.Box_positive_FU,'Box_Event'].sum()),time_changed=int(d.time_changed.sum()),event_changed=int(d.event_changed.sum())))
pd.DataFrame(counts).to_csv(O/'RFS_version_subset_denominators.csv',index=False)
def sex(s):return s.astype(str).str.strip().str.lower().map({'male':'M','m':'M','female':'F','f':'F'})
def grade(s):return s.astype(str).str.strip().replace({'WHO I':'1','WHO II':'2','WHO III':'3','1.0':'1','2.0':'2','3.0':'3'})
def txt(s):return s.astype(str).str.replace('\u00a0','',regex=False).str.strip().str.lower().replace({'nan':None,'na':None,'unknown':None,'':None})
spec=[('Age','Age','Age','numeric'),('Sex','Gender','Gender','sex'),('WHO','WHO_grade','WHO grade','grade'),('MenG','MenG','MenG','text'),('1p','Ch1pLoss','Ch1pLoss','text'),('22q','Ch22qLoss','Ch22Loss','text'),('Simpson','Simpson_grade','Simpson_grade','text'),('Location','Location','Location','text'),('MIB','MIB','MIB','numeric')]
cs=[];diffs=[]
for label,b,g,kind in spec:
 x=j['BOX__'+b];y=j['GEO__'+g]
 if kind=='numeric':x=pd.to_numeric(x,errors='coerce');y=pd.to_numeric(y,errors='coerce');both=x.notna()&y.notna();same=pd.Series(np.isclose(x,y,atol=1e-8,equal_nan=True),index=j.index)
 else:
  f=sex if kind=='sex' else grade if kind=='grade' else txt;x=f(x);y=f(y);both=x.notna()&y.notna();same=x.fillna('__MISSING__').eq(y.fillna('__MISSING__'))
 cs.append(dict(field=label,box_field=b,current_field=g,n=len(j),both_observed=int(both.sum()),discordant_both_observed=int((both&~same).sum()),missingness_discordant=int((x.isna()!=y.isna()).sum()),total_discordant=int((~same).sum())))
 for i in j.index[~same]:diffs.append(dict(Sample=j.at[i,'Sample'],field=label,Box_value=str(j.at[i,'BOX__'+b]),current_value=str(j.at[i,'GEO__'+g]),Box_normalized=str(x.at[i]),current_normalized=str(y.at[i])))
pd.DataFrame(cs).to_csv(O/'Box_vs_current_common_covariate_concordance.csv',index=False);pd.DataFrame(diffs).to_csv(O/'Box_vs_current_common_covariate_discordances.csv',index=False)
dates=[]
for fn in ['Bayley_public_Box_page2.html','Sample_Data_Box_preview.html']:
 h=(O/fn).read_text();a=json.loads(re.search(r'Box\.postStreamData = (\{.*?\});\s*</script>',h,re.S).group(1))
 for k,v in a.items():
  if isinstance(v,dict):
   for item in v.get('items',[]):
    if item.get('name')=='Sample_Data_Bayley_et_al.csv':
     q={k:item.get(k) for k in ['id','name','created','contentUpdated','date','versionCount','description','canDownload'] if k in item}
     for k in ['created','contentUpdated','date']:
      if isinstance(q.get(k),(int,float)):q[k+'_UTC']=datetime.fromtimestamp(q[k],timezone.utc).isoformat()
     dates.append(q)
summary={'retrieved_utc':datetime.fromtimestamp(src.stat().st_mtime,timezone.utc).isoformat(),'author_folder_url':'https://bcm.box.com/s/nsd4pwofiitxvp0zh1sp56way2z8mkti','author_file_preview_url':'https://bcm.app.box.com/s/nsd4pwofiitxvp0zh1sp56way2z8mkti/file/891270597267','raw_CSV_bytes':src.stat().st_size,'raw_CSV_SHA256':hashlib.sha256(src.read_bytes()).hexdigest(),'public_file_metadata':dates,'normalization':'yy-xx-nnn -> yy-nn with 2-digit minimum suffix; DCC labels unchanged; exact110one-to-one join','n_joined':len(j),'calendar_days_vs_RFS_all_exact':bool((j.calendar_days-j.Box_RFS_days).eq(0).all()),'time_exact_n':int((~j.time_changed).sum()),'time_changed_n':int(j.time_changed.sum()),'event_changed_n':int(j.event_changed.sum()),'current_positive_event_time_exact':int(((j.GEO_Event==1)&~j.time_changed).sum()),'current_positive_events':int(j.GEO_Event.sum()),'subset_counts':counts,'covariate_concordance':cs,'no_survival_models_fitted':True}
(O/'RFS_source_reconciliation_summary.json').write_text(json.dumps(summary,indent=2,ensure_ascii=False),encoding='utf-8');print(json.dumps(summary,indent=2,ensure_ascii=False))
