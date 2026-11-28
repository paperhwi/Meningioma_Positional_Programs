from pathlib import Path
import urllib.request as U
from concurrent.futures import ThreadPoolExecutor,as_completed
import json,hashlib,time,os,sys,threading,tarfile
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'data/revision_20261117/methylation';D.mkdir(parents=True,exist_ok=True)
series={'spinal':('GSE212449',1223280640),'baylor':('GSE189521',1607045120),'magill':('GSE151067',1293312000)}
KEY=sys.argv[1] if len(sys.argv)>1 else 'spinal';G,SIZE=series[KEY]
URL=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{G[:-3]}nnn/{G}/suppl/{G}_RAW.tar'
FINAL=D/(G+'_RAW.tar');PART=D/(G+'_RAW.tar.part');MAN=D/(G+'_download_manifest.json');LOCK=threading.Lock();START=time.time()
def hashfile(p,offset=0,n=None):
 h=hashlib.sha256()
 with p.open('rb') as f:
  f.seek(offset)
  while n is None or n>0:
   b=f.read(1<<20 if n is None else min(n,1<<20))
   if not b:break
   h.update(b)
   if n is not None:n-=len(b)
 return h.hexdigest()
def save():
 tmp=MAN.with_suffix('.tmp.json');tmp.write_text(json.dumps(m,indent=2),encoding='utf-8');tmp.replace(MAN)
if FINAL.exists():
 if FINAL.stat().st_size!=SIZE:raise RuntimeError('Final-size mismatch')
 m=json.loads(MAN.read_text());assert hashfile(FINAL)==m['sha256']
 print('Cached verified complete',FINAL,flush=True)
else:
 if MAN.exists():
  m=json.loads(MAN.read_text());assert m['url']==URL and m['expected_bytes']==SIZE
  for v in m['chunks'].values():assert hashfile(PART,v['offset'],v['bytes'])==v['sha256']
 else:
  m={'url':URL,'expected_bytes':SIZE,'started_UTC':time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),'chunks':{},'integrity':'HTTP ranges/length + disk hashes + tar/gzip structure; official external MD5 not provided or claimed','status':'downloading'}
  with PART.open('wb') as f:f.truncate(SIZE)
  save()
 CHUNK=16<<20
 jobs=[(i,a,min(CHUNK,SIZE-a)) for i,a in enumerate(range(0,SIZE,CHUNK)) if str(i) not in m['chunks']]
 def run(job):
  i,a,n=job
  for attempt in range(4):
   try:
    req=U.Request(URL,headers={'Range':f'bytes={a}-{a+n-1}'})
    h=hashlib.sha256();got=0
    with U.urlopen(req,timeout=90) as r,PART.open('r+b',buffering=0) as f:
     if r.status!=206 or r.headers.get('Content-Range')!=f'bytes {a}-{a+n-1}/{SIZE}':raise RuntimeError('Range response mismatch')
     f.seek(a)
     while b:=r.read(1<<20):f.write(b);h.update(b);got+=len(b)
    if got!=n:raise RuntimeError('Short range')
    if hashfile(PART,a,n)!=h.hexdigest():raise RuntimeError('Disk hash mismatch')
    return str(i),{'offset':a,'bytes':n,'sha256':h.hexdigest()}
   except Exception:
    if attempt==3:raise
    time.sleep(2*(attempt+1))
 with ThreadPoolExecutor(max_workers=4) as pool:
  last=0
  for fut in as_completed([pool.submit(run,j) for j in jobs]):
   i,v=fut.result();m['chunks'][i]=v;save()
   if time.time()-last>25:
    total=sum(z['bytes'] for z in m['chunks'].values());print(G,total,'/',SIZE,'bytes;',round(total/SIZE*100,1),'%;',round(time.time()-START,1),'sec',flush=True);last=time.time()
 assert sum(v['bytes'] for v in m['chunks'].values())==SIZE
 sha=hashfile(PART);PART.replace(FINAL);m.update(status='complete',sha256=sha,actual_bytes=SIZE,completed_UTC=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()));save()
 print('Download complete',G,sha,flush=True)
# No broad extractall: regular IDAT files only, validated inside the task folder.
E=D/(G+'_IDAT');E.mkdir(exist_ok=True);files=[]
with tarfile.open(FINAL) as tar:
 for member in tar:
  if not member.isfile() or not (member.name.endswith('.idat.gz') or member.name.endswith('.idat')):continue
  target=(E/Path(member.name).name).resolve()
  if not target.is_relative_to(E.resolve()):raise RuntimeError('Unsafe tar target')
  if not target.exists() or target.stat().st_size!=member.size:
   src=tar.extractfile(member)
   with target.open('wb') as f:
    while b:=src.read(1<<20):f.write(b)
  files.append({'name':target.name,'bytes':target.stat().st_size})
(D/(G+'_extracted_files.json')).write_text(json.dumps(files,indent=2),encoding='utf-8')
print('Extracted',len(files),'IDAT channel files to',E,flush=True)
