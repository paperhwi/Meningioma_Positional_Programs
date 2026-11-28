import os
import gzip
import urllib.request
import ssl
import time
import pandas as pd

ctx = ssl.create_default_context()
ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")

def download_file(fname, url):
    dest = os.path.join(DATA_DIR, fname)
    if os.path.exists(dest) and os.path.getsize(dest) > 1000:
        print(f"[SKIP] {fname} already exists ({os.path.getsize(dest)/1e6:.2f} MB)", flush=True)
        return
    print(f"[DOWNLOADING] {fname} from {url} ...", flush=True)
    t0 = time.time()
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, context=ctx, timeout=120) as resp, open(dest, "wb") as out:
        while True:
            chunk = resp.read(1024 * 256)
            if not chunk:
                break
            out.write(chunk)
    print(f"  -> Done: {fname} ({os.path.getsize(dest)/1e6:.2f} MB in {time.time()-t0:.1f}s)", flush=True)

download_file("GSE183653_meningioma_tpm.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183653/suppl/GSE183653_meningioma_tpm.csv.gz")
download_file("GSE151921_NormalizedCounts_DESeq_ForGEO.xls.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE151nnn/GSE151921/suppl/GSE151921_NormalizedCounts_DESeq_ForGEO.xls.gz")

print("\n=== Inspect GSE189672_RNAseq_raw_counts.csv.gz ===", flush=True)
df_cnt = pd.read_csv(os.path.join(DATA_DIR, "GSE189672_RNAseq_raw_counts.csv.gz"), nrows=5)
print("Columns (first 15):", list(df_cnt.columns[:15]), "Total cols:", len(df_cnt.columns), flush=True)
print(df_cnt.iloc[:, :8], flush=True)

print("\n=== Inspect GSE183653_meningioma_tpm.csv.gz ===", flush=True)
df_ucsf = pd.read_csv(os.path.join(DATA_DIR, "GSE183653_meningioma_tpm.csv.gz"), nrows=5)
print("Columns (first 15):", list(df_ucsf.columns[:15]), "Total cols:", len(df_ucsf.columns), flush=True)
print(df_ucsf.iloc[:, :8], flush=True)
