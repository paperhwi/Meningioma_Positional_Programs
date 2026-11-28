import os
import urllib.request
import ssl
import time

ctx = ssl.create_default_context()
ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE

DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")
os.makedirs(DATA_DIR, exist_ok=True)

FILES_TO_DOWNLOAD = [
    # 1. Baylor Multi-Omics Primary Cohort (GSE189673: GSE189672 RNA-seq + GSE189521 EPIC Methylation, n=110)
    ("GSE189521_Clinical_data.xlsx", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE189nnn/GSE189521/suppl/GSE189521_Clinical_data.xlsx"),
    ("GSE189672_Count_Matrix_110_meningiomas.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE189nnn/GSE189672/suppl/GSE189672_Count_Matrix_110_meningiomas.txt.gz"),
    ("GSE189672_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE189nnn/GSE189672/matrix/GSE189672_series_matrix.txt.gz"),
    
    # 2. UCSF Bulk RNA-seq (GSE183653, n=185) + Choudhury 2022 Nat Genet Supplementary & Source Data
    ("GSE183653_raw_counts.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183653/suppl/GSE183653_raw_counts.csv.gz"),
    ("GSE183653_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183653/matrix/GSE183653_series_matrix.txt.gz"),
    ("Choudhury2022_MOESM4_Tables_S1_S14.xlsx", "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-022-01061-8/MediaObjects/41588_2022_1061_MOESM4_ESM.xlsx"),
    ("Choudhury2022_MOESM9_scRNA_metadata.xlsx", "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-022-01061-8/MediaObjects/41588_2022_1061_MOESM9_ESM.xlsx"),
    ("Choudhury2022_MOESM19_UCSF_clinical_CNV.xlsx", "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-022-01061-8/MediaObjects/41588_2022_1061_MOESM19_ESM.xlsx"),

    # 3. Vinsland et al. 2026 Nat Cell Biol Human Fetal Meninges Reference Atlas
    ("Vinsland2026_MOESM3_TableS1_samples.xlsx", "https://static-content.springer.com/esm/art%3A10.1038%2Fs41556-026-02074-9/MediaObjects/41556_2026_2074_MOESM3_ESM.xlsx"),
    ("Vinsland2026_MOESM4_TableS2_clusters.xlsx", "https://static-content.springer.com/esm/art%3A10.1038%2Fs41556-026-02074-9/MediaObjects/41556_2026_2074_MOESM4_ESM.xlsx"),
    ("Vinsland2026_MOESM9_TableS7_LDA_topics.xlsx", "https://static-content.springer.com/esm/art%3A10.1038%2Fs41556-026-02074-9/MediaObjects/41556_2026_2074_MOESM9_ESM.xlsx"),
    ("HumanMeningesDev_Fibroblasts.agg.loom", "https://storage.googleapis.com/linnarsson-lab-loom/meninges/HumanMeningesDev_Fibroblasts.agg.loom"),

    # 4. UCSF Multiregional Biopsy ITH Cohort (Magill et al. 2020 Nat Commun, GSE151921, n=77 samples from 13 tumors)
    ("GSE151921_Meningioma_RNASeq_counts.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE151nnn/GSE151921/suppl/GSE151921_Meningioma_RNASeq_counts.txt.gz"),
    ("GSE151921_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE151nnn/GSE151921/matrix/GSE151921_series_matrix.txt.gz"),

    # 5. Yale WHO Grade I Genotype-Defined Cohort (Clark et al. 2016 Nat Genet, GSE85133)
    ("GSE85133_series_matrix.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE85nnn/GSE85133/matrix/GSE85133_series_matrix.txt.gz"),

    # 6. UW / Fred Hutch 279-Meningioma Bulk RNA-seq (Thirimanne et al. 2024 Cell Genomics, GSE252291)
    ("GSE252291_UWFHCC_log2tpm_122823.txt.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE252nnn/GSE252291/suppl/GSE252291_UWFHCC_log2tpm_122823.txt.gz"),

    # 7. Single-cell / Single-nuclei RNA-seq Datasets (GSE278452 snRNA-seq n=14; GSE206647 scRNA-seq n=18)
    ("GSE278452_celltype_annotations.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE278nnn/GSE278452/suppl/GSE278452_celltype_annotations.csv.gz"),
    ("GSE278452_qc_metrics_with_metadata.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE278nnn/GSE278452/suppl/GSE278452_qc_metrics_with_metadata.csv.gz"),
    ("GSE278452_features.tsv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE278nnn/GSE278452/suppl/GSE278452_features.tsv.gz"),
    ("GSE278452_barcodes.tsv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE278nnn/GSE278452/suppl/GSE278452_barcodes.tsv.gz"),
    ("GSE278452_matrix.mtx.gz", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE278nnn/GSE278452/suppl/GSE278452_matrix.mtx.gz"),
]

def download_file(fname, url):
    dest = os.path.join(DATA_DIR, fname)
    if os.path.exists(dest) and os.path.getsize(dest) > 1000:
        print(f"[SKIP] {fname} already exists ({os.path.getsize(dest)/1e6:.2f} MB)")
        return
    print(f"[DOWNLOADING] {fname} from {url} ...")
    t0 = time.time()
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (Windows NT 10.0; Win64; x64)"})
    try:
        with urllib.request.urlopen(req, context=ctx, timeout=120) as resp, open(dest, "wb") as out:
            while True:
                chunk = resp.read(1024 * 256)
                if not chunk:
                    break
                out.write(chunk)
        dt = time.time() - t0
        print(f"  -> Done: {fname} ({os.path.getsize(dest)/1e6:.2f} MB in {dt:.1f}s)")
    except Exception as e:
        print(f"  -> ERROR downloading {fname}: {e}")
        if os.path.exists(dest):
            os.remove(dest)

if __name__ == "__main__":
    for fname, url in FILES_TO_DOWNLOAD:
        download_file(fname, url)
