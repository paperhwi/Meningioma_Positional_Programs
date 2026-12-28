# Public Dataset Accessions & Download Scripts

Raw sequencing, array IDAT, Loom, and Seurat RDS files are publicly hosted at NCBI GEO, Zenodo, and author repositories and are not redistributed in this Git repository.

## Included Manifests & Download Scripts

- `TableS1_Cohorts.csv` — Summary of all 12 public cohorts, modalities, sample sizes, and primary citations.
- `TableS1b_Patient_Specimen_Map.csv` — Breakdown of unique patients, unique tumors, surgical specimens/biopsies, tissue sections, and intra-institutional multi-assay overlaps.
- `../tables/Supplementary_Table_2_20261228.xlsx` (and `../tables/Supplementary_Table_2_CSV/`) — Complete gene-set definitions (26 sets), frozen 53-gene fetal classifier, exact 94-CpG `HOX5–8` probe list, anatomical coding dictionary, and full per-sample/GSM manifests (`07_S2f_Sample_Manifest_Bulk.csv`, `08_S2g_Sample_Manifest_SC_Visium.csv`).
- `01_download_data.py` & `01b_download_exact_suppl.py` — Automated retrieval of GEO Series Matrix, RNA-seq count tables, and clinical supplements.
- `download_IDAT.py` — Raw Illumina HM450K/EPIC IDAT retrieval for `GSE212449` and `GSE189521`.
- `download_maas_RDS.py` — Retrieval of `GSE313693` single-nucleus Seurat object (`Zenodo 17941488`).
- `04_download_and_analyze_spatial_visium.py` — Retrieval and QC of `GSE313694` and `GSE299374` 10x Visium spatial sections.
