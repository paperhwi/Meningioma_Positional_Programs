# Meningioma Positional Programs — Reproducible Multi-Omics Analysis Repository

Public reproducible code, supplementary source tables, high-resolution figures, and manuscript files for:

> **Axial *HOX* methylation and focal cranial *ALX3* regionalization define positional programs in meningioma, with beyond-dosage anterior *ALX3* silencing emerging downstream of 1p-loss progression** (`Release: 2026-12-28`)

All analyses use publicly available, de-identified human meningioma and normal developing/adult meningeal multi-omics cohorts; no new participant data were collected and no raw participant-level sequencing or IDAT files are redistributed.

---

## Key Scientific Highlights

1. **Continuous Spinal *HOX* Methylation Gradient & Cluster-Divergent Polarity (`Fig. 1`, `Supplementary Figs. 1–2`)**: Within genetically uniform *NF2*/22q-altered spinal meningiomas (`GSE212449`, *n* = 42; confirmed *NF2*-mutants *n* = 23), 391,574-CpG EWAS is strongly enriched at the four *HOX* clusters (OR = 47.2, *P* = 3.28 × 10⁻¹²⁰). Thoracic `HOX5–8` non-TSS methylation (94 CpGs) declines nonlinearly along caudal vertebral levels (*ρ* = −0.762), while `HOXA5–9`/`HOXC5–9`/`HOXB6–8` (caudally hypomethylating) oppose `HOXD1–10` (caudally hypermethylating).
2. **Focal Cranial Regionalization at Chromosome 1p13.3 (*ALX3*–*UBL4B*–*SLC6A17*) & Reciprocal Chromatin Occupancy (`Figs. 2–3`, `Supplementary Figs. 4–5`)**: Within confirmed *NF2*-mutant cranial meningiomas (`GSE189672`/`GSE189521`), genome-wide differential expression converges exclusively on contiguous `chr 1p13.3` genes (`#1 ALX3`, `#2 UBL4B`, `#3 SLC6A17`) and `TFAP2B` (corroborated in external Yale `GSE84263` [48/49 forebrain vs 0/7 posterior fossa] and `GSE91375`), paired with anterior `H3K27ac` super-enhancer versus posterior `H3K27me3` occupancy (`GSE85132`, `GSE91372`, `GSE92558`).
3. **Orthogonality of Rostrocaudal Positional Identity and Meningeal-Layer Differentiation Proxies (`Figs. 4–5`, `Supplementary Figs. 6–7`)**: Across developing human meningeal fibroblasts (`Vinsland et al., 2026`; 55 clusters / 71,657 cells) and surgical meningiomas (`Baylor`, `UCSF GSE183653`), positional transcription factors track anatomical origin whereas laminar dural/arachnoid proxies (`Topics 17, 20, 30`) lack rostrocaudal gradients and track driver class and recurrence (`Topic 17` univariate RFS HR = 0.539).
4. **Beyond-Dosage Anterior *ALX3* Epigenetic Silencing in Aggressive `MenG C` Meningiomas (`Fig. 6`, `Supplementary Figs. 8–9`)**: Benchmarking against 788 position-independent `chr1p` genes and 44,166 `chr1p` EPIC CpGs shows that passive hemizygous `1p` arm dosage explains ~40–50% of anterior *ALX3* reduction (predominating in `histologically WHO grade 1 tumors with 1p loss` in `GSE84263`, *P* = 0.563), whereas aggressive `MenG C` (82.4% [14/17] vs 5.4% [2/37], OR = 81.7) and WHO grade 2 anterior tumors acquire focal ~11-fold *ALX3* CpG-island hypermethylation (+0.130 vs +0.012, *P* = 4.27 × 10⁻⁴) and paired beyond-dosage RNA suppression (*P* = 4.27 × 10⁻⁴).
5. **Single-Nucleus Vascular-versus-Neoplastic *HOX* Dissociation, Spatial Niches & Multiregional Stability (`Fig. 7`, `Supplementary Fig. 10`)**: Single-nucleus (`GSE313693`, `GSE278452`) and 10x Visium (`44` sections from `39` unique tumors: `GSE313694`, `GSE299374`) atlases separate genuinely neoplastic `HOXC4`/`HOXB2`/`HOXB3`/`HOXA3` from endothelial-skewed `HOXD3`, while stereotactic multiregional biopsies (`GSE151067`, `GSE151921`) confirm high intratumoral stability (*ALX3* ICC = 0.945 DNAm / 0.913 RNA; `HOX5–8` ICC = 0.959).
6. **Forward Spinal LOOCV Recovery, Zero-Shot Fetal-to-Tumor Transfer & High-Grade Imputation Safeguards (`Fig. 8`, `Supplementary Figs. 11–12`)**: Molecular-only LOOCV recovers spinal vertebral level within `MAE = 2.79` vertebrae (`Locked 94-CpG`), `MAE = 2.80` (`Nested 16-module + within-fold QC`), and `MAE = 2.03` (`Nested 391k-EWAS Top-50 RidgeCV`). A frozen 53-gene fetal fibroblast rule (`VinsStat_FC2_t3`, zero tumor refitting) achieves `AUROC = 0.907` (Baylor) and `0.997` (Yale) even after `1p13.3` ablation, whereas WHO grade 3 / `mal` meningiomas surge to `48%–100%` `posterior-like calls` due to forebrain dedifferentiation and ectopic `HOX` reactivation.
7. **Temporal Precedence of Early Molecular Progression Over Late Positional Breakdown (`Fig. 9`, `Supplementary Table 15a–d`)**: Cross-cohort `McNemar` tests, `NF2`-lineage single-nucleus cascades (`ben-1 → int-A/B → mal`), 12 longitudinal paired resections (`GSE313693`, `GSE278452`), `Cycling+ vs Cycling−` single-nucleus controls, and 34-tumor Visium proliferative hotspots place early `chr1p` loss and cell-cycle activation upstream of clone-level *ALX3* silencing and late ectopic `HOXA/B/C` + `HOX9–13` derepression.

---

## Repository Structure

| Path | Contents |
| :--- | :--- |
| [`Meningioma_Position_Manuscript_20261211.docx`](Meningioma_Position_Manuscript_20261211.docx) | Final synchronized manuscript Word document (`Results`, concise `Methods`, `27` `References`, and `21` `Figure legends`; Markdown mirror in [`code/docs/Meningioma_Position_Manuscript_20261211.md`](code/docs/Meningioma_Position_Manuscript_20261211.md)) |
| [`figures/Main_Figures/`](figures/Main_Figures) | Final **Main Figures 1–9** (`2026-12-11` release) in individual `600 dpi` PNG ([`PNG_600dpi/`](figures/Main_Figures/PNG_600dpi)) and LZW-compressed `600 dpi` TIFF ([`TIFF_600dpi/`](figures/Main_Figures/TIFF_600dpi)) formats |
| [`figures/Supplementary_Figures/`](figures/Supplementary_Figures) | Final **Supplementary Figures 1–12** (`2026-12-11` release) in individual `600 dpi` PNG ([`PNG_600dpi/`](figures/Supplementary_Figures/PNG_600dpi)) and LZW-compressed `600 dpi` TIFF ([`TIFF_600dpi/`](figures/Supplementary_Figures/TIFF_600dpi)) formats |
| [`tables/Supplementary_Table_2_20261228.xlsx`](tables/Supplementary_Table_2_20261228.xlsx) | Complete **Supplementary Table 2** workbook (8 sheets + UTF-8 CSV exports in [`tables/Supplementary_Table_2_CSV/`](tables/Supplementary_Table_2_CSV)): all 26 fixed gene sets (incl. canonical neural crest `29g`, Topics `17`/`20`/`30`, `HOX1–4`/`5–8`/`9–13`), frozen `53`-gene fetal classifier (`VinsStat_FC2_t3`), exact `94`-CpG `HOX5–8` non-TSS probe list (`GSE212449`), full anatomical coding dictionary, and per-sample bulk/ChIP (`738` rows) & snRNA/Visium/rescue/atlas (`152` rows) manifests |
| [`tables/Supplementary_Tables_20261126.xlsx`](tables/Supplementary_Tables_20261126.xlsx) | Master 54-sheet Excel supplementary statistics workbook (`Table S1` through `Table S15d`), alongside all 54 machine-readable UTF-8 CSV exports in [`tables/csv_sheets/`](tables/csv_sheets) |
| [`code/`](code) | Modular reproducible R (`4.3.2`) and Python (`3.12+`) scripts organized into stages `01` through `08` (including final `2026-12-11` figure generation and `2026-12-28` Supplementary Table 2 builder), plus [`code/env/`](code/env) lockfiles and [`code/docs/package_20261126_QA.json`](code/docs/package_20261126_QA.json) |
| [`data/`](data) | Public GEO/Zenodo download scripts and cohort/multi-assay patient-overlap manifests ([`TableS1_Cohorts.csv`](data/TableS1_Cohorts.csv), [`TableS1b_Patient_Specimen_Map.csv`](data/TableS1b_Patient_Specimen_Map.csv)); see [`tables/Supplementary_Table_2_CSV/`](tables/Supplementary_Table_2_CSV) for full specimen-level manifests |

---

## Code Modules (`code/`)

- [`code/01_preprocessing_spinal/`](code/01_preprocessing_spinal): Raw IDAT `minfi` (`preprocessNoob`) preprocessing, 59-SNP donor identity verification, spinal `GSE212449` EWAS, and 39-*HOX* four-context slope & polarity models.
- [`code/02_cranial_discovery_chromatin/`](code/02_cranial_discovery_chromatin): Cranial RNA-seq DE & 782,798-CpG EPIC EWAS (`GSE189672`/`GSE189521`), `H3K27ac`/`H3K27me3` ChIP-seq window occupancy (`GSE85132`, `GSE91372`, `GSE92558`), and floor-aware nonparametric Yale validation (`GSE84263`, `GSE91375`).
- [`code/03_clival_meninges_survival/`](code/03_clival_meninges_survival): Clival/foramen-magnum `HOX1–4` endothelial-adjusted models, 29-partition wild-bootstrap `maxT` & Freedman–Lane RDA, developing meninges benchmarking (`Vinsland et al., 2026`), calendar-date Box Cox RFS, and `GSE224347` prefix-stratified exact permutations.
- [`code/04_anterior_alx3_chr1p_dosage/`](code/04_anterior_alx3_chr1p_dosage): Anterior *ALX3* attenuation (`MenG C` BH7 family) and `chr1p` arm-dosage versus locus-specific beyond-dosage RNA/EPIC methylation benchmarking across Baylor, Yale (`GSE84263`, `GSE91375`), and Maas cohorts.
- [`code/05_snrna_spatial_multiregional/`](code/05_snrna_spatial_multiregional): Single-nucleus neoplastic-versus-endothelial *HOX* dissociation (`GSE313693`, `GSE278452`), 10x Visium partial Spearman niche colocalization (`44` sections / `39` unique tumors), and multiregional stereotactic biopsy ICCs (`GSE151067`, `GSE151921`).
- [`code/06_forward_prediction_nested_loocv/`](code/06_forward_prediction_nested_loocv): Spinal LOOCV vertebral prediction—locked `94-CpG` OLS and **strictly nested within-fold (`N − 1`) probe QC, 16-module selection, and 391,574-CpG EWAS** (`01_nested_spinal_loocv_and_hinge.R`)—plus Vinsland zero-shot cranial classification, high-grade `posterior-like calls` confounding audits, and three-zone subsite step-scans.
- [`code/07_temporal_precedence/`](code/07_temporal_precedence): Cross-cohort `McNemar` asymmetric inclusion, `NF2`-lineage stage cascades, 12 longitudinal single-nucleus patient pairs, `Cycling+ vs Cycling−` single-nucleus controls, and Visium top-20% proliferative hotspot analyses.
- [`code/08_figures_tables_manuscript_and_qa/`](code/08_figures_tables_manuscript_and_qa): Figure rendering (`600 dpi` PNG/TIFF, including `09_regenerate_all_who_arabic_figures.py`, `10_regenerate_all_21_figures_polished_20261207.py`, and final `11_regenerate_all_21_figures_final_20261211.py`), complete Supplementary Table 2 generation (`12_build_supplementary_table2_20261228.py`), 54-sheet Excel workbook compilation, manuscript `.docx`/`.md` generation (`build_package_20261126.py`), and independent R–Python cross-language mathematical verification (`08_independent_recheck_all_math.py`).

---

## Reproducing the Analyses

1. **Environment**: Install `R 4.3.2` (Bioconductor `3.18`: `minfi 1.48.0`, `limma`, `edgeR`, `survival`, `splines`, `SeuratObject`, `Matrix`) and `Python 3.12+` (`numpy`, `scipy`, `pandas`, `statsmodels`, `scikit-learn`, `h5py`, `matplotlib`, `Pillow`, `openpyxl`, `python-docx`; see [`code/env/`](code/env)).
2. **Public Inputs**: Download public datasets into your working root (`MENINGIOMA_ROOT`) using the scripts and accession manifests in [`data/`](data).
3. **Execution**: Export `MENINGIOMA_ROOT=/path/to/workspace` (defaults automatically to repository root) and run modules `01` through `08` in order. Run [`code/08_figures_tables_manuscript_and_qa/08_independent_recheck_all_math.py`](code/08_figures_tables_manuscript_and_qa/08_independent_recheck_all_math.py) and [`audit_package_20261126.py`](code/08_figures_tables_manuscript_and_qa/audit_package_20261126.py) to verify exact numerical and cross-document concordance.

---

## Public Datasets Referenced

- **Spinal meningioma DNA methylation**: `GSE212449` (Ricklefs et al., *Acta Neuropathol.* 2022)
- **Paired cranial RNA-seq & EPIC DNA methylation**: `GSE189672`, `GSE189521`, and BCM clinical table (Bayley et al., *Sci. Adv.* 2022; Patel et al., *PNAS* 2019)
- **External multi-assay expression, methylation & ChIP-seq**: `GSE84263`, `GSE85132` (Clark et al., *Nat. Genet.* 2016); `GSE91375`, `GSE91372`, `GSE92558` (Harmancı et al., *Nat. Commun.* 2017)
- **Normal developing human meninges single-cell atlas**: `linnarsson-lab/human-meninges-development` (Vinsland et al., *Nat. Cell Biol.* 2026)
- **Bulk RNA-seq, adult dura scRNA-seq, multiregional biopsies & Merlin-rescue xenografts**: `GSE183653`, `GSE183655` (Choudhury et al., *Nat. Genet.* 2022); `GSE151067`, `GSE151921` (Magill et al., *Nat. Commun.* 2020); `GSE224347` (Eaton et al., *Nat. Commun.* 2024)
- **Longitudinal snRNA-seq & 10x Visium spatial transcriptomics**: `GSE313693` / Zenodo `17941488`, `GSE313694` (Maas et al., *Nat. Genet.* 2026); `GSE278452` (Lee et al., *Nat. Commun.* 2025); `GSE299374` (Aggarwal et al., *Neuro Oncol.* 2026)
