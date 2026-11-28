"""
Revision 2026-11-24 Review — Module 6:
Build updated Supplementary_Tables_20261124.xlsx incorporating ALL 7 PI/collaborator review items:
  - TableS1_Cohorts: Exact citations separated per GEO accession (GSE84263 -> Clark et al., 2016;
    GSE91375/91372/92558 -> Harmancı et al., 2017; GSE85132 -> Clark et al., 2016;
    GSE224347 -> Eaton et al., 2024; GSE313693/313694 -> Maas et al., 2026;
    GSE189672/189521 -> Bayley et al., 2022 with Patel et al., 2019 provenance specified).
  - TableS1b_Patient_Specimen_Map: Complete cohort-by-cohort breakdown into Unique Patients,
    Unique Tumors, Specimens/Biopsies, Tissue Sections, and Intra-Group Multi-Assay Patient Overlaps.
  - TableS4d_Forward_Hinge_LOOCV: Out-of-fold forward E[beta | vertebra] linear vs fixed T3 vs
    strictly nested within-fold (N-1) vertebral-knot selection.
  - TableS6f_Baylor58_Ant_BH7: Explicit numerators, denominators, and missing/unclassified counts
    (MenG C: 14/17 [1 Unknown: DCC35] vs 2/37 [3 Unknown: 15-35, 16-51, 20-18]).
  - TableS11d_Spinal_Nested_LOOCV: Strictly nested within-fold (N-1) probe QC, 16-module x context
    selection, and unbiased 391,574-CpG EWAS LOOCV across All NF2/22q (n=42) & Confirmed NF2-mut (n=23).
  - TableS12d/e & TableS14d: Synchronized 'Posterior_Like_Calls' and 'Histologically WHO grade 1 tumors with 1p loss (Clark et al., 2016)'.
"""
from __future__ import annotations

import sys
from pathlib import Path

import openpyxl
from openpyxl.styles import Alignment, Font, PatternFill
import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
SRC_XLSX = ROOT / "Supplementary_Tables_20261123.xlsx"
OUT_XLSX = ROOT / "Supplementary_Tables_20261124.xlsx"
T24 = ROOT / "results/temporal_order_20261124"
REV24 = ROOT / "results/revision_20261124_review"

xls = pd.ExcelFile(SRC_XLSX)
orig_sheets: dict[str, pd.DataFrame] = {sh: pd.read_excel(xls, sheet_name=sh) for sh in xls.sheet_names}

# 1. Re-build clean TableS1_Cohorts with exact separated citations
s1_rows = [
    {
        "Accession_or_Source": "GSE212449",
        "Citation": "Ricklefs et al. (2022)",
        "Modality": "DNA methylation (HM450K + EPIC raw IDATs)",
        "Sample_Size": "65 arrays / 63 unique donor genotypes (42 QC-passing unique NF2/22q patients; 23 confirmed NF2-mut)",
        "Available_Metadata": "Vertebral coordinate from skull base, WHO grade, histology, canal position, recurrence",
        "Role_in_Study": "Primary spinal axial EWAS, exploratory nonlinear/hinge forms, cluster HOX gradients, CNV/purity, locked & nested (N-1) LOOCV vertebral recovery & cross-platform transfer",
    },
    {
        "Accession_or_Source": "GSE189672 / GSE189521 (+ Bayley Box)",
        "Citation": "Bayley et al. (2022); legacy 101-tumor RNA/WES & Type A/B/C framework from Patel et al. (2019)",
        "Modality": "1:1 paired bulk RNA-seq raw counts (GSE189672) + EPIC raw IDATs (GSE189521)",
        "Sample_Size": "110 primary specimens / 108 SNP-unique patients (104 unique cranial + 2 thoracic spinal; 27 confirmed NF2-mut)",
        "Available_Metadata": "Surgical site, consensus MenG A/B/C (Bayley 2022; 10/110 Unknown), Patel RNA_type, WES drivers, 1p/22q, WHO grade, calendar-date Box RFS",
        "Role_in_Study": "Cranial GW RNA-seq DE, GW EWAS, SNP deduplication, 1p/CNV/purity, Clival HOX1-4, Cox RFS, Vinsland zero-shot validation, 3-zone boundary, chr1p dosage benchmark & McNemar event precedence",
    },
    {
        "Accession_or_Source": "GSE84263",
        "Citation": "Clark et al. (2016) (clinical/subsite crosswalk also in Harmancı et al., 2017)",
        "Modality": "Illumina HumanHT-12 v4 expression microarray (GPL10558)",
        "Sample_Size": "121 primary arrays deposited; 96 clinically linked histologically WHO grade 1 patients/tumors (49 forebrain vs 7 posterior fossa + 40 intermediate/other; 25 MN IDs shared with GSE91375)",
        "Available_Metadata": "Granular surgical subsites, driver mutation group, Chr22/Chr1p CNV status (n=35 forebrain CNV-assayed: 6 1p-loss vs 29 intact), WHO grade 1",
        "Role_in_Study": "External orthogonal RNA corroboration, floor-aware nonparametric inference, Vinsland zero-shot cross-platform validation, exploratory subsite boundary & histologically WHO grade 1 with 1p loss dosage benchmark",
    },
    {
        "Accession_or_Source": "GSE91375 (SubSeries of GSE91376)",
        "Citation": "Harmancı et al. (2017)",
        "Modality": "HM450K DNA methylation",
        "Sample_Size": "57 clinically linked patients/tumors (37 forebrain vs 6 posterior fossa + 14 intermediate/spinal/ventricular; 25 MN IDs shared with GSE84263)",
        "Available_Metadata": "Granular surgical subsites, driver mutation group, Chr22/Chr1p status, WHO grade I/II, array batch",
        "Role_in_Study": "External orthogonal DNA methylation regionality, anterior WHO grade II hypermethylation corroboration & exploratory subsite methylation trajectory",
    },
    {
        "Accession_or_Source": "GSE85132 / GSE91372 / GSE92558",
        "Citation": "Clark et al. (2016) [GSE85132]; Harmancı et al. (2017) [GSE91372, GSE92558]",
        "Modality": "Primary tumor & normal dura H3K27ac ChIP-seq super-enhancers (GSE85132, GSE91372) + H3K27me3 ChIP-seq (GSE92558)",
        "Sample_Size": "24 unique H3K27ac tumors (20 GSE85132 + 18 GSE91372 with 14 shared MN IDs) + 2 normal adult dura; 6 H3K27me3 tumors (5 shared with H3K27ac)",
        "Available_Metadata": "Linked by MN patient IDs to surgical subsites, drivers, Chr22/Chr1p status & WHO grade",
        "Role_in_Study": "Observational chromatin occupancy: reciprocal ALX3 (14/18 Ant+MSB vs 0/3 PF) vs HOXB1-4 (2/3 PF vs 0/21) H3K27ac SEs & Polycomb H3K27me3 domains",
    },
    {
        "Accession_or_Source": "HumanMeningesDev (Linnarsson Lab)",
        "Citation": "Vinsland et al. (2026)",
        "Modality": "Normal developing human meninges scRNA-seq reference atlas (.agg.loom)",
        "Sample_Size": "71,657 meningeal fibroblasts across 55 fibroblast clusters (245 total atlas clusters; pure CellType split: 9 forebrain [19,530 cells] vs 4 hindbrain [6,310 cells])",
        "Available_Metadata": "Developmental anatomical region (forebrain/midbrain/hindbrain), meningeal layer topics (Topics 17, 20, 30, 4, 23/28)",
        "Role_in_Study": "Normal developmental positional vs laminar benchmark & frozen 53-gene zero-shot fetal-to-tumor cranial classifier (VinsStat_FC2_t3)",
    },
    {
        "Accession_or_Source": "GSE183653",
        "Citation": "Choudhury et al. (2022)",
        "Modality": "Bulk RNA-seq (TPM)",
        "Sample_Size": "185 newly sequenced UCSF patients/tumors/specimens (no overlap with Magill GSE151921)",
        "Available_Metadata": "DNA methylation group (Merlin-intact, Immune-enriched, Hypermitotic), WHO grades 1-3, explicit NF2 flag (n=64) (surgical site unannotated)",
        "Role_in_Study": "Laminar dural Topic 20/30 depletion across molecular groups, high-grade posterior-like call confounding audit & WHO grade 1-3 stage-onset ordering",
    },
    {
        "Accession_or_Source": "GSE183655",
        "Citation": "Choudhury et al. (2022)",
        "Modality": "scRNA-seq (meningioma & normal adult convexity dura)",
        "Sample_Size": "10 libraries across 6 UCSF patients (8 tumor/BTI + 2 adjacent normal convexity dura libraries; only MSC5-Dura normal benchmark used)",
        "Available_Metadata": "Cell-type/meningeal cluster annotations (MSC5-Dura)",
        "Role_in_Study": "Normal adult human convexity dura ALX3 expression benchmark (MSC5-Dura = 8.61 CPM; tumor cells not pooled)",
    },
    {
        "Accession_or_Source": "GSE224347",
        "Citation": "Eaton et al. (2024)",
        "Modality": "scRNA-seq of inducible wild-type NF2/Merlin rescue xenografts (CH-157MN)",
        "Sample_Size": "1 human malignant meningioma cell line (0 surgical patients) across 12 xenograft scRNA-seq libraries (5 -Dox, 7 +Dox; 35,448 human cells)",
        "Available_Metadata": "Doxycycline rescue arm (-Dox/+Dox), library title prefix (241 vs 287)",
        "Role_in_Study": "Isogenic Merlin rescue test with prefix-stratified exact permutation & 80%-power MDE audit",
    },
    {
        "Accession_or_Source": "GSE313693 (Zenodo 17941488)",
        "Citation": "Maas et al. (2026)",
        "Modality": "snRNA-seq",
        "Sample_Size": "44,266 nuclei across 26 surgical specimens from 21 unique patients (16 single-specimen + 5 longitudinal 2-specimen pairs; 4 specimens shared with GSE313694)",
        "Available_Metadata": "Cell-type annotations, Heidelberg methylation class (ben-1, ben-2, int-A, int-B, mal), WHO grade, longitudinal order (site unannotated)",
        "Role_in_Study": "Single-nucleus HOX1-4 paralog dissociation, index_MC ALX3 quantification, chr1p dosage, 3-stage cascade, McNemar precedence, 5-pair longitudinal & cycling/subclonal tests",
    },
    {
        "Accession_or_Source": "GSE278452",
        "Citation": "Lee et al. (2025)",
        "Modality": "Longitudinal snRNA-seq",
        "Sample_Size": "74,979 annotated nuclei across 14 specimens from 7 unique patients (6 Primary-Recurrent pairs + MEN03-R1->R2; 37,460 cancer & 279 fibroblast nuclei)",
        "Available_Metadata": "Cell-type annotations, resection stage (Primary/Recurrent) (surgical site & WHO grade unannotated in GEO)",
        "Role_in_Study": "Single-nucleus paralog dissociation, per-nucleus ALX3 density, RNA chr22q/chr1p proxies, 7-pair longitudinal evolution & cycling/subclonal tests",
    },
    {
        "Accession_or_Source": "GSE313694 / GSE299374",
        "Citation": "Maas et al. (2026) [GSE313694]; Aggarwal et al. (2026) [GSE299374]",
        "Modality": "10x Genomics Visium spatial transcriptomics",
        "Sample_Size": "44 sections from 39 unique meningiomas (244,805 QC spots): 42 sections / 37 unique tumors in GSE313694 (4 shared with GSE313693) + 2 sections / 2 brain-invasive tumors in GSE299374",
        "Available_Metadata": "Bulk MC & WHO grade in GSE313694 (n=36 classified; site unannotated); brain-invasive interface histology in GSE299374 (N21-202, NP21-104)",
        "Role_in_Study": "Spatial niche colocalization (BH12), N21-202 vs NP21-104 invasive-front illustration, high-grade posterior-like call audit & intratumoral proliferative-hotspot contrasts (BH4)",
    },
    {
        "Accession_or_Source": "GSE151067 / GSE151921",
        "Citation": "Magill et al. (2020)",
        "Modality": "Multiregional spatial biopsy EPIC methylation (GSE151067) + bulk RNA-seq (GSE151921)",
        "Sample_Size": "13 unique patients/tumors (M1-M13): 78 unique intracranial methylation biopsies (79 runs) across 11 tumors (M1, M4-M13) & 76 intracranial RNA biopsies (+1 liver met) across 13 tumors (64 shared biopsy cores)",
        "Available_Metadata": "Tumor ID, biopsy core ID, array run batch (Run1-Run3)",
        "Role_in_Study": "Intratumoral spatial stability (run-adjusted methylation MixedLM ICC & 2,000-bootstrap RNA ICC(1))",
    },
]
df_s1 = pd.DataFrame(s1_rows)

# 2. Build dedicated TableS1b_Patient_Specimen_Map (exact breakdown for Item 2!)
s1b_rows = [
    {
        "Research_Group_Institution": "Hamburg / UKE (Ricklefs group)",
        "Dataset_Accession": "GSE212449",
        "Primary_Reference": "Ricklefs et al. (2022)",
        "Assay_Modality": "Bulk DNA methylation (49 EPIC + 16 HM450K raw IDATs)",
        "Deposited_Records_or_Runs": "65 arrays",
        "Analyzed_Unique_Patients": "42 primary NF2/22q (63 unique genotypes passing QC)",
        "Analyzed_Unique_Tumors": "42 primary NF2/22q (63 unique tumors passing QC)",
        "Analyzed_Specimens_or_Biopsies": "42 specimens (64 QC-passing arrays; SMH13rec QC-fail; SMH06rec duplicate excluded)",
        "Analyzed_Tissue_Sections": "N/A (bulk DNA)",
        "Within_Group_Cross_Assay_or_Repeat_Overlap": "Single-modality cohort. Internal repeat resection SMH06/SMH06rec confirmed genetically identical (59-SNP r=0.982; primary SMH06 retained); SMH05/SMH05rec genetically discordant (r=0.049).",
    },
    {
        "Research_Group_Institution": "Baylor College of Medicine (Patel / Klisch group)",
        "Dataset_Accession": "GSE189672 (RNA-seq) + GSE189521 (EPIC) + Bayley Box",
        "Primary_Reference": "Bayley et al. (2022); Patel et al. (2019)",
        "Assay_Modality": "1:1 paired bulk RNA-seq + EPIC DNA methylation (+ WES in 96/110)",
        "Deposited_Records_or_Runs": "110 RNA-seq libraries + 110 EPIC IDAT pairs",
        "Analyzed_Unique_Patients": "104 cranial + 2 thoracic spinal (108 unique donors total)",
        "Analyzed_Unique_Tumors": "104 cranial + 2 thoracic spinal (109 distinct anatomic tumors; 17-11/17-34 repeat donor)",
        "Analyzed_Specimens_or_Biopsies": "104 cranial + 2 thoracic spinal paired RNA+EPIC specimens",
        "Analyzed_Tissue_Sections": "N/A (bulk tissue)",
        "Within_Group_Cross_Assay_or_Repeat_Overlap": "100% (110/110) exact 1:1 specimen overlap between GSE189672 RNA-seq and GSE189521 EPIC methylation. 101/110 specimens (incl. 29 DCC IDs) were previously profiled in Patel et al. (2019, GSE136661; not analyzed separately). Two 59-SNP donor pairs deduplicated: 17-11 kept over 17-34; 17-08 kept (17-09 intraventricular excluded).",
    },
    {
        "Research_Group_Institution": "Yale School of Medicine (Günel group)",
        "Dataset_Accession": "GSE84263",
        "Primary_Reference": "Clark et al. (2016)",
        "Assay_Modality": "Expression microarray (Illumina GPL10558)",
        "Deposited_Records_or_Runs": "121 primary arrays",
        "Analyzed_Unique_Patients": "96 (clinically linked WHO grade 1)",
        "Analyzed_Unique_Tumors": "96",
        "Analyzed_Specimens_or_Biopsies": "96 specimens",
        "Analyzed_Tissue_Sections": "N/A (bulk RNA)",
        "Within_Group_Cross_Assay_or_Repeat_Overlap": "Across all 4 Yale modalities (133 unique MN patients total): GSE84263 (n=96) shares 25 MN patients with GSE91375 DNAm (n=57), 10 MN patients with H3K27ac ChIP-seq (n=24 unique), and 2 MN patients (MN-105, MN-26) with GSE92558 H3K27me3 (n=6).",
    },
    {
        "Research_Group_Institution": "Yale School of Medicine (Günel group)",
        "Dataset_Accession": "GSE91375 (SubSeries of GSE91376)",
        "Primary_Reference": "Harmancı et al. (2017)",
        "Assay_Modality": "HM450K DNA methylation",
        "Deposited_Records_or_Runs": "57 linked arrays (within GSE91375)",
        "Analyzed_Unique_Patients": "57 (55 intracranial + 2 spinal/ventricular)",
        "Analyzed_Unique_Tumors": "57",
        "Analyzed_Specimens_or_Biopsies": "57 specimens",
        "Analyzed_Tissue_Sections": "N/A (bulk DNA)",
        "Within_Group_Cross_Assay_or_Repeat_Overlap": "Shares 25 MN patients with GSE84263 RNA (n=96), 16 MN patients with H3K27ac ChIP-seq (n=24 unique), and 5 MN patients with GSE92558 H3K27me3 (n=6).",
    },
    {
        "Research_Group_Institution": "Yale School of Medicine (Günel group)",
        "Dataset_Accession": "GSE85132 + GSE91372 (H3K27ac) & GSE92558 (H3K27me3)",
        "Primary_Reference": "Clark et al. (2016) [GSE85132]; Harmancı et al. (2017) [GSE91372, GSE92558]",
        "Assay_Modality": "ChIP-seq (H3K27ac super-enhancers & H3K27me3 domains)",
        "Deposited_Records_or_Runs": "42 H3K27ac BEDs (20+2 dura in GSE85132; 18+2 dura in GSE91372) + 6 H3K27me3 BEDs",
        "Analyzed_Unique_Patients": "24 unique H3K27ac meningioma patients (+2 normal dura) & 6 H3K27me3 patients (25 unique ChIP tumor patients)",
        "Analyzed_Unique_Tumors": "24 H3K27ac (+2 dura) & 6 H3K27me3",
        "Analyzed_Specimens_or_Biopsies": "24 deduplicated H3K27ac tumor specimens (+2 dura) & 6 H3K27me3 specimens",
        "Analyzed_Tissue_Sections": "N/A (bulk ChIP-seq)",
        "Within_Group_Cross_Assay_or_Repeat_Overlap": "14 meningiomas (+both normal dura DURA-1/DURA-2) were deposited in BOTH GSE85132 and GSE91372 and deduplicated to 24 unique tumors; 5 of 6 GSE92558 H3K27me3 tumors (MN-105, MN-171, MN-249, MN-54, MN-97) also have H3K27ac data (only MN-26 is H3K27me3-only).",
    },
    {
        "Research_Group_Institution": "Heidelberg / DKFZ (Sahm / Maas group)",
        "Dataset_Accession": "GSE313693 (Zenodo 17941488)",
        "Primary_Reference": "Maas et al. (2026)",
        "Assay_Modality": "Single-nucleus RNA-seq (44,266 nuclei)",
        "Deposited_Records_or_Runs": "26 snRNA-seq libraries",
        "Analyzed_Unique_Patients": "21 unique patients (18 NF2-lineage index patients)",
        "Analyzed_Unique_Tumors": "26 longitudinal resection tumors (16 single + 5 paired longitudinal patients)",
        "Analyzed_Specimens_or_Biopsies": "26 surgical specimens (21 index + 5 paired recurrences)",
        "Analyzed_Tissue_Sections": "N/A (dissociated nuclei)",
        "Within_Group_Cross_Assay_or_Repeat_Overlap": "Across Maas snRNA-seq + Visium (54 unique patients total): exactly 4 surgical specimens from 4 patients were profiled by BOTH GSE313693 snRNA-seq and GSE313694 Visium (NPQ62Z_tumor1=SC_Cohort_32, MZCK3P_tumor2=SC_Cohort_35, RS58XZ_tumor3=SC_Cohort_39, TLGXWA_tumor2=SC_Cohort_41).",
    },
    {
        "Research_Group_Institution": "Heidelberg / DKFZ (Sahm / Maas group)",
        "Dataset_Accession": "GSE313694",
        "Primary_Reference": "Maas et al. (2026)",
        "Assay_Modality": "10x Visium spatial transcriptomics (FFPE & fresh-frozen)",
        "Deposited_Records_or_Runs": "42 Visium spatial libraries",
        "Analyzed_Unique_Patients": "37 unique patients (36 MC-classified; 34 with >=100 high-confidence SSTR2+ spots)",
        "Analyzed_Unique_Tumors": "37 unique tumors",
        "Analyzed_Specimens_or_Biopsies": "37 surgical specimens",
        "Analyzed_Tissue_Sections": "42 tissue sections (34x1 + SC_Cohort_02 [2] + SC_Cohort_03 [2] + SC_Cohort_47 [4])",
        "Within_Group_Cross_Assay_or_Repeat_Overlap": "Shares 4 matched specimens/patients with GSE313693 snRNA-seq (above); multiple sections per tumor averaged to unique-tumor level prior to group/correlation inference.",
    },
    {
        "Research_Group_Institution": "UCSF (Raleigh / Magill group)",
        "Dataset_Accession": "GSE183653 (bulk RNA) & GSE183655 (scRNA reference)",
        "Primary_Reference": "Choudhury et al. (2022)",
        "Assay_Modality": "Bulk RNA-seq (GSE183653) & scRNA-seq adult dura benchmark (GSE183655)",
        "Deposited_Records_or_Runs": "185 bulk RNA-seq + 10 scRNA-seq libraries (8 tumor/BTI, 2 dura across 6 patients)",
        "Analyzed_Unique_Patients": "185 bulk meningioma patients (+ 2 adjacent dura donors in GSE183655)",
        "Analyzed_Unique_Tumors": "185 meningiomas (GSE183655 tumor cells not analyzed)",
        "Analyzed_Specimens_or_Biopsies": "185 bulk tumor specimens (+ 2 normal convexity dura specimens)",
        "Analyzed_Tissue_Sections": "N/A (bulk / dissociated cells)",
        "Within_Group_Cross_Assay_or_Repeat_Overlap": "GSE183653 (n=185 newly deposited tumors) has 0 overlap with Magill GSE151921 (analyzed separately). GSE183655 Meningioma 1-6 come from the same UCSF series, but only normal convexity dura cluster MSC5-Dura was used as a non-tumor reference.",
    },
    {
        "Research_Group_Institution": "UCSF (Raleigh / Magill group)",
        "Dataset_Accession": "GSE151067 (EPIC) & GSE151921 (RNA-seq)",
        "Primary_Reference": "Magill et al. (2020)",
        "Assay_Modality": "Stereotactically sampled multiregional EPIC methylation + bulk RNA-seq",
        "Deposited_Records_or_Runs": "79 EPIC array runs (Run1-Run3) + 77 RNA-seq libraries",
        "Analyzed_Unique_Patients": "13 unique patients total (11 EPIC [M1, M4-M13]; 13 RNA [M1-M13])",
        "Analyzed_Unique_Tumors": "13 intracranial tumors (11 EPIC; 13 RNA)",
        "Analyzed_Specimens_or_Biopsies": "78 unique intracranial DNAm biopsies & 76 intracranial RNA biopsies (M12-LivMet_2 excluded)",
        "Analyzed_Tissue_Sections": "N/A (stereotactic core biopsies)",
        "Within_Group_Cross_Assay_or_Repeat_Overlap": "All 11 GSE151067 methylation patients/tumors (M1, M4-M13) are a subset of the 13 GSE151921 RNA patients/tumors (M2, M3 are RNA-only), with 64 exact stereotactic biopsy cores assayed by BOTH EPIC methylation and RNA-seq.",
    },
    {
        "Research_Group_Institution": "UCSF (Raleigh group)",
        "Dataset_Accession": "GSE299374 (Visium) & GSE224347 (CH-157MN xenograft scRNA)",
        "Primary_Reference": "Aggarwal et al. (2026) [GSE299374]; Eaton et al. (2024) [GSE224347]",
        "Assay_Modality": "10x Visium brain-invasive sections & inducible Merlin-rescue xenograft scRNA-seq",
        "Deposited_Records_or_Runs": "2 Visium libraries (GSE299374) + 12 xenograft scRNA-seq libraries (GSE224347)",
        "Analyzed_Unique_Patients": "2 surgical patients (N21-202, NP21-104) + 0 patients (1 cell line CH-157MN)",
        "Analyzed_Unique_Tumors": "2 human brain-invasive tumors + 12 xenografts from 1 cell line",
        "Analyzed_Specimens_or_Biopsies": "2 Visium specimens + 12 xenograft libraries (5 -Dox, 7 +Dox)",
        "Analyzed_Tissue_Sections": "2 Visium sections (pooled with 42 GSE313694 sections -> 44 sections / 39 unique tumors)",
        "Within_Group_Cross_Assay_or_Repeat_Overlap": "Distinct prospective spatial/preclinical deposits; no sample overlap with GSE313694 or bulk positional discovery cohorts.",
    },
    {
        "Research_Group_Institution": "Seoul National University Hospital (Lee group)",
        "Dataset_Accession": "GSE278452",
        "Primary_Reference": "Lee et al. (2025)",
        "Assay_Modality": "Longitudinal single-nucleus RNA-seq (74,979 annotated nuclei)",
        "Deposited_Records_or_Runs": "14 snRNA-seq libraries",
        "Analyzed_Unique_Patients": "7 unique patients (MEN01-MEN07)",
        "Analyzed_Unique_Tumors": "14 surgical tumors (6 Primary->Recurrent pairs + MEN03-R1->R2; MEN02/MEN07 multifocal-compatible)",
        "Analyzed_Specimens_or_Biopsies": "14 surgical specimens",
        "Analyzed_Tissue_Sections": "N/A (dissociated nuclei)",
        "Within_Group_Cross_Assay_or_Repeat_Overlap": "Single-modality cohort from an independent institution; zero patient overlap with all other datasets.",
    },
    {
        "Research_Group_Institution": "Karolinska Institutet (Linnarsson / Vinsland group)",
        "Dataset_Accession": "HumanMeningesDev (.agg.loom)",
        "Primary_Reference": "Vinsland et al. (2026)",
        "Assay_Modality": "Normal developing human meninges scRNA-seq atlas",
        "Deposited_Records_or_Runs": "55 integrated meningeal fibroblast clusters (71,657 cells)",
        "Analyzed_Unique_Patients": "Normal fetal reference (non-tumor)",
        "Analyzed_Unique_Tumors": "0 (non-tumor developmental reference)",
        "Analyzed_Specimens_or_Biopsies": "71,657 fibroblast cells (9 forebrain [19,530] vs 4 hindbrain [6,310] pure clusters)",
        "Analyzed_Tissue_Sections": "N/A (scRNA-seq)",
        "Within_Group_Cross_Assay_or_Repeat_Overlap": "Non-tumor developmental reference; zero overlap with all meningioma cohorts.",
    },
]
df_s1b = pd.DataFrame(s1b_rows)
df_s1b.to_csv(REV24 / "TableS1b_Cohort_Patient_Tumor_Specimen_Section_Overlap.csv", index=False)

# 3. Update TableS2_Gene_Sets with Neoplastic HOX1-4
s2 = orig_sheets["TableS2_Gene_Sets"].copy()
col0 = s2.columns[0]
if not s2[col0].astype(str).str.contains("Neoplastic HOX1", case=False, na=False).any():
    new_row = {c: "" for c in s2.columns}
    vals = ["Neoplastic HOX1–4 (non-vascular)", 5, "HOXA2, HOXA3, HOXB2, HOXB3, HOXC4",
            "Neoplastic-enriched cranial/ectopic HOX1–4 paralogs excluding vascular-skewed HOXD3/HOXD1 (Fig. 7a & Fig. 9)"]
    for ci, col_name in enumerate(s2.columns):
        if ci < len(vals):
            new_row[col_name] = vals[ci]
    s2 = pd.concat([s2, pd.DataFrame([new_row])], ignore_index=True)

# 4. Update TableS6f_Baylor58_Ant_BH7 with explicit missing counts & IDs (Item 3)
s6f = orig_sheets["TableS6f_Baylor58_Ant_BH7"].copy()
miss_map = {
    "MenG_C": (1, 3, "4/58 MenG-unclassified in Bayley et al. (1/18 attenuated: DCC35; 3/40 retained: 15-35, 16-51, 20-18)"),
    "Loss1p": (0, 0, "0/58 missing (complete across 18 attenuated & 40 retained)"),
    "NF2_22q": (0, 0, "0/58 missing (complete across 18 attenuated & 40 retained)"),
    "WHO_Grade_II": (0, 0, "0/58 missing (complete across 18 attenuated & 40 retained)"),
    "Recurrence_FU56": (1, 1, "2/58 with 0-day postoperative follow-up excluded (1/18 attenuated, 1/40 retained; n=56 followed)"),
    "CellCycle_Z": (0, 0, "0/58 missing (complete across 18 attenuated & 40 retained)"),
    "MIB1": (0, 1, "1/40 retained missing pathology MIB-1 index (n=57 evaluable)"),
}
s6f["Eroded_Missing_of_18"] = [miss_map.get(str(f), (0, 0, ""))[0] for f in s6f["Feature"]]
s6f["Retained_Missing_of_40"] = [miss_map.get(str(f), (0, 0, ""))[1] for f in s6f["Feature"]]
s6f["Denominator_and_Missingness_Note"] = [miss_map.get(str(f), (0, 0, ""))[2] for f in s6f["Feature"]]

# 5. Load new spinal nested LOOCV & forward hinge tables (Item 1)
s4d = pd.read_csv(REV24 / "Spinal_Forward_Beta_Hinge_Nested_LOOCV.csv", keep_default_na=False)
s11d = pd.read_csv(REV24 / "TableS11d_Spinal_Nested_Selection_LOOCV.csv", keep_default_na=False)

# 6. Update TableS12d, TableS12e, TableS14d terminology & citations (Items 5 & 6)
s12d = orig_sheets["TableS12d_UCSF_Impute_Audit"].copy()
s12d.columns = [c.replace("Posterior_pct", "Posterior_Like_Calls_pct").replace("Posterior_n", "Posterior_Like_Calls_n") for c in s12d.columns]
s12e = orig_sheets["TableS12e_Maas_Impute_Audit"].copy()
s12e.columns = [c.replace("Posterior_pct", "Posterior_Like_Calls_pct").replace("Posterior_n", "Posterior_Like_Calls_n") for c in s12e.columns]

s14d = orig_sheets["TableS14d_Ext_Yale_Maas_1p"].copy()
first_col_14d = s14d.columns[0]
s14d[first_col_14d] = (
    s14d[first_col_14d]
    .astype(str)
    .str.replace("Yale_GSE84263_Microarray (WHO I Forebrain)", "Yale_GSE84263_Clark2016 (Histologically WHO grade 1 forebrain, 1p loss vs intact)", regex=False)
    .str.replace("Maas_GSE313693_Longitudinal_snRNAseq", "Maas_et_al_2026_GSE313693_Longitudinal_snRNAseq", regex=False)
)

# 7. Load TableS15a - TableS15d
s15a = pd.read_csv(T24 / "TableS15a_CrossCohort_Event_Precedence.csv")
s15b = pd.read_csv(T24 / "TableS15b_Stage_Progression_Cascade.csv")
s15c = pd.read_csv(T24 / "TableS15c_Longitudinal_12Pairs_snRNA.csv")
s15d = pd.read_csv(T24 / "TableS15d_Intratumoral_Subclonal_and_Visium_Hotspots.csv")

# Assemble ordered sheets dictionary cleanly
ordered_sheets: dict[str, pd.DataFrame] = {}
for sh in orig_sheets:
    if sh == "TableS1_Cohorts":
        ordered_sheets["TableS1_Cohorts"] = df_s1
        ordered_sheets["TableS1b_Patient_Specimen_Map"] = df_s1b
    elif sh == "TableS2_Gene_Sets":
        ordered_sheets["TableS2_Gene_Sets"] = s2
    elif sh == "TableS4c_Spinal_Nonlinear":
        ordered_sheets[sh] = orig_sheets[sh]
        ordered_sheets["TableS4d_Forward_Hinge_LOOCV"] = s4d
    elif sh == "TableS6f_Baylor58_Ant_BH7":
        ordered_sheets[sh] = s6f
    elif sh == "TableS11c_Spinal_CrossPlat":
        ordered_sheets[sh] = orig_sheets[sh]
        ordered_sheets["TableS11d_Spinal_Nested_LOOCV"] = s11d
    elif sh == "TableS12d_UCSF_Impute_Audit":
        ordered_sheets[sh] = s12d
    elif sh == "TableS12e_Maas_Impute_Audit":
        ordered_sheets[sh] = s12e
    elif sh == "TableS14d_Ext_Yale_Maas_1p":
        ordered_sheets[sh] = s14d
    else:
        ordered_sheets[sh] = orig_sheets[sh]

ordered_sheets["TableS15a_Event_Precedence"] = s15a
ordered_sheets["TableS15b_Stage_Cascade"] = s15b
ordered_sheets["TableS15c_Longitudinal_12Pairs"] = s15c
ordered_sheets["TableS15d_Subclonal_VisiumFoci"] = s15d

for chk_nm in ("TableS1_Cohorts", "TableS1b_Patient_Specimen_Map", "TableS4d_Forward_Hinge_LOOCV",
               "TableS6f_Baylor58_Ant_BH7", "TableS11d_Spinal_Nested_LOOCV",
               "TableS15a_Event_Precedence", "TableS15b_Stage_Cascade",
               "TableS15c_Longitudinal_12Pairs", "TableS15d_Subclonal_VisiumFoci"):
    assert int(ordered_sheets[chk_nm].isna().sum().sum()) == 0, f"Unexpected NaN in {chk_nm}"

with pd.ExcelWriter(OUT_XLSX, engine="openpyxl") as writer:
    for sname, df in ordered_sheets.items():
        df.to_excel(writer, sheet_name=sname[:31], index=False)

wb = openpyxl.load_workbook(OUT_XLSX)
hdr_fill = PatternFill(start_color="0F4D92", end_color="0F4D92", fill_type="solid")
hdr_font = Font(name="Arial", size=10, bold=True, color="FFFFFF")
body_font = Font(name="Arial", size=9.5)
for ws in wb.worksheets:
    ws.freeze_panes = "A2"
    for cell in ws[1]:
        cell.fill = hdr_fill
        cell.font = hdr_font
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    for row in ws.iter_rows(min_row=2):
        for cell in row:
            cell.font = body_font
    for col in ws.columns:
        max_len = max(len(str(c.value or "")) for c in col[:80])
        ws.column_dimensions[col[0].column_letter].width = min(max(max_len + 3, 10), 54)
wb.save(OUT_XLSX)
print(f"Saved {OUT_XLSX} with {len(wb.sheetnames)} sheets ({OUT_XLSX.stat().st_size:,} bytes).", flush=True)
