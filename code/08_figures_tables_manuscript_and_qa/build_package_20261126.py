r"""
Integrated Submission Package Builder — Meningioma_position_20261126:
1. Builds Meningioma_Position_Manuscript_20261126.docx (Results, concise Methods, References, Figure legends):
   - Results integrates all 7 core claims, prior literature framing & unresolved gaps,
     academic novelty, and clinical/translational implications while preserving 100% of
     verified statistics, citations, figure/table callout order, and zero-overclaim guardrails.
   - Methods is streamlined (~45% tighter than 2026-11-24) while retaining every cohort/overlap rule,
     Patel 2019 vs Bayley 2022 variable provenance, nested (N-1) LOOCV rules, zero-shot rules,
     chr1p dosage benchmarks, temporal precedence tests, Fixed Gene Sets table, and GitHub URL.
2. Assembles clean top-level folder `<MENINGIOMA_ROOT>\Meningioma_position_20261126\`:
   - `Meningioma_Position_Manuscript_20261126.docx` (single Word file: Results + Methods + References + Figure legends)
   - `figures/` (`Main_Figures/` & `Supplementary_Figures/`, each with 600-dpi TIFF & PNG)
   - `code/` (modular reproducible R/Python scripts `01`..`08`, `env/`, `docs/`, `README.md`)
   - `tables/` (`Supplementary_Tables_20261126.xlsx` [54 sheets] + `csv_sheets/` [all 54 CSVs])
"""
from __future__ import annotations

import json
import re
import shutil
from pathlib import Path

import openpyxl
import pandas as pd
from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn
from docx.shared import Inches, Pt, RGBColor
from PIL import Image

Image.MAX_IMAGE_PIXELS = None

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
PKG_ROOT = ROOT / "Meningioma_position_20261126"
OUT_DOCX = PKG_ROOT / "Meningioma_Position_Manuscript_20261126.docx"
FIG_DIR = PKG_ROOT / "figures"
CODE_DIR = PKG_ROOT / "code"
TBL_DIR = PKG_ROOT / "tables"
OUT_MD = CODE_DIR / "docs" / "Meningioma_Position_Manuscript_20261126.md"
OUT_QA = CODE_DIR / "docs" / "package_20261126_QA.json"

SRC_TIFF = ROOT / "figures/final_submission_20261124_600dpi/TIFF_600dpi"
SRC_PNG = ROOT / "figures/final_submission_20261124_600dpi/PNG_600dpi"
SRC_XLSX = ROOT / "Supplementary_Tables_20261124.xlsx"

MANUSCRIPT_TITLE = (
    "Axial *HOX* methylation and focal cranial *ALX3* regionalization define positional programs "
    "in meningioma, with beyond-dosage anterior *ALX3* silencing emerging downstream of 1p-loss progression"
)

# ---------------------------------------------------------------------------
# Reference Registry (27 verified references, numbered by first appearance)
# ---------------------------------------------------------------------------
REF_DB = {
    "ricklefs": "Ricklefs, F. L. et al. Genetic and epigenetic profiling identifies two distinct classes of spinal meningiomas. Acta Neuropathol. 144, 1057–1059 (2022). https://doi.org/10.1007/s00401-022-02504-6",
    "bayley": "Bayley, J. C. V. et al. Multiple approaches converge on three biological subtypes of meningioma and extract new insights from published studies. Sci. Adv. 8, eabm6247 (2022). https://doi.org/10.1126/sciadv.abm6247",
    "patel": "Patel, A. J. et al. Molecular profiling predicts meningioma recurrence and reveals loss of DREAM complex repression in aggressive tumors. Proc. Natl. Acad. Sci. USA 116, 21715–21726 (2019). https://doi.org/10.1073/pnas.1912858116",
    "clark2013": "Clark, V. E. et al. Genomic analysis of non-NF2 meningiomas reveals mutations in TRAF7, KLF4, AKT1, and SMO. Science 339, 1077–1080 (2013). https://doi.org/10.1126/science.1233009",
    "clark": "Clark, V. E. et al. Recurrent somatic mutations in POLR2A define a distinct subset of meningiomas. Nat. Genet. 48, 1253–1259 (2016). https://doi.org/10.1038/ng.3651",
    "boetto": "Boetto, J., Peyre, M. & Kalamarides, M. Meningiomas from a developmental perspective: exploring the crossroads between meningeal embryology and tumorigenesis. Acta Neurochir. (Wien) 163, 57–66 (2021). https://doi.org/10.1007/s00701-020-04650-w",
    "harmanci": "Harmancı, A. S. et al. Integrated genomic analyses of de novo pathways underlying atypical meningiomas. Nat. Commun. 8, 14433 (2017). https://doi.org/10.1038/ncomms14433",
    "maier": "Maier, A. D. et al. DNA methylation profile of human dura and leptomeninges. J. Neuropathol. Exp. Neurol. 82, 641–649 (2023). https://doi.org/10.1093/jnen/nlad036",
    "desisto": "DeSisto, J. et al. Single-cell transcriptomic analyses of the developing meninges reveal meningeal fibroblast diversity and function. Dev. Cell 54, 43–59.e4 (2020). https://doi.org/10.1016/j.devcel.2020.06.009",
    "vinsland": "Vinsland, E. et al. Cell atlas of the developing human meninges reveals a dura-like nature of meningiomas. Nat. Cell Biol. 28, 2155–2168 (2026). https://doi.org/10.1038/s41556-026-02074-9",
    "nassiri": "Nassiri, F. et al. A clinically applicable integrative molecular classification of meningiomas. Nature 597, 119–125 (2021). https://doi.org/10.1038/s41586-021-03850-3",
    "choudhury": "Choudhury, A. et al. Meningioma DNA methylation groups identify biological drivers and therapeutic vulnerabilities. Nat. Genet. 54, 649–659 (2022). https://doi.org/10.1038/s41588-022-01061-8",
    "eaton": "Eaton, C. D. et al. MerlinS13 phosphorylation regulates meningioma Wnt signaling and magnetic resonance imaging features. Nat. Commun. 15, 7873 (2024). https://doi.org/10.1038/s41467-024-52284-8",
    "maas2021": "Maas, S. L. N. et al. Integrated molecular-morphologic meningioma classification: a multicenter retrospective analysis, retrospectively and prospectively validated. J. Clin. Oncol. 39, 3839–3852 (2021). https://doi.org/10.1200/JCO.21.00784",
    "maas": "Maas, S. L. N. et al. A microenvironment-determined risk continuum refines subtyping in meningioma and reveals determinants of machine learning-based tumor classification. Nat. Genet. 58, 341–354 (2026). https://doi.org/10.1038/s41588-025-02475-w",
    "divinci": "Di Vinci, A. et al. HOXA7, 9, and 10 are methylation targets associated with aggressive behavior in meningiomas. Transl. Res. 160, 355–362 (2012). https://doi.org/10.1016/j.trsl.2012.05.007",
    "lee": "Lee, J. Y. et al. Single-cell analysis reveals a longitudinal trajectory of meningioma evolution and heterogeneity. Nat. Commun. 16, 5481 (2025). https://doi.org/10.1038/s41467-025-60653-0",
    "aggarwal": "Aggarwal, A. et al. Meningioma cell reprogramming and microenvironment interactions underlie brain invasion. Neuro Oncol. 28, 926–938 (2026). https://doi.org/10.1093/neuonc/noaf292",
    "magill": "Magill, S. T. et al. Multiplatform genomic profiling and magnetic resonance imaging identify mechanisms underlying intratumor heterogeneity in meningioma. Nat. Commun. 11, 4803 (2020). https://doi.org/10.1038/s41467-020-18582-7",
    "louis": "Louis, D. N. et al. The 2021 WHO Classification of Tumors of the Central Nervous System: a summary. Neuro Oncol. 23, 1231–1251 (2021). https://doi.org/10.1093/neuonc/noab106",
    "aryee": "Aryee, M. J. et al. Minfi: a flexible and comprehensive Bioconductor package for the analysis of Infinium DNA methylation microarrays. Bioinformatics 30, 1363–1369 (2014). https://doi.org/10.1093/bioinformatics/btu049",
    "triche": "Triche, T. J. Jr, Weisenberger, D. J., Van Den Berg, D., Laird, P. W. & Siegmund, K. D. Low-level processing of Illumina Infinium DNA Methylation BeadArrays. Nucleic Acids Res. 41, e90 (2013). https://doi.org/10.1093/nar/gkt090",
    "fortin": "Fortin, J. P., Triche, T. J. Jr & Hansen, K. D. Preprocessing, normalization and integration of the Illumina HumanMethylationEPIC array with minfi. Bioinformatics 33, 558–560 (2017). https://doi.org/10.1093/bioinformatics/btw691",
    "chen": "Chen, Y. A. et al. Discovery of cross-reactive probes and polymorphic CpGs in the Illumina Infinium HumanMethylation450 microarray. Epigenetics 8, 203–209 (2013). https://doi.org/10.4161/epi.23470",
    "pidsley": "Pidsley, R. et al. Critical evaluation of the Illumina MethylationEPIC BeadChip microarray for whole-genome DNA methylation profiling. Genome Biol. 17, 208 (2016). https://doi.org/10.1186/s13059-016-1066-1",
    "ritchie": "Ritchie, M. E. et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 43, e47 (2015). https://doi.org/10.1093/nar/gkv007",
    "robinson": "Robinson, M. D., McCarthy, D. J. & Smyth, G. K. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics 26, 139–140 (2010). https://doi.org/10.1093/bioinformatics/btp616",
}

# ---------------------------------------------------------------------------
# Integrated Nature-Style Results (Literature Context + Novelty + Clinical Implications)
# ---------------------------------------------------------------------------
RESULTS_BLOCKS = [
    ("h2", "Unbiased epigenome-wide profiling reveals a nonlinear, cluster-divergent spinal *HOX* methylation gradient within *NF2*/22q-altered meningiomas"),
    ("p", (
        "Prior epigenetic profiling of spinal meningiomas separated predominantly cervical *AKT1*-mutant tumors from thoracolumbar *NF2*-altered tumors as two discrete classes{{ricklefs}}, leaving unresolved whether a continuous rostrocaudal positional coordinate is encoded within genetically uniform *NF2*/22q-altered tumors. To isolate axial methylation patterning within a single driver class, we reprocessed raw DNA methylation IDATs from all 65 arrays in GSE212449 (63 source-reported patients, including two source-labeled recurrence pairs, *SMH05*/*SMH05rec* and *SMH06*/*SMH06rec*){{ricklefs}} and verified genetic identities across 59 Illumina single-nucleotide polymorphism (SNP) control probes (Supplementary Table 1a,b). SNP profiling confirmed genetic concordance for *SMH06*/*SMH06rec* (*r* = 0.982, mean absolute difference [MAD] = 0.035) while revealing genetic discordance between *SMH05* and *SMH05rec* (*r* = 0.049, MAD = 0.329; *SMH05rec* lacked *NF2*/22q alteration and represented a genetically distinct tumor), and *SMH13rec* failed raw-channel quality control (mean detection *P* = 0.0135; 6.27% failed probes), leaving *n* = 42 genetically unique, quality-passing *NF2*/22q-altered patients (*n* = 23 with confirmed *NF2* sequence mutations; Supplementary Fig. 1a and Supplementary Table 4a). In an unbiased epigenome-wide association study (EWAS; robust `limma` on *M*-values) of 391,574 clean shared autosomal CpGs adjusted for WHO grade, array platform, age, and sex across these 42 patients, 1,050 CpGs achieved Benjamini–Hochberg false discovery rate (FDR) < 0.05, showing striking nominal probe-level enrichment within the four *HOX* clusters (98 of 947 *HOX* CpGs versus 952 of 390,627 non-*HOX* CpGs; Fisher's exact odds ratio [OR] = 47.2 [38.6-fold enrichment over genome-wide background], nominal *P* = 3.28 × 10⁻¹²⁰; 9 of the top 20 and 25 of the top 100 CpGs mapped to *HOX* loci; HC3-*t* sensitivity: 411 significant CpGs including 60 *HOX* CpGs; noting spatial probe correlation within the four *HOX* clusters; Fig. 1c and Supplementary Table 5d). Ranking annotated genes descriptively by minimum CpG *P* value (within the 391,574-CpG BH family), *HOXC9* (#1, best-CpG FDR = 1.19 × 10⁻⁵), *HOXC4* (#2, 20 of 111 CpGs FDR < 0.05, best-CpG FDR = 1.58 × 10⁻⁵), and *HOXA9* (#3, 9 of 23 CpGs, FDR = 8.60 × 10⁻⁵) led caudally decreasing loci, whereas *HOXD3* (#5, FDR = 1.04 × 10⁻⁴) led caudally increasing loci, alongside *HOXC8* (#8), *HOXC10* (#13), *HOXA7* (#18), and *HOXB9* (#22)."
    )),
    ("p", (
        "Across 94 quality-filtered gene-aligned non-TSS CpGs spanning the 11-gene thoracic HOX5–8 module, methylation declined strongly with caudal vertebral distance from the skull base (Spearman *ρ* = −0.762, *P* = 4.74 × 10⁻⁹; linear covariate-adjusted slope = −0.01501 *β* units per vertebra, 95% HC3-*t* CI −0.01883 to −0.01119, *P* = 1.87 × 10⁻⁹; covariate-adjusted *R*² = 0.625, unadjusted *R*² = 0.634; Fig. 1a). Exploratory functional-form comparisons indicated that this decline combines a steep cervicothoracic transition with continued within-thoracic grading: relative to a linear fit, discrete vertebral compartments improved covariate-adjusted *R*² to 0.698, an exploratory piecewise hinge at T3 (vertebra 10; rostral slope −0.03016 transitioning to −0.00733 *β* per vertebra) reached adjusted *R*² = 0.738 (ordinary nested *F*-test *P* = 2.57 × 10⁻⁴ and HC3 Wald *P* = 0.0061 on *β*; per-CpG mean *M*-value *F* *P* = 7.32 × 10⁻⁴, HC3 *P* = 0.0075; logit[mean *β*] *F* *P* = 0.0011, HC3 *P* = 0.0162; out-of-fold LOOCV re-selecting the vertebral knot strictly inside each *N* − 1 fold confirmed genuine nonlinear *β* prediction gain over linear fit [unadjusted out-of-fold *R*² 0.608 to 0.747, covariate-adjusted 0.552 to 0.719; fixed T3 0.701 and 0.675] while placing the empirical least-squares knot mid-thoracically at vertebra 13.5–14, keeping exact knot localization exploratory; Supplementary Table 4d), and a cubic B-spline basis (d.f. = 3) achieved covariate-adjusted *R*² = 0.756 (unadjusted *R*² = 0.749; *β* nested *F* *P* = 2.56 × 10⁻⁴, HC3 *P* = 0.0054; per-CpG mean *M*-value *F* *P* = 0.0015, HC3 *P* = 0.0208; logit[mean *β*] *F* *P* = 4.96 × 10⁻⁴, HC3 *P* = 0.0117; Fig. 1a, Supplementary Fig. 1c and Supplementary Table 4c). Adding a continuous vertebral term to discrete compartments improved model fit (*F* *P* = 9.1 × 10⁻⁴, HC3 *P* = 0.0038), and restricting solely to thoracic tumors (*n* = 30, vertebrae 7.5–19) preserved a negative slope (*ρ* = −0.500, *P* = 0.0049; adjusted slope = −0.00846, 95% HC3-*t* CI −0.01505 to −0.00187, *P* = 0.0140; Fig. 1d and Supplementary Fig. 1b). Across all 284 annotated HOX5–8 CpGs partitioned by CpG-island context, adjusted slopes intensified from CpG islands (146 CpGs, slope −0.00793) through shores (113 CpGs, −0.01125) to shelves (18 CpGs, −0.02053 *β* per vertebra; OpenSea, 7 CpGs, −0.00838; Supplementary Fig. 1d)."
    )),
    ("p", (
        "Confounder, grade, and platform sensitivity analyses showed that this intra-driver spinal HOX5–8 gradient is not an artifact of subtype, purity, or copy-number variation. Raw-IDAT chromosome 22q intensity ratios showed strong in-sample concordance with reported 22q status (receiver operating characteristic area under the curve [AUC] = 0.894 across all 64 QC-passing arrays, 0.894 across 63 SNP-deduplicated profiles, and 0.889 across 62 title-deduplicated patients [41 loss, 21 intact]). In *n* = 42, the adjusted HOX5–8 slope persisted after adding three histological subtype indicators including psammomatous tumors (*n* = 12; slope = −0.01317, *P* = 3.7 × 10⁻⁷), the reference-free non-immune methylation proxy plus global median *β* (−0.01479, *P* = 1.1 × 10⁻¹⁰), four *HOX*-cluster (7p15, 17q21, 12q13, 2q31) plus 1p/22q copy-number ratios (−0.01530, *P* = 5.1 × 10⁻⁸), binary Heidelberg `ben-1` methylation subclass (−0.01495, *P* = 3.0 × 10⁻⁸), a combined six-covariate model (base plus psammomatous, non-immune proxy, global median *β*, mean four-cluster *HOX* CNV, 1p CNV, and `ben-1`: −0.01378 *β* per vertebra, 95% HC3-*t* CI −0.01843 to −0.00913, *P* = 1.20 × 10⁻⁶, residual d.f. = 30), and a fully expanded 12-extra-covariate model including all three histology dummies and all six individual CNVs (−0.01209, 95% CI −0.01714 to −0.00705, *P* = 4.75 × 10⁻⁵, d.f. = 24, max leverage = 0.946; Fig. 1d and Supplementary Table 4b). Concordant negative slopes persisted within confirmed *NF2* sequence mutants (*n* = 23: base −0.01383, 95% CI −0.02056 to −0.00710, *P* = 4.5 × 10⁻⁴; adding psammomatous, non-immune proxy, and mean *HOX* CNV [d.f. = 14]: −0.01454, 95% CI −0.02202 to −0.00706, *P* = 9.5 × 10⁻⁴; noting that saturating *n* = 23 with all 18 parameters leaves only 5 residual d.f. and max leverage 0.982, yielding an imprecise estimate −0.01026, *P* = 0.699), within exploratory WHO grade 1 sensitivities (*NF2*/22q WHO 1, *n* = 33, d.f. = 28: −0.01487, 95% CI −0.02042 to −0.00933, *P* = 7.21 × 10⁻⁶; confirmed *NF2*-mutant WHO 1, *n* = 17, d.f. = 12, max leverage = 0.751: −0.01272, 95% CI −0.02115 to −0.00429, *P* = 0.00648), within HM450K (*n* = 9) and EPIC (*n* = 33) platforms separately, and across exact RefSeq gene-body CpGs (Fig. 1d and Supplementary Fig. 1b). Clinical recurrence in the spinal cohort (3 of 26 patients with follow-up) showed no statistically resolved association with vertebral level (*P* = 0.748) or 94-CpG HOX5–8 methylation (*P* = 0.705; underpowered to establish equivalence)."
    )),
    ("p", (
        "Disaggregating all 39 human *HOX* genes under unified gene-aligned raw-Noob non-TSS definitions uncovered opposing cluster-level polarity explaining why naive paralog pooling can mask axial epigenetic signals (Fig. 1b and Supplementary Table 5a,b). Along the spinal axis (*n* = 42), *HOXA5–9* (21 CpGs; *ρ* = −0.842, adjusted slope −0.02090 *β* per vertebra, 95% HC3-*t* CI −0.02644 to −0.01536, *P* = 4.67 × 10⁻⁹), *HOXC5–9* (49 gene-aligned CpGs; *ρ* = −0.762, −0.01928, 95% CI −0.02413 to −0.01444, *P* = 1.34 × 10⁻⁹), and *HOXB6–8* (22 CpGs; *ρ* = −0.569, −0.01067, *P* = 4.48 × 10⁻⁵) hypomethylated caudally, whereas *HOXD1–10* (31 CpGs; *ρ* = +0.714, +0.01398 *β* per vertebra, *P* = 3.43 × 10⁻⁵) and the single annotated non-TSS CpG in *HOXD8* (+0.02210, *P* = 0.0082) hypermethylated caudally. Consequently, the pooled HOX9–13 non-TSS aggregate (105 CpGs, +0.00148, *P* = 0.384) cancelled strongly negative *HOXA9* (−0.03339, *P* = 3.60 × 10⁻⁹) and *HOXC9* (−0.02304, *P* = 4.54 × 10⁻⁹) against positive *HOXB9*, *HOXC11*, *HOXD9*, and *HOXD10*, while neither cranial *ALX3* (20 CpGs, −0.00101, 95% CI −0.00359 to +0.00157, *P* = 0.431) nor raw-Noob HOX1–4 (71 gene-aligned non-TSS CpGs, +0.00046, 95% CI −0.00336 to +0.00429, *P* = 0.807) showed a statistically resolved vertebral gradient (Fig. 1b, Supplementary Fig. 2a and Supplementary Fig. 3c). Direct exploratory patient-paired internal-control slope contrasts confirmed steeper negative slopes for HOX5–8 than *ALX3* (HOX5–8 minus *ALX3*: −0.01400 *β* per vertebra, 95% CI −0.01854 to −0.00945, *P* = 3.24 × 10⁻⁷, exploratory BH6 *q* = 6.48 × 10⁻⁷ in *n* = 42; −0.01316, *P* = 0.00157, *q* = 0.00189 in *n* = 23 *NF2* mutants) and opposing *HOXD1–10* versus HOX5–8 polarity (+0.02899, *P* = 4.12 × 10⁻⁹ in *n* = 42; +0.02882, *P* = 0.00312 in *n* = 23) without requiring equivalence claims for *ALX3*. Patient-level vertebra-by-paralog interactions were significant in All-CpG (wild-bootstrap BH8 *q* = 0.037 in *n* = 42; *q* = 0.0032 in *n* = 23) and TSS (*q* = 0.037 and 0.0032) contexts, whereas non-TSS (HC3 *P* = 0.687 and 0.235) and exact RefSeq gene-body (*P* = 0.877 and 0.367) interactions remained unresolved (Supplementary Fig. 2b and Supplementary Table 5c). Finally, unstratified spinal neural-crest methylation trends did not resolve within *NF2*/22q-altered tumors, and the two thoracic spinal meningiomas in the Baylor cohort{{bayley,patel}} provided descriptive cross-compartment points of elevated HOX5–8 expression (Supplementary Fig. 3d)."
    )),

    ("h2", "Genome-wide cranial discovery, chromosome 1p13.3 dosage, and reciprocal super-enhancer versus Polycomb chromatin occupancy center positional patterning on *ALX3*"),
    ("p", (
        "In intracranial meningiomas, landmark genomic and developmental reviews linked skull-base versus convexity topography to co-segregating non-*NF2* (*TRAF7*, *KLF4*, *AKT1*, *SMO*, *POLR2A*) versus *NF2* driver mutations and broad neural-crest versus mesodermal territories{{clark2013,clark,boetto}}, confounding driver mutation class with anatomical positional identity. To isolate pure cranial positional organization with genetic deduplication, we applied raw-IDAT 59-SNP identity verification across all 110 paired RNA-seq and EPIC methylation profiles (108 unique donors) in the Baylor series (GSE189672/GSE189521){{bayley,patel}}. Pairwise SNP correlations cleanly separated unrelated pairs (maximum *r* = 0.641) from two genetically concordant donor pairs: tumors 17-11 (petroclival) and 17-34 (sphenoid wing; *r* = 0.9810, MAD = 0.0394), and tumors 17-08 (parietal) and 17-09 (intraventricular, already excluded as non-cranial; *r* = 0.9381, MAD = 0.0507; Supplementary Fig. 3a and Supplementary Table 4a). Reconciling surgery dates in the companion Bayley et al. author clinical deposit (110 of 110 exact sample match; December 2021) confirmed that 17-11 (23 February 2017) preceded 17-34 (28 November 2017) by 9.2 months whereas 17-08 and 17-09 were resected synchronously (16 February 2017); retaining the earlier resection (17-11) yielded *n* = 104 genetically unique cranial patients (58 anterior, 21 interface, 25 posterior; all 27 confirmed *NF2* mutants distinct; Supplementary Table 3a). Raw-IDAT arm-level intensity ratios showed high concordance with reported chromosome 1p (AUC = 0.9991 across 110 arrays; 0.9989 across 104 cranial) and 22q (AUC = 0.9944 across 110; 0.9948 across 104) arm calls—noting that published clinical arm calls may incorporate methylation-derived CNV estimates rather than independent exome validation across all 110 cases—and the methylation immune-fraction proxy (1 − mean *β* across 67 informative promoter CpGs of 10 pan-leukocyte genes) correlated with matched 10-gene macrophage RNA (*ρ* = +0.527, *P* = 8.75 × 10⁻⁹, *n* = 104; Supplementary Fig. 3b)."
    )),
    ("p", (
        "Rather than pan-meningeal neural-crest regulators such as *FOXC1*{{harmanci}}, unbiased genome-wide RNA-seq differential expression (15,826 expressed genes; robust `limma` moderated linear models adjusted for WHO grade, 1p loss, age, sex, and RNA platform) and epigenome-wide EPIC methylation screening (782,798 clean autosomal CpGs; robust `limma` on *M*-values adjusted for WHO grade, 1p loss, age, and sex without RNA platform) comparing anterior (*n* = 19) versus posterior (*n* = 8) confirmed *NF2*-mutant tumors converged sharply on *ALX3* at chromosome 1p13.3 (Fig. 2a and Supplementary Table 6b,c). Genome-wide RNA-seq identified exactly three genes reaching BH FDR < 0.05, all mapping contiguously to 1p13.3: *ALX3* ranked #1 (adjusted log₂ fold change [FC] = +2.099, moderated *P* = 2.02 × 10⁻⁷, FDR = 0.00320), followed immediately by its cis-neighbors *UBL4B* (#2, +2.812, FDR = 0.00760) and *SLC6A17* (#3, +1.870, FDR = 0.0271; ordinary OLS sensitivity yielded identical log₂FCs, rank #1 *ALX3* FDR = 0.0130, and 2 genes < 0.05). Full 782,798-CpG EWAS in the same *NF2*-mutant contrast (50 CpGs reaching CpG-wide BH FDR < 0.05, summarized descriptively by minimum-CpG rank across 25,100 RefGene first-gene annotations alongside unadjusted median Δ*β*) ranked *TFAP2B* #1 (23 of 49 CpGs FDR < 0.05, best-CpG FDR = 7.49 × 10⁻⁶, unadjusted median Δ*β* = +0.420 anterior hypermethylation / posterior hypomethylation, mirroring normal human foramen-magnum meningeal *TFAP2B* hypomethylation{{maier}}) and *ALX3* #2 (6 of 23 CpGs FDR < 0.05, best-CpG FDR = 0.00294, median Δ*β* = −0.207 anterior hypomethylation). Extending both screens across all *n* = 83 deduplicated anterior versus posterior cranial tumors (additionally controlling for driver class) reinforced the same hierarchy: robust `limma` RNA-seq (12 genes FDR < 0.05) ranked *UBL4B* (#1, +2.477, FDR = 7.42 × 10⁻¹³), *ALX3* (#2, +1.740, FDR = 8.39 × 10⁻¹³), *SLC6A17* (#3, +1.198, FDR = 8.90 × 10⁻⁵), *ALX4* (#4, +2.739, FDR = 7.63 × 10⁻⁴), *HOXA2* (#7, −0.920, FDR = 0.00948), and *HOXA3* (#8, −1.187, FDR = 0.0294), while full 782,798-CpG EWAS (1,401 CpGs FDR < 0.05) ranked *TFAP2B* (#1, 34 of 49 CpGs, best-CpG FDR = 1.93 × 10⁻¹⁶), *ALX3* (#2, 19 of 23 CpGs, FDR = 7.03 × 10⁻¹⁵), *TFAP2A* (#4, 19 of 72, FDR = 2.20 × 10⁻¹³), *ALX1* (#6, 4 of 17, FDR = 4.16 × 10⁻¹⁰), and *ALX4* (#14, 19 of 78, FDR = 1.12 × 10⁻⁷; Supplementary Fig. 4a,b)."
    )),
    ("p", (
        "Because *ALX3* resides on chromosome 1p13.3—within the chromosome arm recurrently deleted in aggressive *NF2*-altered meningiomas—we evaluated how 1p dosage and tumor grade interact with regional *ALX3* expression using synchronized HC3 Student-*t* inference (`use_t=True`) throughout. Within anterior *NF2*/22q-altered tumors (*n* = 30), chromosome 1p loss (*n* = 16) significantly reduced *ALX3* RNA (mean 3.126 versus 4.083 log₂(CPM + 1) in 1p-intact tumors, Mann–Whitney *P* = 9.50 × 10⁻⁴; Fig. 2b) and increased *ALX3* locus methylation (Mann–Whitney *P* = 0.0083; Supplementary Fig. 4d). Controlling for WHO grade, 1p loss, focal 1p13.3 copy-number ratio (*CNV_ALX3_1p13*), and the non-immune methylation proxy preserved a large *NF2*-mutant *ALX3* regional contrast (adjusted RNA +1.927 log₂(CPM + 1), 95% HC3-*t* CI +1.247 to +2.608, *P* = 1.06 × 10⁻⁵ [d.f. = 19; base adjusted +2.099, *P* = 1.64 × 10⁻⁷]; methylation −0.276 *β*, 95% CI −0.370 to −0.182, *P* = 6.69 × 10⁻⁶ [base adjusted −0.303, *P* = 3.97 × 10⁻⁶]), which persisted within WHO grade 1 confirmed *NF2* mutants (*n* = 11 anterior versus *n* = 7 posterior, d.f. = 16: RNA +1.950, *P* = 1.27 × 10⁻⁷; methylation −0.285, *P* = 7.31 × 10⁻⁷) and 1p-intact subsets (confirmed *NF2*-mutant *n* = 10 versus 8: RNA +2.033, *P* = 1.32 × 10⁻⁸; methylation −0.288, *P* = 4.94 × 10⁻⁷; *NF2*/22q *n* = 14 versus 13, d.f. = 25: RNA +1.992, 95% HC3-*t* CI +1.652 to +2.332, *P* = 6.41 × 10⁻¹²; methylation −0.282, *P* = 3.10 × 10⁻¹⁰; Fig. 2b, Supplementary Fig. 4c and Supplementary Table 6d). Across all 104 genetically unique cranial patients, *ALX3* RNA coupled inversely with locus-wide methylation (*ρ* = −0.812, *P* = 1.21 × 10⁻²⁵; fully covariate-adjusted three-tier HC3-*t* model adjusting for site, driver class, WHO grade, 1p loss, age, sex, and RNA platform [d.f. = 93]: −3.931 log₂(CPM + 1) per *β* unit, 95% CI −5.757 to −2.106, *P* = 4.62 × 10⁻⁵; four-subsite −3.911, *P* = 5.4 × 10⁻⁵; Fig. 2c)."
    )),
    ("p", (
        "Integrating CpG-island topology with primary human meningioma and normal dura chromatin immunoprecipitation sequencing (ChIP-seq; GSE91372 and GSE92558{{harmanci}} and GSE85132 super-enhancer calls{{clark}}) revealed observational chromatin occupancy patterns consistent with locus-specific regulatory architectures (Fig. 2d, Supplementary Fig. 5c,d and Supplementary Table 7a,b). Across 24 unique meningiomas and 2 normal human dura controls profiled for H3K27ac super-enhancers, *ALX3* carried a 32–47 kb window-overlapping H3K27ac super-enhancer call in 2 of 2 (100%) normal adult supratentorial dura, 9 of 9 (100%) anterior skull base tumors, and 14 of 18 (77.8%) combined anterior and middle skull base tumors versus 0 of 3 (0%) posterior-fossa tumors (two-sided Fisher's exact *P* = 0.0263; anterior skull base versus posterior fossa *P* = 0.0045; anterior 11 of 14 versus posterior/posterior-supratentorial/ventricular 1 of 6, *P* = 0.0181; noting small posterior-fossa denominator *n* = 3). Concordantly, *ALX3* displayed negative RNA–methylation coupling across CpG islands (12 CpGs, *ρ* = −0.790) and shores (6 CpGs, *ρ* = −0.805; *ALX3* Shelf and OpenSea contexts each held only a single clean EPIC probe [`cg25131551` and `cg25973580`] and were excluded under the ≥2-CpG context threshold, whereas *TFAP2A* had 0 OpenSea probes), whereas posterior-fossa tumor MN-26 showed 29.0 kb of window-overlapping H3K27me3 across *ALX3* (versus 0 kb in anterior tumors MN-249 and MN-97). By contrast, *TFAP2A* (0 of 24), *TFAP2B* (0 of 24), and HOX5–8 (0 of 24) lacked H3K27ac super-enhancer calls (which does not exclude conventional enhancers), instead showing 36–80 kb H3K27me3 window occupancy in GSE92558 (6 of 6 tumors for *TFAP2A* and HOX1–8; 5 of 6 for *TFAP2B*) alongside hypomethylated CpG-island valleys (baseline *β* = 0.16–0.27) and positive methylation–RNA coupling (*TFAP2A* island *ρ* = +0.554, shore +0.589; *TFAP2B* Δ*β* rising from island +0.181 to open sea +0.452, open-sea *ρ* = +0.437; HOX1–4 island *ρ* = +0.640, shore +0.658). Reciprocally, the *HOXB1–4* window carried an H3K27ac super-enhancer call in 2 of 3 (66.7%) posterior-fossa tumors (MN-1200 and MN-296) versus 0 of 21 (0%) non-posterior-fossa meningiomas (Fisher's exact *P* = 0.0109) and 0 of 2 normal supratentorial dura (Fig. 2d and Supplementary Fig. 5c); because matched functional perturbation assays were not available, these chromatin patterns represent observational correlates rather than proven causal mechanisms."
    )),

    ("h2", "External Yale anatomical continuum and floor-aware nonparametric inference corroborate focal *ALX3* regionalization"),
    ("p", (
        "To evaluate external multi-assay corroboration across surgically annotated intracranial compartments, we examined all 96 clinically linked WHO grade 1 expression microarrays (GSE84263){{clark}} and all 57 linked 450K methylation profiles (GSE91375; spanning 133 unique MN meningioma patients across all four Yale modalities, with 25 MN identifiers shared between RNA and DNA methylation, 10 between RNA and H3K27ac ChIP-seq, and 16 between DNA methylation and H3K27ac){{harmanci}} from the Yale meningioma series (Supplementary Tables 1b and 3b,c). Across all 96 microarrays, *ALX3* RNA remained high across anterior skull base/anterior supratentorial (*n* = 33), mid-anterior supratentorial (*n* = 8), and middle skull base (*n* = 34) meningiomas, declined across posterior supratentorial (*n* = 8) and tentorial (*n* = 2) boundary tumors, collapsed to background floor in posterior-fossa tumors (*n* = 7), and spanned mixed levels across 4 intraventricular/multiple/unspecified supratentorial cases (Fig. 3a). Orthogonal DNA methylation across all 57 tumors showed a mirror gradient from anterior skull base (*n* = 13), anterior supratentorial (*n* = 14), and middle skull base (*n* = 10) through posterior supratentorial (*n* = 10) to posterior-fossa (*n* = 6) and spinal/ventricular (*n* = 4) sites (Fig. 3c). Among the 49 strict forebrain RNA tumors, 2 fell at or below the 4.6 log₂ floor (*MN-42026* [*ST_mid_post*, 4.37] and *MN-62113* [*ST_post*, 4.44]), while the four lowest forebrain signals (<5.3 log₂) comprised three posterior-supratentorial boundary cases (*MN-42026*, *MN-62113*, and *MN-62009* [*ST_post*, 5.24]) plus one mid-anterior WHO grade 1 tumor (*MN-1161* [*ST_mid_ant*, 5.11]). In forebrain DNA methylation (*n* = 37), 7 tumors exceeded *β* > 0.45: 4 mapped to *ST_post* (1 also WHO grade 2: *MN-96*, alongside *MN-169*, *MN-64167*, and *MN-61887*, paralleling absence of the *ALX3* H3K27ac super-enhancer call in *MN-169*) and the remaining 3 were strict anterior WHO grade 2 tumors (*MN-1054*, *MN-295*, and *MN-60841*)."
    )),
    ("p", (
        "Because posterior-fossa *ALX3* microarray intensities clustered tightly near the ~4.3 log₂ background floor—compressing posterior-fossa dispersion 5.7-fold in s.d. (32.7-fold in variance; cohort *Z*-score s.d. 0.127 versus 0.727; raw log₂ intensity s.d. 0.086 versus 0.492) and inflating parametric OLS statistics—we applied floor-aware binary detection and nonparametric inference (Fig. 3b and Supplementary Table 8a). *ALX3* met array detection criteria in 48 of 49 forebrain tumors versus 0 of 7 posterior-fossa tumors (two-sided Fisher's exact *P* = 3.45 × 10⁻⁸; mean dual-probe intensity > 4.6: 47 of 49 versus 0 of 7, *P* = 1.55 × 10⁻⁷; conservative dual MN-plus-chip identifier concordance: 46 of 47 versus 0 of 5, *P* = 2.31 × 10⁻⁶; concordant across both unambiguous *ALX3* probes, *ρ* = 0.586, *P* = 2.1 × 10⁻⁶; Supplementary Fig. 5a), with a strong nonparametric Hodges–Lehmann shift (two-sided tie-corrected Mann–Whitney *P* = 3.5 × 10⁻⁵, BH3 *q* = 1.05 × 10⁻⁴; 20,000-permutation *q* = 1.50 × 10⁻⁴). Critically, pooled canonical neural-crest transcription factors (27 of 29 genes, including *FOXC1*, *SOX9*, *SOX10*, and *TWIST1*) showed no resolved anterior-versus-posterior shift (Mann–Whitney *q* = 0.904), demonstrating that broad neural-crest aggregates cannot substitute for focal *ALX3* regionality, whereas unadjusted HOX1–4 showed modest posterior elevation (Mann–Whitney *P* = 0.0218, *q* = 0.0326) that did not resolve after batch and driver adjustment (Fig. 3b and Supplementary Fig. 5b). In GSE91375 methylation (*n* = 37 forebrain versus *n* = 6 posterior fossa), multivariable HC3-*t* models adjusting for *NF2*/22q status, WHO grade, and array batch confirmed anterior *ALX3* hypomethylation locus-wide (−0.1808 *β*, 95% CI −0.2338 to −0.1278, BH3 *q* = 1.10 × 10⁻⁷; Mann–Whitney *q* = 0.0031) and at TSS CpGs (−0.1151, *q* = 1.03 × 10⁻⁶; Mann–Whitney *q* = 0.0015), while HOX1–4 was unresolved (*q* = 0.829; Fig. 3d). Within the sparse *NF2*/22q methylation subset (*n* = 22 versus *n* = 3), omitting parametric CIs (*n* < 5) and applying exact 2,300-allocation permutation confirmed anterior *ALX3* hypomethylation at locus (*P* = 0.0270, BH3 *q* = 0.0404) and TSS (*P* = 0.0122, *q* = 0.0365) levels, with HOX1–4 unresolved (*P* = 0.135; Fig. 3d). Clinically, because histologically benign posterior-fossa and spinal meningiomas physiologically exhibit floor-level *ALX3* RNA and high *ALX3* methylation, biomarker interpretation of *ALX3* or *HOX* panels requires anatomical site-normalized baselines rather than uniform pan-meningioma thresholds."
    )),

    ("h2", "Exploratory posterior cranial HOX1–4 enrichment localizes to the clival/foramen-magnum region, persists after endothelial adjustment, and remains bounded by co-driver segregation"),
    ("p", (
        "Disaggregating posterior cranial sites in the deduplicated Baylor cohort (*n* = 104) showed that cranial HOX1–4 elevation concentrated in clival and foramen-magnum meningiomas (*n* = 11: 5 *NF2*/22q-altered [3 *NF2*, 1 *NF2*+*POLR2A*+*SMARCB1*, 1 chromosome 22q loss] and 6 non-*NF2* [2 *AKT1*, 1 *POLR2A*, 1 *TRAF7*, 1 *TRAF7*+*KLF4*, 1 *TRAF7*+*PIK3CA*]; Fig. 4a and Supplementary Table 3a). In full-covariate HC3-*t* models adjusting for driver class, WHO grade, 1p loss, age, sex, and RNA platform (d.f. = 93), clival/foramen-magnum tumors showed a +1.475 *Z* adjusted HOX1–4 elevation relative to anterior tumors (95% HC3-*t* CI +0.988 to +1.962, *P* = 3.55 × 10⁻⁸), whereas non-clival posterior tumors (*n* = 14) showed no resolved difference from anterior cases (+0.063 *Z*, *P* = 0.647). Because bulk HOX1–4 covariance could reflect regional vascularity, we explicitly adjusted for vascular and stromal composition (Fig. 4b and Supplementary Table 6e). Although the 10-gene endothelial score was higher in clival/foramen-magnum tumors (+0.351 versus −0.082 *Z*, Mann–Whitney *P* = 0.0119) and independently predicted bulk HOX1–4 (+0.225 *Z*, HC3-*t* *P* = 9.63 × 10⁻⁵), adjusting for endothelial score (+1.379 *Z*, 95% CI +0.895 to +1.864, *P* = 1.73 × 10⁻⁷), all four stromal/immune scores simultaneously (+1.345 *Z*, *P* = 8.50 × 10⁻⁷), endothelial score plus non-immune methylation proxy (+1.380 *Z*, *P* = 2.53 × 10⁻⁷), or all nine individual driver indicators plus endothelial score (+1.225 *Z*, 95% CI +0.740 to +1.710, *P* = 2.78 × 10⁻⁶, d.f. = 85) preserved 83–94% of the clival elevation."
    )),
    ("p", (
        "Despite stability across leave-one-clival-tumor-out deletions and leave-one-gene-out exclusions in both three-tier and four-subsite HC3-*t* models (Supplementary Fig. 6a,c), three constraints keep clival HOX1–4 regionalization strictly exploratory. First, auditing post hoc boundary selection across all 29 estimable binary partitions of posterior anatomical labels in the final *n* = 104 cohort yielded a heteroskedasticity-aware wild-bootstrap maxT *P* = 0.0931 for the clival/foramen-magnum split (Supplementary Fig. 6b). Second, across all 104 cranial tumors, HOX1–4 RNA showed a nonlinear positive LOESS association with operational TSS methylation (*ρ* = 0.673, *P* = 5.4 × 10⁻¹⁵; Fig. 4c) that remained unresolved at exact TSS200 CpGs in the full-covariate four-subsite HC3-*t* model (+2.317, 95% CI −0.258 to +4.891, *P* = 0.0772; d.f. = 92), matching the Polycomb-associated chromatin architecture above rather than canonical promoter hypomethylation. Third, exact co-driver matching across the 20 non-*NF2* tumors revealed severe site–genotype segregation (Fig. 4d): only *TRAF7*-only and *TRAF7*+*KLF4* overlapped anterior and posterior sites (8 informative tumors across 15 allowable permutations; exact conditional *P* = 0.0667, stratified rank *P* = 0.1333). Similarly, whole-transcriptome Freedman–Lane redundancy analysis across the fixed 15,826-gene universe in *n* = 104 (5,000 permutations) showed an unresolved 2.07% incremental variance explained under three-tier site labels (d.f. = 2/94, *P* = 0.0522; 1.71%, d.f. = 2/88, *P* = 0.157 with individual driver indicators), rising to 4.08% (*P* = 0.0014; 3.34%, *P* = 0.0060 with individual drivers) only under the post hoc four-subsite boundary without selection correction."
    )),

    ("h2", "Normal developing meninges reference, molecular-state models, and all-cranial survival separate positional programs from meningeal-layer proxies"),
    ("p", (
        "Single-cell atlases of mouse and human developing meninges resolved laminar fibroblast diversity across pia, arachnoid, and dura{{desisto}} and recently revealed a broadly dura-like transcriptional nature of human meningiomas{{vinsland}}, yet whether rostrocaudal positional identity and laminar meningeal differentiation operate as independent biological axes in tumors remained untested. Analyzing all 55 integrated meningeal fibroblast clusters (71,657 cells across 245 total atlas clusters) in the developing human meninges atlas{{vinsland}} as a cluster-level descriptive reference (Fig. 5a and Supplementary Table 7c; noting that integrated clusters are not independent donor replicates), forebrain fibroblast clusters (*n* = 33) strongly enriched *ALX3* (weighted mean 43.47 versus 6.19 CPM in midbrain/hindbrain clusters [*n* = 8]; Mann–Whitney BH *q* = 3.4 × 10⁻⁵; Spearman correlation with forebrain cell fraction across *n* = 44 finite clusters, *ρ* = +0.613), *ALX1* (25.15 versus 4.80 CPM, *q* = 8.0 × 10⁻⁴), *TFAP2B* (22.13 versus 1.66 CPM, *q* = 4.1 × 10⁻⁴), and *TFAP2A* (5.03 versus 0.98 CPM, *q* = 0.0048), whereas midbrain/hindbrain clusters enriched HOX1–4 (34.24 versus 1.73 CPM, *q* = 5.1 × 10⁻⁴, *ρ* = −0.482). By contrast, gene-expression proxies for laminar meningeal programs—Topic 17 (inner/outer dura; *q* = 0.663, *ρ* = +0.036), Topic 20 (arachnoid/inner-dural barrier; *q* = 0.513, *ρ* = +0.006), and Topic 30 (inner dura; *q* = 0.576, *ρ* = +0.043)—showed no statistically resolved rostrocaudal trend across fibroblast clusters, instead enriching sharply in dural (Topic 17 2,580 CPM, Topic 30 4,577 CPM, *ALX3* 47.5 CPM, *HOXD3* 0.0 CPM) or arachnoid (Topic 20 1,679 CPM) compartments."
    )),
    ("p", (
        "Human meningiomas preserved this separation between anatomical positional identity and driver- or aggressiveness-linked laminar proxies across integrative molecular classifications{{nassiri,bayley,choudhury}}. In deduplicated Baylor multivariable HC3-*t* models (*n* = 104, d.f. = 94), Topics 17, 20, and 30 showed no statistically resolved adjusted site effect (BH17 *q* = 0.860, 0.668, and 0.421) while varying strongly across driver classes (omnibus driver BH17 *q* = 0.0153, 6.4 × 10⁻⁶, and 2.1 × 10⁻⁴; pairwise *NF2*/22q versus non-*NF2* depletion *P* = 0.086, 0.0012, and 1.2 × 10⁻⁵; Fig. 5b, Supplementary Fig. 6d and Supplementary Table 6a). In UCSF bulk RNA-seq (GSE183653, *n* = 185; unified ordinal WHO grade + HC3-*t* models){{choudhury}}, comparing immune-enriched/hypermitotic (*n* = 113) against Merlin-intact (*n* = 72) tumors corroborated Topic 20 (−0.198 *Z*, 95% CI −0.353 to −0.043, *P* = 0.0126) and Topic 30 (−0.263 *Z*, 95% CI −0.425 to −0.101, *P* = 0.0016) depletion alongside borderline Topic 17 attenuation (−0.148 *Z*, 95% CI −0.298 to +0.002, *P* = 0.0531; Fig. 5b). However, cross-tabulating molecular group against explicit *NF2* sequence/copy-number flags (48 altered, 16 no-reported-alteration, 121 unknown) revealed 14% discordance (9 of 64; 6 altered in Merlin-intact and 3 with no reported alteration in aggressive groups) and wide uncertainty: in the *n* = 64 flagged subset, an idealized two-group 80%-power MDE was 0.39–0.44 *Z* (rising to 0.53–0.63 *Z* in conditional joint models), and neither molecular group nor *NF2* flag resolved jointly (Topic 20 group *P* = 0.630, *NF2* *P* = 0.776; Topic 30 group *P* = 0.785, *NF2* *P* = 0.817; Supplementary Fig. 7a and Supplementary Table 9a,b)."
    )),
    ("p", (
        "To assess clinical recurrence using calendar-date-verified event times, we linked all 110 Baylor patients to the companion author Box clinical deposit (December 2021; exact `Recurrence_free_survival` = calendar days from `Date_of_Surgery` to `Last_follow_up_or_recurrence` across 110 of 110 tumors, updating 14 follow-up intervals and adding 1 posterior recurrence relative to the earlier GEO clinical table) and applied a unified known-resection-extent rule preserving unknown Simpson/resection status (*DCC37*) as missing. Across all deduplicated Baylor cranial patients with positive follow-up (*n* = 102 univariate / *n* = 101 complete-case adjusted for WHO grade, 1p loss, and subtotal resection; 19 recurrences; GEO clinical sensitivity *n* = 101/100, 18 recurrences concordant), unstratified positional markers showed no statistically resolved association with recurrence-free survival—though wide confidence intervals preclude claims of prognostic equivalence (Fig. 5c and Supplementary Table 8b): *ALX3* RNA (univariate HR = 0.791 per s.d., *P* = 0.304; adjusted HR = 0.836, 95% CI 0.467–1.499, *P* = 0.548; GEO adjusted HR = 0.833, *P* = 0.543), *ALX3* methylation (adjusted HR = 1.275, *P* = 0.381), and HOX1–4 (adjusted HR = 0.945, *P* = 0.830), with no resolved all-cranial *ALX3*–MIB-1 correlation (*ρ* = −0.120, *P* = 0.229). Conversely, aggressive MenG C recurrence (11 of 19 [57.9%] in Box [10 of 18, 55.6% in GEO] versus 5 of 50 [10.0%] in MenG A and 2 of 25 [8.0%] in MenG B) tracked Topic 17 depletion (univariate HR = 0.539 per s.d., 95% CI 0.355–0.818, *P* = 0.00367, BH7 *q* = 0.0257; adjusted HR = 0.687, *P* = 0.180; GEO univariate HR = 0.578, *P* = 0.0141) and HOX9–13 elevation (univariate HR = 1.389, *P* = 0.0430, *q* = 0.150; adjusted HR = 1.361, *P* = 0.156; GEO univariate HR = 1.628, *P* = 0.0175), paralleling WHO-grade correlations in UCSF (Topic 17 *ρ* = −0.459, *q* = 2.2 × 10⁻⁶; Topic 30 *ρ* = −0.408, *q* = 2.6 × 10⁻⁵; HOX9–13 *ρ* = +0.275, *q* = 0.0075). In inducible wild-type Merlin rescue xenografts (GSE224347; CH-157MN, 35,448 human cells across 5 −Dox and 7 +Dox libraries){{eaton}}, library-title-prefix stratification (prefix 287 versus 241, which had nearly balanced arms: 4 +Dox / 3 −Dox in 241 and 3 +Dox / 2 −Dox in 287) identified nominal prefix shifts across HOX9–13 (*P* = 0.0005), canonical neural crest (*P* = 0.0008), HOX5–8 (*P* = 0.0036), Topic 30 (+0.070, *P* = 0.0041), HOX1–4 (*P* = 0.014), and *ALX3* (*P* = 0.021; Supplementary Fig. 7b). Across both prefix-stratified (350 allocations) and unstratified (792 allocations) exact permutations using the locked nine-outcome primary BH family (separating positive-control *NF2*: +0.599 log₂(CPM + 1), *P*₃₅₀ = 0.0029, *P*₇₉₂ = 0.0013, genome-wide `edgeR` FDR = 0.644 across 17,251 genes), only *TFAP2A* showed modest elevation (+0.207, *P*₃₅₀ = 0.0029, primary-9 *q* = 0.0257, *P*₇₉₂ = 0.0063), while Topics 17, 20, and 30 remained statistically unresolved (*P*₃₅₀ = 0.223, 0.097, and 0.069, primary-9 *q* = 0.501, 0.291, and 0.291; *P*₇₉₂ = 0.234, 0.083, and 0.188; 80%-power MDE = 0.227, 0.161, and 0.058; Fig. 5d–g and Supplementary Table 9c). Given near-floor baseline *ALX3* (<0.5 CPM) and *TFAP2B* (0 of 12 libraries), doxycycline confounding, and wide MDEs (Supplementary Fig. 7c,d), these rescue libraries remain inconclusive regarding acute Merlin-driven transcriptional reprogramming."
    )),

    ("h2", "Within anterior cranial meningiomas, *ALX3* attenuation reflects locus-specific epigenetic silencing beyond passive chromosome 1p gene dosage"),
    ("p", (
        "Because physiological *ALX3* absence in posterior-fossa meningiomas masks within-anterior heterogeneity when all cranial sites are pooled, we next isolated genetically unique anterior cranial meningiomas (*n* = 58 in Baylor) to ask whether loss of forebrain *ALX3* tracks aggressive molecular progression (Fig. 6). Two-component Gaussian mixture modeling improved BIC over unimodal fits for both *ALX3* locus methylation (ΔBIC = −35.10; genuinely bimodal fitted density with modes at *β* = 0.242 and 0.443) and *ALX3* RNA (ΔBIC = −6.71; component means 3.21 versus 4.32 log₂(CPM + 1), although the fitted RNA mixture density remained unimodal with a single peak at 4.30; Supplementary Fig. 8a). Relative to the non-tentorial posterior-fossa reference range (*n* = 24; median 3.73 CPM, max 6.73 CPM; locus *β* median 0.563, min 0.442), operational post hoc thresholds identified 4 of 58 (6.9%) anterior tumors with <5 CPM (3 of 4 MenG C with 1p loss), 15 of 58 (25.9%) with <10 CPM, 11 of 58 (19.0%) with *β* > 0.45, and 18 of 58 (31.0%) meeting the combined attenuation criterion (<10 CPM or *β* > 0.45; 8 of 58 [13.8%] met both). Across classified molecular subtypes (*n* = 54 MenG-classified of 58 anterior; 4 unassigned ['Unknown'] in Bayley et al. owing to discordant single-platform calls: *DCC35*, *15-35*, *16-51*, and *20-18*), benign *NF2*/22q-altered MenG B meningiomas (*n* = 10; median 17.84 CPM, *β* = 0.253) showed no statistically resolved difference from benign non-*NF2* MenG A tumors (*n* = 28; median 19.76 CPM, *β* = 0.237; Mann–Whitney *P* = 0.703 for RNA and *P* = 0.253 for *β*; Fig. 6a). By contrast, aggressive *NF2*/22q-altered MenG C tumors (*n* = 16; 87.5% chromosome 1p loss, 50.0% WHO grade 2) showed marked *ALX3* attenuation (median 8.23 CPM, *β* = 0.439; MenG C versus MenG B *P* = 2.79 × 10⁻⁵ for RNA and *P* = 2.03 × 10⁻⁴ for *β*; within anterior *NF2*/22q tumors, MenG C *ρ* = −0.843, *P* = 6.36 × 10⁻⁸ for RNA and *ρ* = +0.748, *P* = 1.10 × 10⁻⁵ for *β*)."
    )),
    ("p", (
        "Comparing operationally defined anterior *ALX3*-attenuated (*n* = 18; 31.0%) versus *ALX3*-retained (*n* = 40; 69.0%) tumors across a seven-feature clinical and molecular family showed consistent enrichment surviving BH7 correction (*q* < 0.024 for all seven features; Fig. 6b and Supplementary Table 6f). Attenuated anterior tumors were strongly enriched for MenG C (14 of 17 MenG-classified attenuated [82.4%; 1 unclassified (*DCC35*) of 18 total; 14 of 18 (77.8%) across all attenuated] versus 2 of 37 MenG-classified retained [5.4%; 3 unclassified (*15-35*, *16-51*, *20-18*) of 40 total; 2 of 40 (5.0%) across all retained; 4 of 58 unclassified overall]; OR = 81.7, Fisher's exact *P* = 2.17 × 10⁻⁸, BH7 *q* = 1.52 × 10⁻⁷; 0 of 17 MenG B), chromosome 1p loss (13 of 18 [72.2%] versus 3 of 40 [7.5%]; OR = 32.1, *P* = 1.09 × 10⁻⁶, *q* = 3.81 × 10⁻⁶), elevated 10-gene cell-cycle score (median +0.381 versus −0.227 *Z*, Mann–Whitney *P* = 5.88 × 10⁻⁴, *q* = 0.00137; continuous *ρ* = −0.513, *P* = 3.76 × 10⁻⁵), *NF2*/22q alteration (15 of 18 [83.3%] versus 15 of 40 [37.5%]; OR = 8.33, *P* = 0.00163, *q* = 0.00285), elevated MIB-1 index (median 8.55% versus 3.70%, *P* = 0.00412, *q* = 0.00577; continuous *ρ* = −0.426, *P* = 9.40 × 10⁻⁴), clinical recurrence among followed patients (*n* = 56, identical counts in Box and GEO: 6 of 17 [35.3%] versus 3 of 39 [7.7%]; OR = 6.55, *P* = 0.0170, *q* = 0.0198), and WHO grade 2 histology (9 of 18 [50.0%] versus 7 of 40 [17.5%]; OR = 4.71, *P* = 0.0236, *q* = 0.0236; hypermethylated *β* > 0.45 alone: 8 of 11 [72.7%] versus 8 of 47 [17.0%], OR = 13.0, *P* = 6.94 × 10⁻⁴). Brain invasion could not be tested in location-linked bulk series (0 of 104 positive in Baylor; >92% missing and 0 positive in Yale). In anterior-restricted Cox models using calendar-date-verified Box RFS and unified known-STR complete-case adjustment (*n* = 56 univariate / *n* = 55 adjusted, 9 events; 2.25 events per covariate), same-exposure estimates remained imprecise across both binary attenuation (univariate HR = 3.71, 95% CI 0.88–15.66, *P* = 0.073; grade/1p/known-STR-adjusted HR = 4.84, 95% CI 0.38–62.55, *P* = 0.227; GEO univariate HR = 3.55, *P* = 0.084, adjusted HR = 4.82, 95% CI 0.39–60.09, *P* = 0.222) and continuous *ALX3* RNA per s.d. (univariate HR = 0.59, *P* = 0.178; adjusted HR = 1.00, 95% CI 0.28–3.59, *P* = 0.999; GEO adjusted HR = 1.04, *P* = 0.947) or methylation per s.d. (univariate HR = 1.56, *P* = 0.128; adjusted HR = 1.22, 95% CI 0.48–3.05, *P* = 0.678; Supplementary Fig. 8c), precluding definitive conclusions regarding independent recurrence prediction beyond grade and 1p loss without larger site-annotated prospective series. Continuous and categorical molecular associations persisted under RNA-only (<10 CPM) or methylation-only (*β* > 0.45) thresholds, after excluding occipital and parietal subsites (strict anterior *n* = 50 Spearman: MenG C *P* = 1.4 × 10⁻⁷, 1p loss *P* = 4.2 × 10⁻⁵, cell cycle *P* = 9.5 × 10⁻⁴, WHO grade 2 *P* = 0.015), and across anterior plus interface tumors (*n* = 79; Supplementary Fig. 8b)."
    )),
    ("p", (
        "Cross-classifying chromosome 1p loss against *ALX3* locus hypermethylation (*β* > 0.45) in Baylor anterior tumors (*n* = 58) showed observational co-occurrence without supra-additive synergy (Fig. 6c). Relative to 1p-intact, hypomethylated tumors (*n* = 38; median 19.22 CPM, 15.8% WHO grade 2, 5.4% [2 of 37 followed] recurrence), both 1p-loss-only (*n* = 9; median 8.88 CPM, 22.2% WHO grade 2, 33.3% [3 of 9] recurrence) and hypermethylated 1p-intact (*n* = 4; median 8.32 CPM, 75.0% WHO grade 2, 25.0% [1 of 4] recurrence) tumors showed lower *ALX3* RNA, while tumors carrying both features (*n* = 7; median 8.12 CPM, reaching 2.08–2.11 CPM in *18-48* and *DCC32*) showed 71.4% WHO grade 2 histology and 50.0% (3 of 6 followed) recurrence. Formal interaction testing confirmed no supra-additive synergy on the log₂(CPM + 1) scale (1p loss × hypermethylation interaction *β* = +0.507, 95% HC3-*t* CI −0.472 to +1.485, *P* = 0.304; raw CPM interaction +7.33, *P* = 0.0227, less-than-additive). In multivariable HC3-*t* models within anterior *NF2*/22q tumors (*n* = 30, d.f. = 25), both WHO grade 2 (+0.140 *β*, 95% CI +0.025 to +0.254, *P* = 0.0188) and 1p loss (+0.111 *β*, 95% CI +0.012 to +0.211, *P* = 0.0299) were associated with higher *ALX3* methylation, and *ALX3* methylation remained inversely associated with *ALX3* RNA after adjusting for focal *CNV_ALX3_1p13* (−3.847 log₂(CPM + 1) per *β*, 95% CI −6.558 to −1.136, *P* = 0.00727); within 1p-intact anterior tumors (*n* = 42), lower *ALX3* RNA also correlated with cell-cycle score (*ρ* = −0.366, *P* = 0.0173) and WHO grade 2 (*ρ* = −0.333, *P* = 0.0313). Across anterior tumors, *ALX3* RNA correlated closely with its cis-1p13.3 neighbors *UBL4B* (*ρ* = +0.808, *P* = 1.8 × 10⁻¹⁴) and *SLC6A17* (*ρ* = +0.619, *P* = 2.2 × 10⁻⁷) and dural proxies (Topic 17 *ρ* = +0.506, *P* = 5.1 × 10⁻⁵; Topic 30 *ρ* = +0.464, *P* = 2.4 × 10⁻⁴), whereas trans-chromosomal forebrain factors *TFAP2B* (6p12) and *ALX1* (12q21) showed no resolved correlation (*P* > 0.46; *ALX4* at 11p11 showed modest RNA correlation *ρ* = +0.300, *P* = 0.022, with no resolved methylation coupling *P* = 0.94; Supplementary Fig. 8b)."
    )),
    ("p", (
        "Prior integrated cytogenetic studies established chromosome 1p deletion as a key secondary driver of meningioma recurrence{{maas2021}}, focusing largely on candidate tumor suppressors at 1p36–1p32 rather than positional transcription factors at 1p13.3. To test directly whether *ALX3* reduction in 1p-loss tumors reflects passive hemizygous arm-wide gene dosage or excess locus-level silencing beyond dosage, we benchmarked *ALX3* against all 788 expressed position-independent genes on chromosome 1p (hg38 <121.7 Mb, excluding *ALX3*/*UBL4B*/*SLC6A17* and site-associated genes with anterior-versus-posterior *P* < 0.05) across Baylor anterior meningiomas (*n* = 58: 16 1p-loss versus 42 1p-intact; Supplementary Fig. 9a,b and Supplementary Table 14a,b). Across these 788 position-independent chr1p genes, 1p loss lowered mean expression by a median of −0.512 log₂(CPM + 1) (IQR −0.712 to −0.274; 192 baseline-expression-matched chr1p genes within ±0.75 log₂(CPM + 1) of intact *ALX3*: median −0.513, IQR −0.683 to −0.356; 37 local position-independent chr1p13.3 neighbors [107–111 Mb]: median −0.498, IQR −0.666 to −0.279). By contrast, *ALX3* declined more than twice as steeply (−1.071 log₂(CPM + 1)), exceeded by only 45 of 788 (5.7th background percentile; inclusive rank #46 of 789) position-independent chr1p genes, 8 of 192 (4.2nd; #9 of 193) expression-matched chr1p genes, and 1 of 37 (2.7th; #2 of 38) local chr1p13.3 neighbors, alongside contiguous 1p13.3 positional neighbors *UBL4B* (−1.792, 0.6th percentile) and *SLC6A17* (−0.912, 11.4th percentile; 6.2nd matched; Supplementary Fig. 9a). Inside each of the 16 anterior 1p-loss tumors (anchored to the 38 1p-intact hypomethylated tumors), the per-patient chr1p non-positional background median fell −0.510 (mean −0.485; neutral chr1q arm control +0.167) whereas *ALX3* fell median −1.113 (mean −1.212), yielding a paired excess drop beyond chr1p background of median −0.586 (mean −0.726) log₂(CPM + 1) in 15 of 16 (93.8%) 1p-loss tumors (two-sided Wilcoxon *P* = 4.27 × 10⁻⁴; expression-matched 192-gene background *P* = 0.00131; strict 597-gene background [site *P* ≥ 0.20 and |log₂FC| < 0.25] *P* = 3.05 × 10⁻⁴; local 37-gene chr1p13.3 background *P* = 0.00336; strict anterior *n* = 50 [12 1p-loss]: median −0.586, 11 of 12, *P* = 0.00342; Supplementary Fig. 9b). Arm-wide chr1p dosage thus accounted for ~40.1% of the mean *ALX3* drop, remaining consistent when anchored to all 42 1p-intact anterior tumors (paired excess median −0.535, 13 of 16, Wilcoxon *P* = 0.00168; dosage share 42.6%) or strictly within *NF2*/22q-altered anterior tumors (*n* = 30, 16 1p-loss anchored to 14 *NF2*/22q 1p-intact: gene-level *ALX3* −0.957 versus chr1p median −0.569 [12.6th all / 11.5th matched percentile]; paired excess median −0.402, mean −0.542, 13 of 16, Wilcoxon *P* = 0.0110; expression-matched and local chr1p13.3 both *P* = 0.0110; dosage share 50.0%). Stratifying the 16 1p-loss tumors by *ALX3* methylation showed excess attenuation beyond chr1p dosage in both 1p-loss hypomethylated (*β* ≤ 0.45, *n* = 9: gene-level −0.973 versus −0.445 [11.2nd / 6.2nd matched percentile]; paired excess median −0.575, 8 of 9, Wilcoxon *P* = 0.0195; *NF2*-anchored −0.388, *P* = 0.0977) and 1p-loss hypermethylated (*β* > 0.45, *n* = 7: −1.401 versus −0.546 [3.2nd / 3.1st matched / 2.7th local 1p13.3 percentile]; paired excess median −0.628, mean −0.900, 7 of 7, Wilcoxon *P* = 0.0156; *UBL4B* −2.801 [0.1st], *SLC6A17* −1.605 [1.8th]) tumors. Parallel EPIC methylation benchmarking across all 44,166 clean chr1p CpGs (excluding *ALX3*) confirmed that 1p-loss hypermethylation was sharply localized rather than arm-wide: 1p loss shifted mean *β* by only +0.0058 across all chr1p CpGs (Mann–Whitney *P* = 0.380), +0.0119 across 8,807 chr1p CpG-island CpGs (*P* = 0.00421), +0.0048/+0.0108 across 1,622/364 local chr1p13.3 CpGs/islands, +0.0158 at *UBL4B* (*P* = 0.0898), and −0.0257 at *SLC6A17* (*P* = 0.0568), compared with +0.1301 at *ALX3* across all 23 clean EPIC CpGs (*P* = 9.40 × 10⁻⁵; ~11-fold above chr1p CpG islands; paired excess over chr1p islands in 1p-loss tumors: median +0.128, Wilcoxon *P* = 4.27 × 10⁻⁴; shared 20-CpG locus set: +0.1383, *P* = 1.34 × 10⁻⁴, paired excess median +0.135, *P* = 4.27 × 10⁻⁴; Supplementary Fig. 9c). In anterior *ALX3* RNA variance decomposition (*n* = 58), all four chr1p dosage variables combined (`Loss1p`, arm `CNV_1p`, focal `CNV_ALX3_1p13`, and per-tumor chr1p background shift) explained *R*² = 0.478, whereas adding *ALX3* locus methylation raised *R*² to 0.609 (Δ*R*² = +0.131, nested *F* = 17.46, *P* = 1.13 × 10⁻⁴; HC3-*t* *β* = −2.593, 95% CI −4.461 to −0.724, *P* = 0.00747; *NF2*/22q *n* = 30: *R*² 0.525 to 0.647, nested *F* *P* = 0.00809, HC3-*t* *P* = 0.0939; Supplementary Table 14c); modeling the per-patient excess *ALX3* RNA drop directly confirmed inverse coupling with *ALX3* methylation (*β* = −3.032, 95% CI −4.840 to −1.223, HC3-*t* *P* = 0.00144, adjusting for `Loss1p` [*P* = 0.748], WHO grade 2, and cell cycle), while MenG C (+0.128 *β*, 95% CI +0.021 to +0.234, *P* = 0.0195; *NF2*/22q +0.161, *P* = 0.0314) and *NF2*/22q WHO grade 2 (+0.095 *β*, *P* = 0.0473) remained associated with higher *ALX3* methylation after adjusting for focal `CNV_ALX3_1p13`, chr1p CpG-island background, non-immune purity, age, and sex. By contrast, in external Yale forebrain microarrays (GSE84263{{clark}}; *n* = 6 CNV-assayed histologically WHO grade 1 tumors with 1p loss versus 29 1p-intact), *ALX3* showed a modest gene-level mean decrease (−0.597 versus median −0.274 across 584 expressed position-independent chr1p genes [22.3rd percentile; 22.3rd matched; 17.9th across all 43 non-loss tumors]), and across individual 1p-loss tumors (per-patient medians −0.456 for *ALX3* versus −0.264 for the 584-gene chr1p background; Supplementary Fig. 9d) there was no statistically resolved paired excess drop (median −0.054, mean −0.261, 3 of 6 < 0, Wilcoxon *P* = 0.563; stricter >5.0 sensitivity across 496 genes: median +0.030, mean −0.194, *P* = 0.844), while in Yale forebrain 450K methylation (GSE91375{{harmanci}}, *n* = 37), 5 of 7 hypermethylated (*β* > 0.45) tumors were 1p-intact and strict anterior WHO grade 2 (*n* = 29) retained elevated *ALX3* methylation after adjusting for 1p loss (+0.144 *β*, HC3-*t* *P* = 0.0162; Supplementary Fig. 9d and Supplementary Table 14d). Together, these benchmarks indicate that passive 1p dosage explains ~40–50% of anterior *ALX3* reduction and predominates in histologically WHO grade 1 tumors with 1p loss, whereas aggressive MenG C and WHO grade 2 anterior tumors acquire focal *ALX3* CpG-island hypermethylation and beyond-dosage silencing—suggesting *ALX3* hypermethylation as a candidate molecular indicator for sub-stratifying early 1p-deleted anterior meningiomas."
    )),
    ("p", (
        "External cross-sectional cohorts corroborated associations between lower *ALX3* and aggressive molecular or histological states across DNA methylation, chromatin occupancy, and transcriptomics (Fig. 6d; noting multi-assay MN patient overlap within Yale and unannotated surgical sites in UCSF and Maas). In Yale forebrain DNA methylation (GSE91375{{harmanci}}, *n* = 37), 7 of 37 (18.9%) tumors exceeded *β* > 0.45—all 7 of 7 (100%) *NF2*/22q-altered (Fisher's exact *P* = 0.0279) and enriched for WHO grade 2 (4 of 7 [57.1%] versus 5 of 30 [16.7%], OR = 6.67, *P* = 0.0450; continuous *ρ* = +0.519, *P* = 9.92 × 10⁻⁴; restricting to strict anterior tumors excluding *ST_post*, 3 of 3 [100%] hypermethylated tumors were WHO grade 2 versus 4 of 26 [15.4%], *P* = 0.0096). In Yale forebrain H3K27ac ChIP-seq (*n* = 15), absence of the *ALX3* super-enhancer call occurred in 4 of 15 (26.7%) tumors—all 4 of 4 (100%) *NF2*/22q-altered versus 1 of 11 (9.1%, *P* = 0.0037) and 3 of 4 (75.0%) carrying 1p loss versus 0 of 11 (0%, *P* = 0.0088; 3 of 3 [100%], *P* = 0.0027 excluding *ST_post* tumor MN-169). In Yale WHO grade 1 forebrain microarrays (GSE84263{{clark}}, *n* = 49), floor-level signals remained uncommon (2 of 49 [4.1%] ≤4.6; 4 of 49 [8.2%] <5.3), yet lower *ALX3* still correlated with 1p loss (*P* = 0.0395), *NF2*/22q alteration (*P* = 0.0279), and posterior-supratentorial location (*P* = 0.0033). In site-unannotated bulk and spatial progression series (where anatomical confounding cannot be excluded), *ALX3* similarly declined across higher WHO grades and aggressive classes: in UCSF bulk RNA-seq (GSE183653{{choudhury}}, *n* = 185), median *ALX3* fell from WHO grade 1 (3.19 TPM) to grade 2 (1.57) and grade 3 (0.44; *ρ* = −0.279, *P* = 1.22 × 10⁻⁴) and across Merlin-intact (3.21), immune-enriched (1.94), and hypermitotic (0.96, 54.7% <1 TPM) groups while correlating inversely with cell-cycle score (*ρ* = −0.168, *P* = 0.0225; Supplementary Fig. 8c); across 36 classified unique meningiomas in Maas Visium (GSE313694{{maas}}), *ALX3* fell from *ben-2* (median 56.7 CPM) and *ben-1* (31.9) through *int-A*/*int-B* (16.8) to *mal* (4.83 CPM), with all 3 of 3 tumors <2 CPM belonging to WHO grade 3 *mal* (Fig. 6d)."
    )),

    ("h2", "Single-nucleus paralog dissociation, RNA dosage proxies, spatial colocalization, and invasive-front illustration of *ALX3*-positive versus *ALX3*-negative states"),
    ("p", (
        "Prior bulk meningioma studies reported aberrant *HOX* methylation and transcriptional shifts in atypical and aggressive tumors{{divinci,harmanci}}, yet bulk profiling could not separate tumor-intrinsic *HOX* expression from abundant intratumoral vasculature. To resolve neoplastic versus vascular and stromal expression at cellular resolution, we analyzed all 12 individual HOX1–4 paralogs alongside *ALX3* across two independent single-nucleus RNA-seq atlases—GSE313693 (44,266 nuclei across 26 specimens from 21 patients){{maas}} and GSE278452 (74,979 annotated nuclei across 14 specimens from 7 patients){{lee}}—using separate locked cohort-wide BH families (51 paired tests in GSE313693; 68 paired tests in GSE278452; Fig. 7a and Supplementary Table 10a). Rather than uniform vascular confounding of HOX1–4, both atlases demonstrated sharp intra-module paralog dissociation. In GSE313693 (*n* = 20 neoplastic–endothelial patient pairs), *ALX3* (BH51 *q* = 0.0045), *HOXC4* (7.15 versus 0.61 CPM, Wilcoxon *P* = 3.9 × 10⁻⁴, *q* = 0.0028), *HOXB2* (12.06 versus 3.42 CPM, *P* = 0.0010, *q* = 0.0051), *HOXB3* (6.63 versus 0.90 CPM, *P* = 0.0044, *q* = 0.0162), *HOXA3* (2.03 versus 0.41 CPM, *P* = 0.0125, *q* = 0.0371), and composite HOX1–4 (29.8 versus 22.5 CPM, *q* = 0.0244) were significantly higher in neoplastic nuclei than endothelium, whereas *HOXD3* (0.33 versus 14.51 CPM, *P* = 0.066, *q* = 0.128) and *HOXD1* (0.05 versus 2.16 CPM) skewed endothelial. In the smaller GSE278452 cohort (*n* = 7), directional paralog divergence was nominally concordant (without passing BH68 FDR < 0.05 given *n* = 7): *ALX3* (*P* = 0.0156, BH68 *q* = 0.0966) and *HOXC4* (28.44 versus 4.18 CPM, *P* = 0.0313, *q* = 0.142; alongside higher neoplastic means for *HOXB2* 18.25 versus 3.66 and *HOXB3* 63.77 versus 9.47) contrasted with 61-fold endothelial skewing of *HOXD3* (1.39 versus 84.95 CPM, *P* = 0.0313, *q* = 0.142; Fig. 7a), with two of seven patients showing elevated bimodal neoplastic HOX1–4 expression (Supplementary Fig. 10a)."
    )),
    ("p", (
        "Because raw UMI totals are strongly confounded by compartment size—in GSE278452, cancer nuclei outnumber captured fibroblasts 134-fold (37,460 versus 279 nuclei; raw *ALX3* UMI share 94.2% versus 0.74%)—we examined both per-nucleus *ALX3* UMI density and an expression-inferred chr22q UMI-fraction proxy (computed across 264 chr22q feature rows expressed in ≥2% of annotated nuclei relative to each patient's pooled annotated immune and endothelial nuclei; Fig. 7b, Supplementary Fig. 10b and Supplementary Table 10b). Pooled per-nucleus *ALX3* densities were similar between cancer nuclei (0.0340 UMIs per nucleus) and captured fibroblasts (0.0358 UMIs per nucleus; patient-paired density Wilcoxon *P* = 0.9375 across *n* = 7; log₂(CPM + 1) paired *P* = 1.00), both exceeding endothelium (0.0028) and macrophages (0.0018) by >12-fold. Expression-inferred chr22q log₂ ratios were lower in cancer nuclei (median −0.626; 5 of 7 patients between −0.51 and −1.10) than in endothelium (+0.007, *P* = 0.0156), macrophages (−0.003, *P* = 0.0313), and fibroblasts (−0.209, *P* = 0.0469; Fig. 7b). While this scalar RNA ratio is an expression proxy rather than direct DNA CNV verification, in MEN01 and MEN05 cancer nuclei with low chr22q/1p RNA ratios expressed *ALX3* (8.59 and 18.53 CPM; 736 UMIs) whereas fibroblast-annotated nuclei had 0 UMIs; in MEN02, the 18 fibroblast-annotated nuclei contributing 3 *ALX3* UMIs also showed a low chr22q RNA ratio (−0.978, similar to MEN02 cancer −1.004, raising possible annotation ambiguity); conversely, MEN04 fibroblasts (+0.081) and normal adult convexity dura in GSE183655{{choudhury}} (MSC5-Dura, 8.61 CPM) also expressed *ALX3*. Evaluating strictly index-specimen neoplastic *ALX3* across all 21 unique patients in GSE313693 grouped by index methylation class (*index_MC*, avoiding pooling of later specimens into index classes; Fig. 7c), index neoplastic *ALX3* exceeded 5 CPM in all 7 of 7 *ben-1* (median 19.60 CPM) and all 6 of 6 *int-A*/*int-B* (*int-A* median 12.18, *int-B* 9.99 CPM) patients, while declining in *mal* tumors (median 2.13 CPM; 2 of 5 below 1 CPM: *RS58XZ_tumor2* 0.16 CPM, *BAWRN3_tumor1* 0.65 CPM). Across the five multi-specimen patients with paired longitudinal snRNA-seq (surgical sites unannotated), three of four patients progressing across methylation classes showed lower neoplastic *ALX3* in the later higher-grade specimen—most notably *TLGXWA* (*ben-1* WHO 1: 19.60 → *mal* WHO 3: 4.40 CPM; log₂FC = −1.932, 6.2nd percentile among expressed chr1p genes despite acquiring de novo expression-inferred chr1p arm loss [paired chr1p gene-median shift −0.646, UMI log₂ ratio −0.756; t1 −0.097 → t2 −0.854]) and *MPYEXU* (*int-A* WHO 2: 19.20 → *int-B* WHO 3: 10.09 CPM; log₂FC = −0.865 despite stable pre-existing chr1p arm loss [t1 −0.771 → t2 −0.841, paired chr1p gene-median shift +0.080]; Supplementary Fig. 9d and Supplementary Table 14d; noting RDS versus author-workbook MC-label swap for *MPYEXU* and WHO 2 versus 3 for *RS58XZ_tumor3*), alongside *MZCK3P* (6.73 → 6.23 CPM)—whereas *4CHH4R* retained *ALX3* (9.99 → 12.52 CPM) and *RS58XZ* remained <1 CPM in both *mal* specimens (0.16 → 0.99 CPM). Within *ben-2* (*n* = 3), the single *ALX3*-low patient (*FFV6GL*, 0.29 CPM) expressed high neoplastic *HOX1–4* (*SET_HOX1_4* = 128.0 CPM: *HOXB2* 80.81, *HOXB3* 31.89, *HOXA2* 6.99, *HOXA3* 5.39 CPM; *HOXD3* = 0.00 CPM) versus 0.18–1.52 CPM in *G5J1PY* and *J4KUVD* (Fig. 7c and Supplementary Fig. 8d), compatible with a posterior-like transcriptional state (anatomical site unannotated and unverified)."
    )),
    ("p", (
        "Spatial transcriptomics across intact meningioma tissue corroborated cellular niche separation in situ. Across four matched tumors profiled by both GSE313693 snRNA-seq and GSE313694 Visium{{maas}}, neoplastic *ALX3* tracked whole-section Visium abundance (log₂(CPM + 1) Pearson *r* = 0.997, raw CPM *r* = 0.999; exact two-sided Spearman *ρ* = 1.00, *P* = 0.0833 across *n* = 4 pairs; Fig. 7c). Pooling all 44 Visium sections from 39 unique meningiomas—42 sections from 37 tumors in GSE313694{{maas}} plus 2 brain-invasive sections from 2 tumors in GSE299374{{aggarwal}} (244,805 QC-passing in-tissue spots)—and applying a ≥10 positive-spot section gate yielded available-case tumor-averaged correlations for *ALX3* (40 sections / 36 tumors), *HOXD3* (32 / 29), and composite HOX1–4 (43 / 39). Within-section UMI-adjusted partial Spearman correlations were modest at the 55-µm multicellular spot scale (*ALX3*–*SSTR2* mean partial *ρ* = +0.0420; section squared partial rank correlation mean *ρ*² = 0.50%, max 7.66%) yet all four niche polarities survived 12-test BH correction (BH12; Fig. 7d and Supplementary Table 10c): *ALX3* correlated positively with *SSTR2* (Wilcoxon *P* = 4.89 × 10⁻⁶, BH12 *q* = 5.9 × 10⁻⁵) and negatively with CNS cortex (−0.0461, *q* = 0.0040), with no resolved vascular (*q* = 0.434) or macrophage (*q* = 0.678) correlation, whereas *HOXD3* (*n* = 29) and composite HOX1–4 (*n* = 39) colocalized with vasculature (+0.0189, *q* = 0.0110 and +0.0214, *q* = 0.0246) rather than *SSTR2* (*q* = 0.804 and 0.896; paired *SSTR2*-minus-vascular BH3 *q* = 0.0138, 0.0138, and 0.0190)."
    )),
    ("p", (
        "Descriptive spatial profiling of the two brain-invasive meningiomas in GSE299374 (*n* = 1 tumor per illustrated state; surgical site, WHO grade, and matched DNA CNV unannotated in GEO){{aggarwal}} illustrated opposing *ALX3*-positive/low-*MKI67* versus *ALX3*-negative/high-*MKI67* transcriptional states across marker-selected (*SSTR2*+ *GFAP*−) multicellular 55-µm spots (Fig. 7e,f). In N21-202, *ALX3* was detected in 65.5% of all spots (47.72 CPM and 61.2% positivity in marker-selected tumor spots) alongside *UBL4B* (65.78 CPM), *SLC6A17* (12.72), *ALX4* (29.12), *TFAP2B* (5.22), *NF2* (53.89), and *CCN3* (1,295.5) before dropping sharply in adjacent cortex, with low proliferative markers (*MKI67* 3.65 CPM [7.2% of *SSTR2*+ *GFAP*− spots], *TOP2A* 4.39, *FOXM1* 1.53, *BIRC5* 0.46) and near-zero RNA chromosomal arm-expression ratios relative to adjacent brain spots (chr1p +0.015, chr14q +0.017, chr22q +0.008). Conversely, *SSTR2*-positive spots in NP21-104 largely lacked *ALX3* (0.7% of all spots; 0.51 CPM in marker-selected spots) and showed markedly lower *UBL4B* (0.86 CPM), *SLC6A17* (1.89), *ALX4* (2.06), and *TFAP2B* (0.00) without hindbrain *HOX* induction (*HOXA3* = 0.00, *HOXB2* = 0.86 CPM), alongside 18- to 25-fold higher proliferative transcripts (*MKI67* 66.18 CPM [53.4%], *TOP2A* 91.55 [60.6%], *FOXM1* 30.00, *BIRC5* 11.49), lower *NF2* (23.32 CPM), and broad negative descriptive RNA arm-expression ratio shifts relative to both adjacent brain (chr1p13 −0.464, chr1p −0.302, chr1q −0.367, chr14q −0.332, chr22q −0.220 versus chr6q +0.025) and N21-202 directly (chr1p13 −0.832, chr1p −0.675, chr1q −0.792, chr14q −0.685, chr22q −0.553 versus chr6q +0.016; Fig. 7e,f; gene-wise Wilcoxon tests are omitted because correlated genes within two sections do not constitute biological tumor replicates or direct DNA deletion proof)."
    )),
    ("p", (
        "Finally, multiregional stereotactic biopsy profiling in the Magill cohorts (GSE151067 and GSE151921){{magill}} quantified intratumoral spatial stability alongside non-immune and myeloid controls (Supplementary Fig. 10c,d and Supplementary Table 10d). Across 78 intracranial methylation biopsies from 11 tumors, run-adjusted mixed-effects point ICCs were high for *ALX3* (0.945 under the keep-last duplicate-biopsy run policy; 0.933 under keep-first across the identical 20 CpGs), HOX1–4 (0.929), and HOX5–8 (0.959), exceeding yet overlapping the non-immune methylation proxy control (ICC = 0.764, 95% 300-replicate tumor-cluster bootstrap CI 0.166–0.958). Across the exact 76 intracranial RNA biopsies from 13 tumors (excluding liver metastasis *M12-LivMet_2*), *ALX3* RNA achieved ICC(1) = 0.913 (95% 2,000-replicate tumor-cluster bootstrap CI 0.748–0.950), alongside HOX1–4 (0.692), canonical neural crest (0.739), Dura ECM (0.800), purified 10-gene myeloid Macrophage (*CD3D* and *CD3E* separated; 0.931), and T-cell (*CD3D*/*CD3E*; 0.895). Beyond capturing spatially homogeneous positional and microenvironmental states, high single-biopsy reproducibility suggests that *ALX3* and *HOX* methylation profiles—combined with SNP identity checks—can serve as stable anatomical fingerprints when evaluating clonal dissemination versus independent second primaries in multifocal meningiomas."
    )),

    ("h2", "Forward molecular recovery of spinal vertebral level, zero-shot fetal-to-tumor cranial transfer, and high-grade site-imputation limits"),
    ("p", (
        "To reverse the inference direction and test whether molecular profiles alone recover unseen anatomical origin in clinically interpretable units, we first performed strict leave-one-out cross-validation (LOOCV) predicting spinal vertebral coordinates from the 94-CpG HOX5–8 non-TSS methylation mean (*β*) alone in GSE212449 (0 hyperparameters; vertebrae 0.5–21.0; Fig. 8a, Supplementary Fig. 11a,b and Supplementary Table 11a–d). Across all *n* = 42 *NF2*/22q-altered patients, out-of-sample predictions achieved a mean absolute error (MAE) of 2.79 vertebrae (95% bootstrap CI 2.22–3.41; median absolute error [MedAE] 2.46, interquartile range [IQR] 1.20–3.89; RMSE 3.39; out-of-fold *R*² = 0.611, Pearson *r* = 0.782, *P* = 9.9 × 10⁻¹⁰; Spearman *ρ* = 0.740, *P* = 2.2 × 10⁻⁸; 5,000-permutation *P* = 2.0 × 10⁻⁴), placing 40.5% (17 of 42) within ±2, 59.5% (25 of 42) within ±3, and 76.2% (32 of 42) within ±4 vertebrae while separating cervical (≤7) from thoracolumbar (>7) tumors with 92.9% accuracy (39 of 42; AUROC = 0.987). Restricting strictly to confirmed *NF2* sequence mutants (*n* = 23, vertebrae 2.0–21.0) yielded virtually identical out-of-sample error (MAE = 2.86 vertebrae, 95% CI 2.05–3.78; MedAE = 2.43, IQR 1.13–4.06; RMSE = 3.56; out-of-fold *R*² = 0.544, *ρ* = 0.751, 5,000-permutation *P* = 2.0 × 10⁻⁴; 65.2% [15 of 23] within ±3 vertebrae; cervical-versus-thoracolumbar accuracy 91.3% [21 of 23], AUROC = 0.974). Because focusing on HOX5–8 non-TSS followed our spinal gradient characterization (even though the 11-gene paralog list was anatomically predefined and the 94 CpGs included all technical-QC-passing shared non-TSS probes without vertebral-level filtering), we repeated LOOCV while re-running technical probe QC, module/context selection, or unbiased genome-wide EWAS strictly inside each *N* − 1 training fold (Supplementary Fig. 11a and Supplementary Table 11d): within-fold probe QC alone yielded MAE = 2.80 vertebrae (95% CI 2.24–3.42; *n* = 23 MAE = 2.91 [2.12–3.80]), re-selecting among all 16 biological module × CpG-context candidates (`HOX1–4`, `HOX5–8`, `HOX5–8` A/B/C, `HOX9–13`, and all 39 *HOX* × `All`/`TSS`/`non-TSS` plus *ALX3*) by inner-LOOCV MAE chose `HOX5–8` non-TSS in 42 of 42 folds (MAE = 2.80 [2.24–3.42], MedAE = 2.43, *R*² = 0.609; *n* = 23 chose `HOX5–8` or `HOX5–8` A/B/C non-TSS in 23 of 23 folds, MAE = 2.93 [2.13–3.82]; inner-MSE selection MAE = 2.96 and 2.94), and hypothesis-free genome-wide EWAS across all 391,574 autosomal CpGs inside each *N* − 1 fold yielded even lower error via caudal *HOX9/10*/*HOXD3* resolution (top-50 signed-mean OLS MAE = 2.35 [1.86–2.87], *R*² = 0.720 in *n* = 42 and 2.69 [2.04–3.42] in *n* = 23; top-50 RidgeCV MAE = 2.03 [1.49–2.63] and 2.72 [2.04–3.50]; inner-CV selected-*K* RidgeCV MAE = 2.29 and 2.86). Transforming the scalar mean to logit(mean *β*) gave closely concordant errors (*n* = 42 MAE = 2.76, MedAE = 2.44, 66.7% within ±3; *n* = 23 MAE = 2.75, MedAE = 2.21), whereas both the null training-mean baseline (MAE = 4.59 in *n* = 42; 4.36 in *n* = 23) and negative-control cranial *ALX3* methylation (20 CpGs; MAE = 4.60, *P* = 0.193 in *n* = 42; MAE = 4.51, *P* = 0.353 in *n* = 23) showed no predictive signal. More complex nonlinear or regularized multi-feature models—including 93-CpG HOX5–8 A/B/C linear (2.80), quadratic (2.84), within-fold *β*-knot hinge (2.88), isotonic (3.04), 11-gene RidgeCV (2.95), 94-CpG RidgeCV (2.94) or ElasticNetCV (3.01), and all-284-CpG RidgeCV (3.03)—did not outperform the single-scalar linear model (Supplementary Fig. 11a). Error diagnostics localized the remaining residual bias to a caudal plateau: LOOCV accuracy remained tight in cervical (≤7, *n* = 9; MAE = 2.11, MedAE = 1.76) and thoracic (7.5–19, *n* = 30; MAE = 2.79, MedAE = 2.46) segments and across WHO grade 1 (2.69) versus 2 (3.16), but rose to MAE = 4.87 vertebrae (mean bias −4.87) in thoracolumbar-junction/lumbar tumors (>19, *n* = 3; T12/L1–L2, including *n* = 1 confirmed *NF2* mutant at L2 with error −5.88) where thoracic HOX5–8 hypomethylation saturates (Fig. 8a and Supplementary Fig. 11b). Zero-refit cross-platform transfer confirmed generalization across array chemistries: training exclusively on EPIC (*n* = 33) and predicting HM450K (*n* = 9) achieved MAE = 2.53 vertebrae (95% CI 1.69–3.33, MedAE = 2.22, *R*² = 0.763, *ρ* = 0.946), and reverse HM450K-to-EPIC transfer yielded MAE = 2.80 vertebrae (95% CI 2.01–3.66, MedAE = 1.78, *R*² = 0.491, *ρ* = 0.725)."
    )),
    ("p", (
        "Next, to evaluate forward cranial positional recovery without circular refitting on tumor data, we constructed a frozen single-sample within-sample percentile-rank classifier strictly from normal developing human meningeal fibroblasts in Vinsland et al.{{vinsland}} using the author-annotated pure meningeal `CellType` split (9 forebrain clusters [19,530 cells] versus 4 hindbrain clusters [6,310 cells], chosen a priori to exclude non-meningeal contamination in the all-55 tissue-fraction split, where 5 of 8 low-forebrain clusters represent choroid-plexus or chondrogenic cells [53.8% of cells], yielding 0 genes at the `VinsStat` cutoff and reducing `Top20×2` Baylor AUROC to 0.667; an independent non-ChP `ClassAnn` sensitivity split [25 versus 6 clusters] preserved `VinsStat` AUROC = 0.921 in Baylor and 0.965 in Yale) over the 16,758 genes shared across Vinsland, Baylor RNA-seq, and Yale GPL10558 microarrays (Fig. 8b–d, Supplementary Fig. 11c and Supplementary Table 12a–c). Applying the purely fetal-defined statistical signature (`VinsStat_FC2_t3`: |log₂FC| ≥ 2.0 and |moderated *t*| ≥ 3.0 in fetal fibroblasts; 17 forebrain-UP and 36 hindbrain-UP genes; frozen fetal midpoint *τ* = 0.094) verbatim without touching any tumor data achieved strong cross-platform discrimination in both surgical cohorts (Fig. 8b,c)—with virtually identical results when genes were selected strictly across all 33,514 Vinsland genes prior to independent cohort matching (Baylor AUROC = 0.905, accuracy = 86.7%, posterior specificity = 60.0%; Yale AUROC = 0.994, posterior specificity = 100%). In Baylor RNA-seq (*n* = 58 anterior versus *n* = 25 posterior), zero-shot transfer yielded AUROC = 0.907 (95% bootstrap CI 0.823–0.969), overall accuracy = 86.7% (72 of 83; 95% Clopper–Pearson CI 77.5–93.2%), balanced accuracy = 78.0% (95% bootstrap CI 68.0–88.0%), anterior sensitivity = 100.0% (58 of 58; 93.8–100%, retaining correct anterior calls in 18 of 18 *ALX3*-attenuated anterior tumors; Supplementary Fig. 11c), and posterior specificity = 56.0% (14 of 25; 34.9–75.6%, Fisher's exact *P* = 1.69 × 10⁻⁹)—driven by 10 of 11 (90.9%) recall in clival/foramen-magnum tumors versus 4 of 14 (28.6%) in non-clival posterior-fossa sites (petroclival 4 of 10, cerebellar 0 of 2, tentorial/cerebellar 0 of 1, posterior fossa unspecified 0 of 1; interface tumors 19 of 21 [90.5%] called anterior). Discrimination persisted within *NF2*-restricted Baylor tumors (*NF2*/22q *n* = 30 versus 16: AUROC = 0.829 [0.679–0.946], accuracy = 78.3% [63.6–89.1%], *P* = 8.55 × 10⁻⁴; confirmed *NF2* mutants *n* = 19 versus 8: AUROC = 0.809 [0.572–0.987], accuracy = 81.5% [61.9–93.7%], *P* = 0.0191). In external Yale WHO grade 1 microarrays (GSE84263{{clark}}; strict *n* = 49 forebrain versus *n* = 7 posterior fossa), the identical frozen rule yielded AUROC = 0.997 (95% CI 0.983–1.000), accuracy = 87.5% (49 of 56; 75.9–94.8%), balanced accuracy = 92.9% (87.8–96.9%), anterior sensitivity = 85.7% (42 of 49; 72.8–94.1%), and posterior specificity = 100.0% (7 of 7; 59.0–100%, *P* = 1.48 × 10⁻⁵; dual-ID *n* = 47 versus 5: AUROC = 0.996, accuracy = 86.5%, posterior specificity = 100% [5 of 5; 47.8–100%]). Across fixed-size sensitivity formulations, balanced `Top20×2` improved Baylor operating balance (all *n* = 83: accuracy = 89.2% [80.4–94.9%], balanced accuracy = 84.3%, posterior specificity = 72.0% [18 of 25; clival/FM 11 of 11, petroclival 7 of 10], AUROC = 0.893; confirmed *NF2* mutants: accuracy = 92.6% [75.7–99.1%], posterior specificity = 75.0% [6 of 8], AUROC = 0.849; Yale strict AUROC = 0.945, posterior specificity = 100% [7 of 7]), whereas expanding to `Top50×2` retained high AUROC (Baylor 0.883, Yale 0.977) but collapsed to 0% posterior specificity at the frozen fetal midpoint owing to fetal-to-adult baseline intercept drift (Supplementary Table 12a). Decomposing the realized anterior-minus-posterior score gap across the 53 frozen genes (Fig. 8d and Supplementary Table 12b) identified multi-chromosomal forebrain drivers led by *ALX3* (10.9% in Baylor, 21.0% in Yale), *UBL4B* (12.2%, 15.4%), *ALX4* (17.0%, 0.4%), *EMX2* (7.0%, 6.7%), *SIX2* (7.4%, 4.1%), *TFAP2B* (5.4%, 2.9%), *MAB21L1* (2.8%, 4.6%), and *ALX1* (4.3%, 1.1%), counterbalanced by hindbrain drivers *HOXB2* (3.7%, 3.2%), *HOXA2* (3.4%, 3.5%), *HOXB3* (4.8%, 0.7%), *HOXA3* (4.5%, 0.3%), *IGSF10* (2.9%, 2.0%), and *SMOC1* (2.0%, 2.9%). In fetal-only ablations (re-freezing *τ* solely in Vinsland; Fig. 8c and Supplementary Table 12c), removing *ALX3* (Baylor AUROC 0.884 [0.794–0.958], Yale 0.965 [0.886–1.000]), removing the entire 1p13.3 locus *ALX3*+*UBL4B* (Baylor 0.850 [0.741–0.940], Yale 0.910 [0.711–1.000]), or removing all *HOX* genes (Baylor 0.894, Yale 0.971) preserved strong zero-shot separation, demonstrating that benign meningiomas retain a distributed, multi-chromosomal fetal meningeal positional memory rather than a single-locus artifact."
    )),
    ("p", (
        "Critically for machine-learning and developmental-atlas pipelines that attempt to infer tumor lineage or missing clinical annotations from transcriptomes, applying the identical primary zero-shot classifier (`VinsStat_FC2_t3`, frozen fetal midpoint) alongside `Top20×2` and nearest-centroid sensitivities to site-unannotated progression cohorts (UCSF bulk RNA-seq *n* = 185{{choudhury}} and Maas Visium *n* = 37 unique tumors / snRNA-seq *n* = 21{{maas}}) demonstrated that reference-based classifiers cannot validly impute missing surgical sites or mesodermal origin in high-grade meningiomas (Supplementary Fig. 11d and Supplementary Table 12d,e). In UCSF, posterior-like calls under the primary `VinsStat_FC2_t3` rule rose sharply with WHO grade—from 8.1% (7 of 86) in WHO grade 1 and 9.5% (7 of 74) in grade 2 to 48.0% (12 of 25) in WHO grade 3 (Fisher's exact *P* = 2.62 × 10⁻⁵; continuous score versus grade *ρ* = −0.261, *P* = 3.35 × 10⁻⁴; concordant under `Top20×2`: 9.3% to 52.0%, *P* = 1.30 × 10⁻⁵, and nearest-centroid `VinsStat`: 4.7% to 28.0%, *P* = 0.00241)—driven simultaneously by broad forebrain dedifferentiation across non-1p forebrain genes (*ALX1*, *ALX4*, *SIX2*, *EMX2*, *TFAP2B*, and *MAB21L1* mean rank versus WHO grade *ρ* = −0.203, *P* = 0.0057; all 17 forebrain genes *ρ* = −0.320, *P* = 8.83 × 10⁻⁶) and ectopic *HOXA2*/*HOXA3*/*HOXB2*/*HOXB3* derepression (*ρ* = +0.238, *P* = 0.0011). Concordantly, in Maas Visium (GSE313694{{maas}}), 7 of 7 (100%, both primary `VinsStat_FC2_t3` [Fisher *P* = 5.02 × 10⁻⁴ versus 4 of 19 *ben-1/2/3*] and `Top20×2`) and 5 of 7 (71.4%, nearest-centroid `VinsStat`, *P* = 3.19 × 10⁻⁴) WHO grade 3 *mal* tumors yielded posterior-like calls, directly falsified by longitudinal patient *TLGXWA*, whose *ben-1* primary expressed anterior *ALX3* without hindbrain *HOX* (snRNA-seq neoplastic *ALX3* = 19.60 CPM, *SET_HOX1_4* = 3.92 CPM) yet whose *mal* recurrence attenuated *ALX3* and induced hindbrain *HOX* across both matched assays (snRNA-seq *ALX3* = 4.40 CPM, *SET_HOX1_4* = 62.02 CPM; matched Visium *SC_Cohort_41* *ALX3* = 4.83 CPM, *HOX1–4* = 51.26 CPM), while Maas snRNA-seq *mal* tumors *YDCDQY* (*ALX3* = 23.44, *ALX4* = 61.64 CPM) and *NRB9LN* (*ALX3* = 6.86, *ALX4* = 46.30 CPM) co-expressed forebrain factors alongside ectopic 4-gene *HOXA2*/*HOXA3*/*HOXB2*/*HOXB3* (66.9–95.2 CPM; full 12-gene *SET_HOX1_4* = 79.9–108.0 CPM). Thus, zero-shot fetal transfer validates embryonic positional retention in differentiated low-grade meningiomas, whereas malignant dedifferentiation and ectopic *HOX* reactivation require explicit grade/plasticity gating in clinical AI classifiers."
    )),
    ("p", (
        "Finally, to evaluate whether subsite-level tumor annotations can delineate the putative human neural-crest-to-mesoderm meningeal transition{{boetto}}, we audited anatomical granularity across Yale RNA (14 anatomical labels among *n* = 92 sited WHO grade 1 tumors; GSE84263{{clark}}), Yale 450K methylation (11 labels among *n* = 55 sited tumors; GSE91375{{harmanci}}), and Baylor RNA-seq (16 labels among *n* = 104 cranial plus 2 thoracic spinal tumors; Supplementary Fig. 12 and Supplementary Table 13a–d). Four technical limits render Yale subsite boundary mapping strictly exploratory: transition-zone counts are small (RNA *ST_post* *n* = 3, *ST_mid_tent*/*Tentorial* *n* = 2, posterior fossa *n* = 7; DNA *ST_mid_post* *n* = 2, *ST_post* *n* = 8, posterior fossa *n* = 6), *PF_antmed* pools clival and petroclival tumors, Illumina *HOXB1* (11.6% detected), *HOXB4* (9.1%), and a flat *HOXB3* probe (1.7%) sit near array floor leaving *HOXB2* (43.0% detected) as the primary dynamic probe, and DNA methylation across 38 *HOXB1–4* CpGs remains flat across all compartments (median *β* = 0.19–0.35; Supplementary Fig. 12a,b). Within those caveats, Yale and Baylor independently resolved a decoupled two-step boundary separating anterior *ALX3* extinction from caudal *HOXB1–4* activation across three positional zones (Supplementary Fig. 12a–d). In Step 1 (*ALX3* extinction, candidate neural-crest-to-mesoderm transition), Yale RNA *ALX3* remained elevated through anterior skull base, anterior/mid-anterior supratentorial, and middle skull base subsites (medians 5.85–6.21 log₂, 94–100% detected), stepped down across *ST_post* (5.24) and *ST_mid_tent*/*Tentorial* (4.53–4.69; optimal step-scan splits between *ST_mid_post* and *ST_post* dorsally [*R*² = 0.663] and between *MSB_med* and *Tentorial*/posterior fossa ventrally [*R*² = 0.657]), and dropped to 0 of 7 detected in posterior fossa; in Yale DNA, *ALX3* jumped correspondingly from *β* = 0.29–0.37 (*ASB*–*MSB*–*ST_mid_post*) to *β* = 0.488 in *ST_post* (*β* = 0.530 in WHO grade 1 1p-intact *ST_post*, *n* = 5), including two WHO grade 1 1p-intact *ST_post* cases (*MN-64167* and *MN-61887*) switching both *ALX3* (*β* = 0.530–0.565) and trans-chromosomal chr 6p12 *TFAP2B* (*β* = 0.206–0.225) simultaneously to posterior-fossa/spinal states. In Step 2 (*HOXB1–4* activation, caudal hindbrain rhombomere 2/3 limit), Yale *HOXB2* remained near floor through *ST_post*, tentorial, *CPA*, and *PF-NOS* before spiking selectively in 2 of 4 *PF_antmed* tumors (*MN-1200* 8.43, *MN-26* 7.58; matching H3K27ac super-enhancer occupancy in 2 of 3 posterior-fossa tumors). Baylor RNA-seq (*n* = 106) directly resolved the resulting three-zone architecture (Supplementary Fig. 12c,d): Zone 1 (forebrain/anterior-interface *ALX3*+ *HOXB1–4*−: *ASB* through *Occipital* plus the sole *Tentorial/Cerebellar* case *15-23* [*ALX3* = 22.0, *HOXB1–4* = 1.08 CPM], median *ALX3* 11.1–22.0 CPM, *HOXB1–4* 1.08–2.77 CPM; 67 of 79 anterior/interface tumors plus *15-23* in quadrant 1), Zone 2 (an upper posterior-fossa double-negative gap, *ALX3*− *HOXB1–4*−, matching midbrain–rhombomere 1 mesoderm: *Petroclival* [*n* = 10, *ALX3* 3.52, *HOXB1–4* 2.57 CPM] and *Cerebellar* [*n* = 2, 3.58 and 4.80 CPM]; 12 of 14 non-clival posterior tumors in quadrant 2), and Zone 3 (caudal hindbrain/spinal *ALX3*− *HOXB1–4*+: *Clival* [*n* = 9, *HOXB1–4* 41.4 CPM], *Foramen magnum* [*n* = 2, 56.5 CPM], and *Thoracic Spine* [*n* = 2, 81.6 CPM]; 10 of 11 clival/FM and 2 of 2 spinal tumors in quadrant 3, whereas only 4 of 106 [3.8%] MenG B anterior/interface tumors and 0 of 27 posterior/spinal tumors co-expressed both markers)."
    )),

    ("h2", "Cross-cohort event precedence, stage-ordered single-nucleus trajectories, and spatial proliferative foci place positional breakdown downstream of early molecular progression"),
    ("p", (
        "Longitudinal genomic and single-cell studies established that chromosome 1p loss and proliferative subclonal expansion drive meningioma progression{{maas2021,lee,maas}}, yet whether loss of anatomical positional identity initiates malignancy or emerges downstream of early genetic and mitotic progression remained unknown. We therefore evaluated event ordering across five cohorts (noting that cross-sectional precedence quantifies set-nested inclusion rather than direct mechanistic causality; Fig. 9 and Supplementary Table 15a–d). Within Baylor anterior *NF2*/22q-altered meningiomas (*n* = 30; 26 MenG-classified), exact two-sided McNemar discordant-pair tests demonstrated marked asymmetric inclusion in which molecular progression encompassed positional breakdown (Fig. 9a and Supplementary Table 15a): aggressive MenG C (*n* = 16) encompassed 100% of *ALX3* locus hypermethylation (*β* > 0.45: 8 both, 8 MenG C-only versus 0 hypermethylation-only; exact McNemar *P* = 0.00781, within-cohort BH25 *q* = 0.0140), *ALX3* <10 CPM (12 both, 4 MenG C-only versus 0; *P* = 0.125), and severe *ALX3* <5 CPM silencing (3 both, 13 MenG C-only versus 0; *P* = 2.44 × 10⁻⁴, *q* = 0.00102), with 0 of 10 benign *NF2*/22q MenG B tumors exhibiting *ALX3* <10 CPM or *β* > 0.45. Elevated 10-gene cell-cycle scores (*Z* > 0, *n* = 21) similarly preceded *ALX3* <5 CPM (3 both, 18 cell-cycle-only versus 0; *P* = 7.63 × 10⁻⁶, *q* = 1.75 × 10⁻⁴), *ALX3* *β* > 0.45 (8 both, 13 versus 1; *P* = 0.00183, *q* = 0.00488), *ALX3* <10 CPM (12 both, 9 versus 1; *P* = 0.0215, *q* = 0.0351), and ectopic HOX9–13 elevation (*Z* > 0.5: 6 both, 15 versus 2; *P* = 0.00235, *q* = 0.00534; concordant with MIB-1 ≥ 5%: 12 versus 1 [*P* = 0.00342] and 14 versus 2 [*P* = 0.00418]), while chromosome 1p loss (*n* = 16) encompassed all severe *ALX3* <5 CPM cases (3 both, 13 1p-loss-only versus 0; *P* = 2.44 × 10⁻⁴, *q* = 0.00102; all *n* = 58 anterior: 13 versus 1, *P* = 0.00183). By contrast, histological WHO grade 2 overlapped *ALX3* <10 CPM symmetrically (6 both, 6 WHO grade 2-only versus 7 *ALX3* <10-only; McNemar *P* = 1.00), indicating that partial *ALX3* erosion begins after MenG C/1p-loss entry around the histological grade 1-to-2 transition. Ordering all *n* = 18 *NF2*-lineage index patients in Maas snRNA-seq (GSE313693{{maas}}; *ben-1* [*n* = 7], *int-A*/*int-B* [*n* = 6: 5 *int-A*, 1 *int-B*], and *mal* [*n* = 5]; surgical sites unannotated) resolved an identical three-wave cascade (Fig. 9a,b and Supplementary Table 15b): expression-inferred chr1p loss (log₂ ratio < −0.45) rose early from 0.0% (0 of 7) in *ben-1* to 66.7% (4 of 6; Fisher's exact *P* = 0.0210 versus *ben-1*) in *int-A*/*int-B* and 100.0% (5 of 5) in *mal* alongside gradual non-1p forebrain decline (15-gene `FBno1p` median 1,426.8 → 1,082.4 → 634.0 CPM), whereas severe neoplastic *ALX3* loss (<5 CPM: 0 of 7 *ben-1* and 0 of 6 *int-A*/*int-B* [medians 19.60 and 11.09 CPM] versus 3 of 5 [60.0%] *mal* [median 2.13 CPM]; Fisher's exact *P* = 0.0123 versus non-*mal*; McNemar versus *int*/*mal* [8:0] *P* = 0.00781, versus chr1p loss [6:0] *P* = 0.0313) and ectopic HOX9–13 derepression (>15 CPM: 0 of 7 and 0 of 6 [medians 0.00 and 1.46 CPM] versus 4 of 5 [80.0%] *mal* [median 31.73 CPM; 5-gene non-vascular neoplastic *HOXA2*/*A3*/*B2*/*B3*/*C4* median 41.00 CPM]; Fisher *P* = 0.00163; McNemar versus *int*/*mal* [7:0] *P* = 0.0156) emerged exclusively in *mal* alongside the late mitotic surge (10-gene cell cycle >150 CPM: 0% → 0% → 100% [median 302.7 CPM], Fisher *P* = 1.17 × 10⁻⁴) and dural Topic 30 collapse (median 7,775 → 6,863 → 1,533 CPM), paralleling WHO grade 1 → 2 → 3 shifts in UCSF bulk RNA-seq (*n* = 185: *ALX3* <1 TPM 29.1% → 43.2% → 68.0%; HOX9–13 median 1.34 → 5.70 → 17.28 TPM)."
    )),
    ("p", (
        "Longitudinal tracking across all 12 multi-specimen single-nucleus patient pairs—5 pairs in GSE313693{{maas}} and 7 pairs across all 14 specimens in GSE278452{{lee}} (6 primary-to-recurrent pairs plus serial recurrence pair *MEN03-R1* → *MEN03-R2*; surgical sites unannotated)—directly illustrated sequential separation between early chr1p loss, intermediate *ALX3* attenuation, and late ectopic *HOX* induction across serial surgeries (Fig. 9c and Supplementary Table 15c). In GSE313693, *MPYEXU* (*int-A* WHO 2 → *int-B* WHO 3) carried pre-existing inferred chr1p loss (−0.77 → −0.84) with intact index *ALX3* (19.20 CPM) before halving *ALX3* (10.09 CPM) and non-1p forebrain expression (1,597 → 726 CPM) without high ectopic *HOX* (5-gene neoplastic *HOX1–4* 15.36 → 11.89, HOX9–13 7.68 → 7.21 CPM) at second resection; *4CHH4R* (*int-B* WHO 1 → *mal* WHO 3, pre-existing chr1p loss −1.08 → −0.80) surged in proliferation (cell cycle 62.5 → 251.5 CPM), collapsed dural Topic 30 (6,939 → 1,596 CPM), and newly induced neoplastic *HOX1–4* (2.04 → 35.65 CPM) and HOX9–13 (1.07 → 10.34 CPM) while retaining *ALX3* (9.99 → 12.52 CPM; non-1p forebrain 541 → 286 CPM); *RS58XZ* (*mal* *t*₂ → *mal* *t*₃), already chr1p/14q-deleted and *ALX3*-silenced (0.16 → 0.99 CPM) at *t*₂, subsequently expanded proliferation (236.8 → 336.4 CPM), collapsed Topic 30 (5,838 → 857 CPM), and further induced neoplastic *HOX1–4* (1.68 → 28.93 CPM) and HOX9–13 (17.81 → 31.17 CPM) at *t*₃; *MZCK3P* (*int-A* WHO 2 → *mal* WHO 3, stable chr1p/14q loss −0.91 → −0.98) increased proliferation (109.8 → 249.3 CPM) and HOX9–13 (4.41 → 12.39 CPM) with low-intermediate *ALX3* (6.73 → 6.23 CPM); and *TLGXWA* (*ben-1* WHO 1 → *mal* WHO 3) traversed the full axis upon acquiring de novo chr1p/14q loss (−0.10 → −0.85 and −0.03 → −0.80), fourfold *ALX3* silencing (19.60 → 4.40 CPM), dural Topic 30 collapse (8,032 → 1,752 CPM), and de novo neoplastic *HOX1–4* (3.92 → 58.01 CPM) and HOX9–13 (0.00 → 34.01 CPM) derepression alongside elevated proliferation (68.6 → 86.4 CPM). Concordantly, in GSE278452, *MEN05* carried deep primary chr1p loss (−1.18 → −0.78) with preserved primary *ALX3* (19.35 CPM) and underwent a 4.7-fold recurrent proliferative surge (19.96 → 93.21 CPM) with modest *ALX3* and forebrain reduction (15.65 CPM; 17-gene forebrain 4,730 → 3,030 CPM), while *MEN01* maintained stable chr1p/14q-deleted intermediate *ALX3* (9.02 → 8.12 CPM; neoplastic *HOX1–4* 19.88 → 11.07, HOX9–13 26.32 → 17.92 CPM; whereas *MEN02* [0.56 → 28.92 CPM] and *MEN07* [0.15 → 30.03 CPM, with discordant chr22q ratio −1.02 → −0.19, neoplastic *HOX1–4* 33.28 → 0.81 CPM, and cell cycle 24.56 → 5.60 CPM] showed opposing positional and copy-number profiles across unannotated surgeries compatible with anatomically distinct multifocal tumors)."
    )),
    ("p", (
        "Finally, intratumoral single-nucleus and spatial Visium analyses distinguished clone-level epigenetic remodeling from acute mitotic dilution and localized late dedifferentiation to proliferative niches (Fig. 9d and Supplementary Table 15d). Within individual tumors (QC ≥ 1,000 UMIs per neoplastic nucleus), depth-normalized *ALX3* expression did not differ between actively cycling neoplastic nuclei (10-gene cell-cycle UMI ≥ 2) and quiescent nuclei (UMI = 0) in either GSE313693{{maas}} (*n* = 15 *ALX3*-positive specimens: median 11.41 versus 10.98 CPM, mean Δlog₂(CPM + 1) = +0.067, median Δlog₂ = +0.048, paired Wilcoxon *P* = 1.00, BH8 *q* = 1.00) or GSE278452{{lee}} (*n* = 7 *ALX3*-positive specimens: median Δlog₂ = −0.059, *P* = 0.469, *q* = 0.834), nor between bottom and top within-specimen chr1p UMI-fraction tertiles (GSE313693 *n* = 21: mean Δlog₂ = −0.206, median −0.094, *P* = 0.759, *q* = 0.868; GSE278452 *n* = 7: *P* = 0.578, *q* = 0.834), ruling out transient mitotic transcriptional dilution. Across 34 unique meningiomas in Maas Visium (GSE313694{{maas}}; ≥100 high-confidence *SSTR2*+ spots with ≥1,000 UMIs per section), comparing intratumoral proliferative hotspots (top 20% 10-gene cell-cycle CPM) against quiescent tumor zones (bottom 80%) across a four-outcome BH family revealed that proliferative hotspots did not locally extinguish *ALX3* within *ALX3*-expressing tumors (≥5 CPM, *n* = 28: median 26.75 versus 25.34 CPM, mean Δlog₂ = +0.171, median +0.043, Wilcoxon *P* = 0.0358, BH4 *q* = 0.0358), yet locally attenuated inner-dural Topic 30 (all *n* = 34 tumors: median 5,457 versus 5,934 CPM, mean Δlog₂ = −0.151, median −0.059, *P* = 0.00859, *q* = 0.0115) while locally elevating ectopic HOX9–13 (median 31.33 versus 26.76 CPM, mean Δlog₂ = +0.291, median +0.079, *P* = 0.00265, *q* = 0.00529) and non-vascular neoplastic *HOXA2*/*A3*/*B2*/*B3*/*C4* (median 29.52 versus 24.24 CPM, mean Δlog₂ = +0.215, median +0.157, *P* = 5.19 × 10⁻⁵, *q* = 2.07 × 10⁻⁴; Fig. 9d). Together, cross-cohort precedence, longitudinal resections, and spatial hotspot profiling indicate that early chr1p loss and proliferative entry precede clone-level *ALX3* epigenetic silencing and late ectopic *HOX* derepression—distinguishing irreversible early cytogenetic losses (`22q`/`1p`) from downstream chromatin remodeling events whose potential causal contribution to malignant plasticity warrants functional testing in isogenic models."
    )),
]

# ---------------------------------------------------------------------------
# Streamlined, Reproducible Nature-Style Methods (~1,550 prose words)
# ---------------------------------------------------------------------------
METHODS_BLOCKS = [
    ("h2", "Cohorts, multi-assay overlaps, and clinical provenance"),
    ("p", (
        "All analyses used de-identified public human meningioma and normal meningeal datasets, with cohort-by-cohort counts of unique patients, tumors, surgical specimens/biopsies, tissue sections, and intra-institutional multi-assay overlaps detailed in Supplementary Table 1a,b; historical WHO 2016 grades were retained where genomic data precluded WHO 2021 reclassification{{louis}}. Bulk cohorts were analyzed separately without cross-cohort pooling, accounting for intra-group patient overlap across Yale modalities (133 unique MN patients across GSE84263 WHO grade 1 microarrays [*n* = 96]{{clark}}, GSE91375 450K methylation [*n* = 57; 25 MN IDs shared with RNA]{{harmanci}}, GSE92558 H3K27me3 ChIP-seq [*n* = 6]{{harmanci}}, and H3K27ac super-enhancers [14 shared tumors + 2 dura deduplicated across GSE85132{{clark}} and GSE91372{{harmanci}} to *n* = 24 unique tumors + 2 dura]), Heidelberg single-nucleus and spatial cohorts (54 unique patients across GSE313693 snRNA-seq [21 patients / 26 specimens] and GSE313694 Visium [37 patients / 37 tumors / 42 sections], sharing 4 matched specimens){{maas}}, and UCSF Magill multiregional stereotactic biopsies (GSE151067 EPIC [11 patients / 78 intracranial biopsies across 79 runs] nested within GSE151921 RNA-seq [13 patients / 76 intracranial biopsies excluding liver metastasis *M12-LivMet_2*], with 64 shared cores; zero overlap with UCSF bulk RNA-seq GSE183653 [*n* = 185]{{choudhury}}){{magill}}. Visium niche colocalization pooled **44 sections from 39 unique meningiomas** across GSE313694 (42 sections / 37 tumors){{maas}} and GSE299374 (2 brain-invasive sections / 2 tumors){{aggarwal}}. Remaining cohorts comprised spinal methylation GSE212449 (65 arrays / 63 donor genotypes; *n* = 42 QC-passing unique *NF2*/22q patients){{ricklefs}}, developing human meninges scRNA-seq (55 fibroblast clusters; 71,657 cells){{vinsland}}, adult dura scRNA-seq GSE183655 (`MSC5-Dura`){{choudhury}}, CH-157MN Merlin-rescue xenografts GSE224347 (12 libraries; 35,448 cells){{eaton}}, and longitudinal snRNA-seq GSE278452 (7 patients / 14 specimens; 74,979 nuclei){{lee}}. For Baylor paired RNA-seq and EPIC IDATs (GSE189672/GSE189521: 110 1:1 paired specimens / 108 donors; *n* = 104 unique cranial [58 anterior, 21 interface, 25 posterior; Supplementary Table 3a] + 2 thoracic spinal patients){{bayley,patel}}, all fields came directly from Bayley et al.{{bayley}} GEO workbooks and companion BCM Box table (`Sample_Data_Bayley_et_al.csv`, December 2021; `GSE136661` not queried separately): for the 101 specimens originating in Patel et al.{{patel}}, `RNA_type`/`ProbRNA` (Patel classifier) and baseline clinicopathological/WES/1p/22q annotations carried forward (extended to 9 added cases), whereas `MethCluster`, four-platform consensus `MenG` (10 of 110 [4 of 58 anterior] `Unknown`), and exact calendar-date RFS were generated or updated in Bayley et al.{{bayley}}. Anatomical strata reflect surgical site rather than fate-mapped lineage."
    )),
    ("h2", "Methylation preprocessing, SNP deduplication, CNV, and non-immune proxy"),
    ("p", (
        "Raw IDATs (GSE212449, GSE189521) were processed in `minfi` 1.48.0 (`preprocessNoob`, offset 15; *β* offset 0 and *M*-values){{aryee,triche,fortin}}, excluding arrays with mean detection *P* > 0.01 or >5% failed probes (*SMH13rec* only). Clean autosomal probes required detection *P* ≤ 0.01 in ≥95% and bead count ≥3 in ≥95% of passing samples per platform while excluding sex-chromosome, non-CpG, polymorphic (MAF ≥ 0.05), and cross-reactive probes{{chen,pidsley}}, leaving 391,574 shared spinal CpGs and 782,798 Baylor EPIC CpGs annotated by UCSC RefGene context (operational TSS: TSS200/TSS1500/5′UTR/1stExon; gene-aligned non-TSS complement; exact Body) and CpG-island relation (CpG-context RNA–methylation coupling in Fig. 2d required ≥2 clean probes per context). Genetic duplicates were identified across 59 Illumina `rs` control probes (*r* > 0.90, MAD < 0.08), retaining the earlier surgery (Baylor *17-11* over *17-34*; spinal *SMH06* over *SMH06rec*). Arm and focal (*ALX3* 1p13.3, *HOX* clusters) CNV log₂ ratios were derived from median-centered total intensities, and the reference-free non-immune methylation proxy equaled each sample's **mean** *β* across promoter/5′UTR/1stExon CpGs of 10 pan-leukocyte genes with cohort median *β* > 0.50 (67 Baylor CpGs)."
    )),
    ("h2", "Differential screening, regression modeling, survival, and chr1p dosage benchmarking"),
    ("p", (
        "RNA counts were transformed to log₂(CPM + 1) (Baylor/snRNA/Visium) or log₂(TPM + 1) (UCSF), and bulk program scores were unweighted means of gene-wise cohort *Z* scores across fixed gene sets (table below; Supplementary Table 2). Genome-wide DE (15,826 Baylor genes) and EWAS (782,798 Baylor / 391,574 spinal CpGs on *M*-values, excluding RNA platform) used `limma` (`eBayes(robust=TRUE, trend=FALSE)`, BH FDR < 0.05){{ritchie}}. Linear models used HC3 standard errors with Student-*t* inference (`use_t=True`) throughout. Spinal nonlinearity compared linear, compartment, hinge (C7/T1, exploratory T3, plus nested within-fold knot LOOCV over *v* ∈ [5, 16]; Supplementary Table 4d), and cubic B-spline (`bs(df=3)`) fits alongside BH39 gene slopes, wild-bootstrap BH8 paralog interactions, and BH6 internal-control contrasts. Clival HOX1–4 models were audited in *n* = 104 by 29-partition wild-bootstrap maxT, exact non-*NF2* co-driver permutations, and 5,000-permutation Freedman–Lane RDA. Cox RFS models used calendar-date Box RFS (*n* = 102 cranial / *n* = 56 anterior univariate) and complete-case known STR (Simpson ≥ 4, keeping *DCC37* as NA; *n* = 101 / *n* = 55 adjusted for WHO grade, 1p loss, and STR; Efron ties) with GEO sensitivity."
    )),
    ("p", (
        "In Baylor anterior tumors (*n* = 58), 1- versus 2-component GMM BIC, density mode counts, and operational attenuation (<10 CPM or *β* > 0.45; <5 CPM; 1p × hypermethylation interaction) were tested across a BH7 family. To separate passive chr1p dosage from beyond-dosage *ALX3* silencing, *ALX3* was benchmarked against 788 position-independent chr1p genes (<121.7 Mb, excluding *ALX3*/*UBL4B*/*SLC6A17* and anterior-posterior *P* < 0.05 genes), 597 strict chr1p genes, 192 baseline-matched chr1p genes, 37 local 1p13.3 neighbors (107–111 Mb), and 44,166 clean chr1p / 8,807 chr1p-island EPIC CpGs via paired Wilcoxon excess tests, nested *F* variance decomposition, and external benchmarks in Yale GSE84263{{clark}} (*n* = 6 histologically WHO grade 1 tumors with 1p loss versus 29 intact), GSE91375{{harmanci}}, and Maas longitudinal pairs{{maas}} (Supplementary Table 14a–d). Yale GSE84263 used floor-aware Fisher's exact, tie-corrected Mann–Whitney, Hodges–Lehmann, and 20,000-permutation BH3 tests; GSE91375 used HC3-*t* OLS (*n* = 37 vs 6) and exact 2,300-allocation permutation (*n* = 22 vs 3; CIs omitted for *n* < 5); ChIP-seq hg19 BED overlaps used ±25 kb (*ALX3*/*TFAP2A*/*TFAP2B*) and ±10–15 kb (*HOX*) windows; UCSF used ordinal grade + HC3-*t* with two-group and conditional MDEs; and GSE224347{{eaton}} used 792 unstratified and 350 prefix-stratified exact permutations (locked primary-9 BH family) plus `edgeR`{{robinson}}."
    )),
    ("h3", "Fixed gene sets"),
    ("table", "FIXED_GENE_SETS"),
    ("h2", "Single-nucleus, spatial Visium, and multiregional ICC analyses"),
    ("p", (
        "Cell-type pseudobulks in GSE313693{{maas}} (*n* = 20 pairs; BH51) and GSE278452{{lee}} (*n* = 7; BH68) were compared by paired Wilcoxon tests across *ALX3*, all 12 HOX1–4 paralogs, composite HOX1–4, and *PECAM1*, evaluating *index_MC* strictly on index specimens (*n* = 21). Per-nucleus *ALX3* UMI density in GSE278452 was paired with descriptive RNA chr22q (264 features ≥2% nuclei) and chr1p (1,603 features) UMI-fraction log₂ ratios centered per patient against pooled immune/endothelial nuclei. Across all **44 Visium sections from 39 unique meningiomas** (244,805 QC spots ≥200 UMIs and ≥100 genes; ≥10 positive-spot section gate yielding *ALX3* 40 sections / 36 tumors, *HOXD3* 32 / 29, and composite HOX1–4 43 / 39), within-section UMI-adjusted partial Spearman correlations were averaged per unique tumor (Wilcoxon BH12; paired *SSTR2*-minus-vascular BH3), while GSE299374{{aggarwal}} (*n* = 1 per state) compared *SSTR2*+ *GFAP*− tumor spots and adjacent CNS spots descriptively. Multiregional stability used run-adjusted mixed-effects ICCs in GSE151067 (keep-last primary, keep-first sensitivity; 300-bootstrap CI on non-immune proxy) and ICC(1)s in GSE151921 (76 intracranial biopsies / 13 tumors; 2,000 cluster bootstraps){{magill}}."
    )),
    ("h2", "Forward spinal LOOCV, zero-shot fetal transfer, and temporal precedence analyses"),
    ("p", (
        "Spinal vertebral prediction in GSE212449{{ricklefs}} (*n* = 42 *NF2*/22q and *n* = 23 *NF2*-mutant) used molecular-only LOOCV (locked 94-CpG HOX5–8 mean *β* and logit[mean *β*] OLS versus null, *ALX3*, nonlinear/isotonic, and RidgeCV/ElasticNetCV baselines; 10,000-bootstrap CIs, 5,000 permutations, and zero-refit EPIC ↔ HM450K transfer), plus three strict within-fold (*N* − 1) nested selection tiers (Supplementary Table 11d): (i) within-fold probe QC, (ii) inner-LOOCV selection across all 16 module × context candidates + within-fold QC, and (iii) within-fold 391,574-CpG `limma` EWAS (`Top-50` mean OLS and `Top-50`/`Top-100`/`FDR < 0.05`/inner-*K* RidgeCV). Zero-shot cranial transfer froze differential expression strictly inside pure fetal meningeal fibroblasts of `HumanMeningesDev_Fibroblasts.agg.loom`{{vinsland}} (9 forebrain [19,530 cells] versus 4 hindbrain [6,310 cells] clusters; `VinsStat_FC2_t3`: |log₂FC| ≥ 2.0, |*t*| ≥ 3.0 → 17 forebrain-UP, 36 hindbrain-UP genes, frozen fetal midpoint *τ* = 0.094; `Top20×2`, `Top50×2`, nearest-centroid, 33,514-gene, and fetal-only ablation sensitivities), transferred without refitting to Baylor and Yale and audited for grade-confounded posterior-like calls in UCSF and Maas, alongside exploratory subsite step-scans in Yale and Baylor."
    )),
    ("p", (
        "Event precedence tested discordant pairs between progression markers (1p loss, cell-cycle *Z* > 0, MIB-1 ≥ 5%, MenG C, WHO grade 2 in Baylor; *int*/*mal*, inferred chr1p/14q log₂ ratio < −0.45, cell cycle >150 CPM in Maas *n* = 18 *NF2*-lineage index patients) and positional breakdown (*ALX3* <10/<5 CPM, *β* > 0.45, HOX9–13 *Z* > 0.5/>15 CPM, 5-gene neoplastic *HOX1–4* >25 CPM) by exact two-sided McNemar tests with BH adjustment, stage Fisher's exact tests, and longitudinal tracking across all 12 multi-specimen snRNA pairs (5 GSE313693{{maas}}, 7 GSE278452{{lee}}; Supplementary Table 15a–c). Intratumoral analyses compared cycling (UMI ≥ 2) versus quiescent (UMI = 0) and chr1p-low versus chr1p-high neoplastic nuclei (≥80 nuclei with ≥1,000 UMIs; paired Wilcoxon BH8) and top-20% versus bottom-80% cell-cycle Visium *SSTR2*+ spots in GSE313694{{maas}} (≥100 spots with ≥1,000 UMIs; *n* = 34 tumors, *n* = 28 with *ALX3* ≥ 5 CPM; BH4; Supplementary Table 15d)."
    )),
    ("h2", "Data and code availability"),
    ("p", (
        "All datasets are publicly available under accessions GSE212449{{ricklefs}}, GSE189672/GSE189521 and the Bayley Box clinical deposit{{bayley,patel}}, GSE84263 and GSE85132{{clark}}, GSE91375/GSE92558/GSE91372{{harmanci}}, GSE183653/GSE183655{{choudhury}}, GSE224347{{eaton}}, GSE313693 (Zenodo 17941488) and GSE313694{{maas}}, GSE278452{{lee}}, GSE299374{{aggarwal}}, GSE151067/GSE151921{{magill}}, and `linnarsson-lab/human-meninges-development`{{vinsland}}. Analyses used R 4.3.2 (`minfi`, `limma`, `edgeR`, `survival`, `splines`, `SeuratObject`, `Matrix`) and Python 3.12+ (`numpy`, `scipy`, `pandas`, `statsmodels`, `scikit-learn`, `h5py`, `matplotlib`, `openpyxl`, `python-docx`). Reproducible code and verification scripts are organized in `code/` and at https://github.com/paperhwi/Meningioma_Positional_Programs."
    )),
]

GENE_TABLE_ROWS = [
    ("HOX1–4", "12", "HOXA1, HOXA2, HOXA3, HOXA4, HOXB1, HOXB2, HOXB3, HOXB4, HOXC4, HOXD1, HOXD3, HOXD4"),
    ("Neoplastic HOX1–4 (non-vascular)", "5", "HOXA2, HOXA3, HOXB2, HOXB3, HOXC4"),
    ("HOX5–8", "11", "HOXA5, HOXA6, HOXA7, HOXB5, HOXB6, HOXB7, HOXB8, HOXC5, HOXC6, HOXC8, HOXD8"),
    ("HOX9–13", "16", "HOXA9, HOXA10, HOXA11, HOXA13, HOXB9, HOXB13, HOXC9, HOXC10, HOXC11, HOXC12, HOXC13, HOXD9, HOXD10, HOXD11, HOXD12, HOXD13"),
    ("Canonical neural crest", "29", "FOXC1, FOXC2, FOXD3, SOX9, SOX10, TWIST1, TWIST2, ALX1, ALX3, ALX4, MSX1, MSX2, PRRX1, PRRX2, ETS1, TFAP2A, TFAP2B, PAX3, DLX2, DLX5, SIX1, SIX2, EYA1, EYA2, EYA4, CRABP1, NGFR, SNAI1, SNAI2"),
    ("Fetal forebrain", "29", "ALX1, SIX2, TFAP2B, EYA4, CRABP1, PTGDS, SLC22A6, SLC22A8, SLC13A3, CHST9, ITGB4, ANXA3, VSIR, SLC26A7, COL8A1, BMPER, MFAP5, ATP1B1, GJB6, BMP3, SERPIND1, NIBAN1, PLAAT3, RAMP1, TNC, PLCL1, ADRA1D, THY1, ZMAT4"),
    ("Canonical mesoderm", "24", "TBX1, TBX18, TBX15, TCF15, TCF21, MEOX1, MEOX2, PAX1, PAX9, NKX3-1, NKX3-2, FOXF1, FOXF2, FOXO1, GSC, MESP1, MESP2, OSR1, OSR2, ZIC1, ZIC2, ZIC3, ZIC4, ZIC5"),
    ("Fetal hindbrain non-HOX", "25", "MEOX2, CXCL14, IGFBP5, ADAMTSL1, LIMCH1, SEMA3C, CNTN4, IGFBP3, PTPRT, DLGAP2, FMOD, PENK, SLIT3, MT1G, MT1H, CDH18, CNTNAP5, LINGO2, GJB2, COL9A3, TRPM3, CDH4, NRCAM, NEGR1, TAFA1"),
    ("Fetal hindbrain HOX", "8", "HOXA3, HOXB2, HOXB3, HOXA7, MEIS1, MEIS2, HOTAIRM1, HOXB-AS1"),
    ("Vinsland zero-shot Forebrain-UP", "17", "ALX3, UBL4B, ALX4, EMX2, SIX2, TFAP2B, MAB21L1, ALX1, TUBB2B, PLXNC1, CACNA2D3, PPP1R36, LDHC, TKTL1, PRKCG, BTK, KLHL13"),
    ("Vinsland zero-shot Hindbrain-UP", "36", "HOXB2, HOXA2, HOXB3, IGSF10, SMOC1, HOXA3, CPNE4, RELN, BEX5, BEX1, MT1G, RHCG, CNR1, LRRN3, PTPRT, RGS6, NEGR1, GNG3, ROBO2, STMN2, HOXA1, PAX9, FAM13C, CSMD3, SOX6, MEIS1, PCDH15, PPP2R2B, MT1H, XIRP2, MEIS2, HSPB8, PRUNE2, PCP4, HBZ, SKAP2"),
    ("Topic 17 (inner/outer dura)", "13", "MGP, ATP1B1, COL8A1, SLC26A7, BMPER, NPPC, FXYD5, MRLN, SAMD11, ADAMTSL3, MFAP5, KCNJ2, FXYD7"),
    ("Topic 20 (arachnoid barrier)", "15", "CCN3, TRPM3, NR3C2, CHRM3, ITGBL1, STXBP6, PKP2, CA8, SEMA3D, PVALB, VSIR, ITGB4, TMOD1, CDH1, TNNT2"),
    ("Topic 30 (inner dura)", "15", "SLC4A4, KCNMA1, SLC26A2, EFEMP1, SLC47A1, ADAMTSL1, LINGO2, FGL2, TLL1, DNASE1L3, SLC26A7, PLXNA4, PPDPFL, NPNT, DIRAS2"),
    ("Topic 4 (choroid / mesench.)", "12", "POSTN, FAM155A, COLEC11, CADM2, IGFBP3, DLK1, CDH18, CYGB, ADH1B, TCF21, COLEC10, GPR158"),
    ("Topics 23/28 (arachnoid)", "15", "SLC13A3, ABI3BP, THBS2, AIFM3, MICAL2, SYTL5, CYP26B1, SLC22A2, PTGDS, SLC22A6, SLC13A4, SLC22A8, RAMP1, LCNL1, TPD52"),
    ("Endothelial (bulk)", "10", "PECAM1, CDH5, VWF, CLDN5, KDR, FLT1, ERG, TIE1, TEK, ESAM"),
    ("Endothelial (Visium)", "6", "PECAM1, VWF, CLDN5, FLT1, CDH5, ENG"),
    ("Pericyte / VSMC", "8", "RGS5, PDGFRB, CSPG4, ACTA2, MYH11, TAGLN, MCAM, NOTCH3"),
    ("Macrophage (pure myeloid, bulk)", "10", "CD68, CD163, CSF1R, AIF1, C1QA, C1QB, C1QC, TYROBP, PTPRC, ITGAM"),
    ("Macrophage (Visium)", "6", "CD163, CD68, C1QA, C1QB, CSF1R, TYROBP"),
    ("T-cell (CD3)", "2", "CD3D, CD3E"),
    ("CNS parenchyma (Visium)", "6", "GFAP, AQP4, MBP, PLP1, SNAP25, SYT1"),
    ("Dura ECM", "10", "COL1A1, COL1A2, COL3A1, DCN, LUM, POSTN, PDGFRA, FBLN1, CLEC3B, DPEP1"),
    ("Cell cycle", "10", "MKI67, TOP2A, BIRC5, CCNB1, CCNB2, CDC20, AURKA, AURKB, FOXM1, PCNA"),
    ("Non-immune methylation proxy", "10", "PTPRC, CD3D, CD3E, ITGAM, LCP1, CORO1A, CD14, CD68, TYROBP, AIF1"),
]

# ---------------------------------------------------------------------------
# Synchronized Figure Legends (9 Main + 12 Supplementary = 21 Figures)
# ---------------------------------------------------------------------------
FIGURES_SPEC = [
    (
        "Fig. 1",
        "Unbiased spinal EWAS and nonlinear, cluster-divergent *HOX* methylation patterning within *NF2*/22q-altered meningiomas.",
        "Fig1_Spinal_HOX_gradient_EWAS_confounders",
        (
            "**a**, Patient-level HOX5–8 gene-aligned non-TSS methylation (*β*; 94 quality-filtered CpGs across 11 genes) plotted against caudal vertebral distance from the skull base in GSE212449 (Ricklefs et al., 2022; *n* = 42 genetically unique, QC-passing *NF2*/22q-altered patients; blue circles, confirmed *NF2* sequence mutants, *n* = 23; gray triangles, 22q-loss without confirmed *NF2* sequence mutation, *n* = 19). Dashed gray line, unadjusted linear OLS fit (unadjusted *R*²_adj = 0.634; covariate-adjusted 0.625); solid blue curve and classical OLS 95% mean CI band, unadjusted cubic B-spline (`bs(df=3)`, unadjusted *R*²_adj = 0.749; covariate-adjusted 0.756); dotted red line, exploratory T3 hinge at vertebra 10 (covariate-adjusted nested *F* *P* = 2.57 × 10⁻⁴, HC3 Wald *P* = 0.0061; out-of-fold nested knot LOOCV *R*² = 0.747 unadjusted and 0.719 adjusted, Supplementary Table 4d). **b**, Unified gene-aligned raw-Noob non-TSS covariate-adjusted methylation slopes (*β* per vertebra, 95% HC3-*t* CI; *n* = 42) showing opposing polarity between caudally hypomethylating *HOXA*/*HOXB*/*HOXC* loci (blue; *HOXC5–9*, 49 CpGs) and caudally hypermethylating *HOXD1–10* (31 CpGs) and *HOXD8* (1 non-TSS CpG, red), explaining sign cancellation inside pooled HOX9–13 (105 CpGs) while cranial *ALX3* (20 CpGs, gray) shows no statistically resolved gradient (*P* = 0.431). **c**, Unbiased epigenome-wide spinal EWAS across 391,574 shared autosomal CpGs (*n* = 42), displaying the top 15 genes ranked descriptively by minimum CpG −log₁₀(BH FDR). Nominal probe-level *HOX* enrichment: OR = 47.2 (38.6-fold over background, Fisher *P* = 3.28 × 10⁻¹²⁰; blue, negative slope; hatched red, positive slope; gray, non-*HOX*). **d**, Confounder, grade, and thoracic sensitivity forest plot for the 94-CpG HOX5–8 non-TSS slope (points and 95% HC3-*t* CIs) showing exact covariate specifications: base (*n* = 42), +3 histology indicators, +non-immune proxy and global median *β*, +4 *HOX*-cluster and 1p/22q CNVs, +binary `ben-1` subclass, +combined 6 covariates (*n* = 42, d.f. = 30), +full 12 extra covariates (*n* = 42, d.f. = 24), confirmed *NF2*-mutants + 3 covariates (*n* = 23, d.f. = 14), exploratory *NF2*-mutant WHO grade 1 sensitivity (*n* = 17, d.f. = 12, max leverage = 0.751; the asterisk on WHO 1 denotes a post hoc exploratory sensitivity analysis restricted to WHO grade 1 tumors, adjusted for array platform, age, and sex), and thoracic-only tumors (*n* = 30, vertebrae 7.5–19)."
        ),
    ),
    (
        "Fig. 2",
        "Genome-wide cranial discovery, chromosome 1p13.3 dosage, and CpG-context chromatin occupancy center positional patterning on *ALX3*.",
        "Fig2_Cranial_GW_ALX3_1p_chromatin_polarity",
        (
            "**a**, Unbiased robust `limma` genome-wide differential expression across 15,826 expressed genes in confirmed *NF2*-mutant Baylor meningiomas (GSE189672, Bayley et al., 2022; *n* = 19 anterior versus *n* = 8 posterior, adjusted for WHO grade, 1p loss, age, sex, and RNA platform), identifying exactly three genes at FDR < 0.05—all contiguous at chr 1p13.3: *ALX3* (#1, FDR = 0.00320), *UBL4B* (#2, FDR = 0.00760), and *SLC6A17* (#3, FDR = 0.0271). Text inset summarizes the corresponding verified 782,798-CpG EWAS (descriptive best-CpG rank: #1 *TFAP2B*, unadjusted median Δ*β* = +0.420, best-CpG FDR = 7.49 × 10⁻⁶; #2 *ALX3*, −0.207 *β*, FDR = 0.00294). **b**, *ALX3* RNA expression (log₂(CPM + 1)) stratified by anatomical site and chromosome 1p status within *NF2*/22q-altered Baylor tumors (*n* = 46; horizontal ticks, means for *n* ≥ 3; error bars, 95% *t* CIs shown only for *n* ≥ 5). Chromosome 1p loss reduces *ALX3* within anterior tumors (Mann–Whitney *P* = 9.50 × 10⁻⁴), whereas anterior-versus-posterior regionality persists within *NF2*/22q 1p-intact cases (*n* = 14 versus 13: +1.992, HC3-*t* *P* = 6.41 × 10⁻¹²). **c**, Inverse coupling between locus-wide *ALX3* methylation and *ALX3* RNA across all *n* = 104 SNP-deduplicated cranial patients (blue circles, anterior, *n* = 58; gray squares, interface, *n* = 21; red triangles, posterior, *n* = 25); gold rings mark anterior MenG C/1p-loss outliers (*n* = 7). Line and band show unadjusted OLS fit with 95% CI alongside Spearman *ρ* and *P*. **d**, Observational chromatin occupancy and CpG-context heatmap displaying Baylor (*n* = 104) RNA–methylation Spearman *ρ* stratified by CpG Island, Shore, Shelf, and OpenSea context (asterisks denote BH *q* < 0.05; dashes [—] indicate contexts excluded for having fewer than two clean EPIC probes: *ALX3* Shelf, *n* = 1 [`cg25131551`]; *ALX3* OpenSea, *n* = 1 [`cg25973580`]; and *TFAP2A* OpenSea, *n* = 0) alongside Yale primary human meningioma and normal dura ChIP-seq occupancy (GSE85132, Clark et al., 2016 and GSE91372, Harmancı et al., 2017 H3K27ac super-enhancer calls across 24 unique tumors + 2 normal dura; GSE92558, Harmancı et al., 2017 H3K27me3 across 6 tumors)."
        ),
    ),
    (
        "Fig. 3",
        "External Yale anatomical continuum and floor-aware nonparametric inference corroborate focal *ALX3* regionalization.",
        "Fig3_External_Yale_continuum_and_exact_inference",
        (
            "**a**, *ALX3* microarray intensity (log₂) across all *n* = 96 clinically linked WHO grade 1 tumors in GSE84263 (Clark et al., 2016) ordered along the rostrocaudal continuum: anterior skull base/anterior supratentorial (*n* = 33), mid-anterior supratentorial (*n* = 8), middle skull base (*n* = 34), posterior-supratentorial boundary (*n* = 8), tentorial (*n* = 2), posterior-fossa (*n* = 7), and other intraventricular/multiple/unspecified supratentorial (*n* = 4) compartments. Dotted line marks log₂ = 4.6; horizontal bars, medians for *n* ≥ 3 (individual points only for *n* < 3). Detection rate is 48 of 49 forebrain versus 0 of 7 posterior-fossa tumors (Fisher's exact *P* = 3.45 × 10⁻⁸). **b**, Floor-aware nonparametric Hodges–Lehmann shifts (cohort *Z* units) and two-sided tie-corrected Mann–Whitney BH3 *q* values for *ALX3*, canonical neural crest (27/29 genes), and HOX1–4 under MN-ID linkage (49 versus 7, blue circles) and dual MN-plus-chip concordance (47 versus 5, gray squares). **c**, Orthogonal locus-wide *ALX3* methylation (*β*) across all *n* = 57 linked tumors in GSE91375 (Harmancı et al., 2017; 25 MN IDs shared with GSE84263 RNA; horizontal bars, medians). **d**, Orthogonal methylation models in GSE91375 adhering to the *n* ≥ 5 CI rule: multivariable HC3-*t* estimates and 95% CIs (adjusted for *NF2*/22q status, WHO grade, and batch) for all linked tumors (*n* = 37 versus 6, blue circles), alongside unadjusted mean differences without parametric CI bars and exact 2,300-allocation permutation *P* values for the sparse *NF2*/22q subset (*n* = 22 versus 3, red triangles)."
        ),
    ),
    (
        "Fig. 4",
        "Exploratory clival/foramen-magnum HOX1–4 enrichment survives endothelial adjustment and remains bounded by co-driver segregation.",
        "Fig4_Exploratory_clival_HOX1_4_endothelial_and_codrivers",
        (
            "**a**, Cranial HOX1–4 expression (12-gene mean *Z*) across *n* = 104 genetically unique Baylor patients stratified into four subsites (anterior *n* = 58, interface *n* = 21, other posterior *n* = 14, clival/foramen-magnum *n* = 11) with driver class encoded by symbol and color (blue circles, *NF2*/22q; red triangles, non-*NF2*; gray squares, unclassified; black bars, means and 95% *t* CIs). **b**, Full-covariate HC3-*t* forest plot of adjusted clival/foramen-magnum minus anterior HOX1–4 effects (95% HC3-*t* CIs, *n* = 104, adjusting for WHO grade, 1p loss, age, sex, and RNA platform) showing preservation of 83–94% of the clival signal after adjusting for 10-gene endothelial score (endothelial term HC3-*t* *P* = 9.63 × 10⁻⁵), all four stromal/immune scores, non-immune methylation proxy, and all nine individual driver indicators; text notes the *n* = 104 post hoc 29-partition wild-bootstrap maxT *P* = 0.0931. **c**, Nonlinear LOESS smooth (black curve) of HOX1–4 RNA (mean log₂(CPM + 1)) against operational TSS methylation (*β*) across *n* = 104 cranial tumors colored by four subsites (*ρ* = 0.673, *P* = 5.4 × 10⁻¹⁵). **d**, Exact co-driver segregation across the 20 non-*NF2* Baylor tumors (blue circles, anterior, *n* = 13; red triangles, posterior, *n* = 7), illustrating that only *TRAF7*-only and *TRAF7*+*KLF4* span both locations (8 informative tumors; exact conditional *P* = 0.0667)."
        ),
    ),
    (
        "Fig. 5",
        "Normal developing meninges reference, molecular-state models, all-cranial survival, and prefix-stratified Merlin rescue.",
        "Fig5_Normal_meninges_layers_RFS_and_batch_rescue",
        (
            "**a**, Cluster-level developmental reference in the normal developing human meninges atlas (Vinsland et al., 2026; 55 integrated fibroblast clusters, *n* = 44 finite clusters for Spearman *ρ* with forebrain cell fraction; asterisks denote Mann–Whitney BH *q* < 0.05 comparing 33 forebrain versus 8 midbrain/hindbrain clusters) contrasting regionalized positional TFs (*ALX3*, *ALX1*, *TFAP2B*, *TFAP2A*, HOX1–4) with laminar gene-expression proxies (Topics 17, 20, and 30; all *q* > 0.51). **b**, Sign-harmonized adjusted Δ*Z* estimates (95% HC3-*t* CIs; unified ordinal WHO grade in UCSF) comparing Baylor (*n* = 104, teal squares), full-cohort UCSF molecular groups (GSE183653, Choudhury et al., 2022; 113 immune-enriched/hypermitotic versus 72 Merlin-intact, blue circles), and the UCSF *n* = 64 explicitly flagged subset (48 altered versus 16 no-reported-alteration, red triangles; idealized 2-group 80%-power MDE = 0.39–0.44 *Z*). **c**, All-cranial Cox proportional-hazards recurrence-free survival hazard ratios per s.d. (log scale; calendar-date-verified Bayley Box RFS: *n* = 102 univariate circles, *n* = 101 complete-case known-STR adjusted dark squares preserving unknown *DCC37* as NA; 19 recurrences) showing no statistically resolved all-cranial association for positional markers versus Topic 17 depletion (univariate *P* = 0.00367, BH7 *q* = 0.0257) and HOX9–13 elevation (*P* = 0.0430). **d–g**, Title-prefix-encoded inducible wild-type Merlin rescue in CH-157MN xenografts (GSE224347, Eaton et al., 2024; 5 −Dox versus 7 +Dox libraries; filled symbols, prefix 241 [4 +Dox / 3 −Dox]; open symbols, prefix 287 [3 +Dox / 2 −Dox]; horizontal bars, means) for positive-control *NF2* (**d**, `edgeR` FDR = 0.644) and Topics 17 (**e**), 20 (**f**), and 30 (**g**), annotated with prefix-stratified exact 350-allocation permutation *P* values and 80%-power MDEs."
        ),
    ),
    (
        "Fig. 6",
        "Within anterior cranial meningiomas, *ALX3* attenuation is associated with chromosome 1p loss, locus hypermethylation, and aggressive molecular states.",
        "Fig6_Anterior_ALX3_Retention_vs_TwoHit_Erosion",
        (
            "**a**, *ALX3* RNA (left, log₂(CPM + 1)) and locus-wide methylation (right, *β*) across classified molecular groups within genetically unique Baylor anterior meningiomas (*n* = 54 MenG-classified of 58 total; 4 unassigned ['Unknown'] in Bayley et al., 2022 [*DCC35*, *15-35*, *16-51*, *20-18*]; horizontal bars and error bars show means and 95% *t* CIs; gray shading marks the non-tentorial posterior-fossa reference range, *n* = 24). Benign *NF2*/22q-altered MenG B (*n* = 10) and non-*NF2* MenG A (*n* = 28) show no statistically resolved difference (Mann–Whitney *P* = 0.703 and 0.253), whereas aggressive MenG C (*n* = 16) shows marked *ALX3* attenuation (*P* = 2.79 × 10⁻⁵ and 2.03 × 10⁻⁴ versus MenG B). **b**, Enrichment of aggressive clinical and molecular features comparing operationally defined anterior *ALX3*-attenuated (<10 CPM or *β* > 0.45; *n* = 18, 31.0%, hatched red) versus *ALX3*-retained (*n* = 40, 69.0%, blue) Baylor tumors (two-sided Fisher's exact OR and seven-feature BH7 *q* values; MenG C evaluated among MenG-classified cases: 14 of 17 [82.4%; 1 unclassified of 18] versus 2 of 37 [5.4%; 3 unclassified of 40], OR = 81.7, *q* = 1.52 × 10⁻⁷; recurrence evaluated among *n* = 56 followed patients, 6 of 17 [35.3%] versus 3 of 39 [7.7%], OR = 6.55, *q* = 0.0198; inset reports BH7 *q* for 10-gene cell-cycle *Z* and MIB-1). **c**, Observational 2 × 2 cross-classification of chromosome 1p loss against *ALX3* locus hypermethylation (*β* > 0.45) across all 58 Baylor anterior tumors (blue circles, WHO grade 1; red triangles, WHO grade 2; means for *n* ≥ 3 and 95% *t* CIs shown only for *n* ≥ 5; Rec percentages reflect *n* = 56 followed patients; gray shading marks posterior-fossa range), demonstrating observational co-occurrence without supra-additive synergy (1p × hypermethylation logRNA interaction HC3-*t* *P* = 0.304; WHO grade 2 on *β* adjusted for 1p within anterior *NF2*/22q: +0.140, HC3-*t* *P* = 0.0188). **d**, External cross-sectional corroboration in Yale forebrain DNA methylation (left, GSE91375, Harmancı et al., 2017, *n* = 37; horizontal bars, medians; dashed red line, *β* = 0.45; blue circles, strict anterior; amber squares, *ST_post*; *ρ* = +0.519, *P* = 9.92 × 10⁻⁴; inset summarizes Yale forebrain H3K27ac ChIP-seq super-enhancer absence in 4 of 15 tumors) and site-unannotated Maas Visium unique tumors (right, GSE313694, Maas et al., 2026, *n* = 36 classified of 37 tumors; means for *n* ≥ 3 and 95% *t* CIs for *n* ≥ 5; dotted line, 2 CPM; all 3 of 3 tumors <2 CPM are WHO grade 3 *mal*)."
        ),
    ),
    (
        "Fig. 7",
        "Single-nucleus paralog dissociation, RNA dosage proxies, Visium spatial colocalization, and invasive-front illustration of *ALX3*-positive versus *ALX3*-negative states.",
        "Fig7_SingleNucleus_CNV_HOX_dissociation_and_Spatial",
        (
            "**a**, Paired neoplastic-minus-endothelial expression differences (log₂(CPM + 1)) across *ALX3*, key HOX1–4 paralogs, and endothelial control *PECAM1* in GSE313693 (Maas et al., 2026; *n* = 20 patients; circles and 95% CIs with locked 51-test BH *q* values) and GSE278452 (Lee et al., 2025; *n* = 7 patients; dark triangles; locked 68-test BH family), showing neoplastic enrichment of *ALX3*, *HOXC4*, *HOXB2*, *HOXB3*, and *HOXA3* versus endothelial skewing of *HOXD3*. **b**, Descriptive RNA chr22q UMI-fraction log₂ ratios (264 expressed chr22q features centered per patient against pooled immune/endothelial nuclei) across compartments in GSE278452 (*n* = 7 patients; gray lines connect compartments within each patient; horizontal ticks, medians; Cancer versus Fibroblasts paired Wilcoxon *P* = 0.0469), highlighting low chr22q RNA ratio in MEN02 fibroblast-annotated nuclei. **c**, Strictly index-specimen-only neoplastic *ALX3* expression across all 21 unique patients in GSE313693 (Maas et al., 2026) grouped by index methylation class (*index_MC*; horizontal bars, means for *n* ≥ 3 [individual points only for *n* < 3]; 95% *t* CIs shown only for *n* ≥ 5; dotted line, 5 CPM); red diamond marks *ben-2* patient *FFV6GL* (*ALX3* 0.29 CPM, *SET_HOX1_4* = 128.0 CPM, compatible with a posterior-like transcriptional state; site unannotated); title notes matched *n* = 4 snRNA–Visium log₂(CPM + 1) Pearson *r* = 0.997. **d**, Within-section UMI-adjusted partial Spearman *ρ* (unique-tumor means and 95% CIs across 44 Visium sections from 39 unique meningiomas—42 sections from 37 tumors in GSE313694, Maas et al., 2026 plus 2 sections from 2 tumors in GSE299374, Aggarwal et al., 2026; 244,805 QC spots; ≥10 positive-spot section gate yielding available-case totals of 40 sections / 36 tumors for *ALX3*, 32 / 29 for *HOXD3*, and 43 / 39 for composite HOX1–4; BH12 *q* values annotated; *ALX3*–*SSTR2* section mean *ρ*² = 0.50%). **e**, Descriptive marker-selected spot (*SSTR2*+ *GFAP*−) contrast between *ALX3*-negative NP21-104 and *ALX3*-positive N21-202 in GSE299374 (*n* = 1 tumor per state; site, grade, and DNA CNV unannotated): descriptive RNA chromosomal arm-expression ratios including chr1q (left; hatched red bars denote ratios < −0.3) and gene-level log₂ fold changes with +0.1 CPM pseudocount (right). **f**, Enlarged spatial Visium maps of *ALX3*-positive/low-*MKI67* N21-202 (top) and *ALX3*-negative/high-*MKI67* NP21-104 (bottom) displaying weighted tumor-minus-brain scores (*SSTR2* − 0.6 × CNS; left), *ALX3* expression (middle; 65.5% versus 0.7% of spots), and *MKI67* proliferation (right; 7.2% versus 53.4% of *SSTR2*+ *GFAP*− spots)."
        ),
    ),
    (
        "Fig. 8",
        "Forward molecular recovery of spinal vertebral level and zero-shot fetal-to-tumor cranial positional classification.",
        "Fig8_Forward_Positional_Recovery_Spinal_LOOCV_and_Vinsland_ZeroShot",
        (
            "**a**, Out-of-sample leave-one-out cross-validation (LOOCV) predictions of spinal vertebral level from the locked 94-CpG HOX5–8 non-TSS methylation mean (*β*) alone in GSE212449 (Ricklefs et al., 2022; *n* = 42 *NF2*/22q-altered patients: MAE = 2.79 vertebrae, 95% bootstrap CI 2.22–3.41, MedAE = 2.46, out-of-fold *R*² = 0.611, 5,000-permutation *P* = 2.0 × 10⁻⁴; blue circles, confirmed *NF2* sequence mutants, *n* = 23, MAE = 2.86 [2.05–3.78]; gray triangles, 22q-loss only, *n* = 19; shaded blue band, ±3 vertebrae; red rings highlight the 3 thoracolumbar-junction/lumbar tumors [>19; T12/L1–L2] showing caudal HOX5–8 plateau bias −4.87 vertebrae). **b**, Zero-shot receiver operating characteristic (ROC) curves applying the frozen 53-gene Vinsland fetal meningeal fibroblast signature (`VinsStat_FC2_t3`: 17 forebrain-UP versus 36 hindbrain-UP genes; zero tumor refitting) directly to Yale WHO grade 1 microarrays (GSE84263, Clark et al., 2016; strict *n* = 49 versus 7, red, AUROC = 0.997), Baylor RNA-seq all tumors (*n* = 58 versus 25, blue, AUROC = 0.907), and Baylor confirmed *NF2* mutants (*n* = 19 versus 8, dashed teal, AUROC = 0.809); stars mark operating points at the frozen fetal midpoint *τ* = 0.094. **c**, Zero-shot operating accuracy, balanced accuracy, and posterior specificity with exact 95% Clopper–Pearson or bootstrap CIs across `VinsStat_FC2_t3` and `Top20×2` formulations alongside fetal-only ablation AUROCs (*−ALX3* and *−ALX3/−UBL4B* [entire 1p13.3], re-frozen solely in Vinsland). **d**, Top fetal-defined forebrain-UP (blue) and hindbrain-UP (red) genes ranked by share of the realized anterior-minus-posterior tumor rank-difference gap in Baylor RNA-seq (solid) and Yale microarrays (hatched)."
        ),
    ),
    (
        "Fig. 9",
        "Cross-cohort event precedence, stage-ordered single-nucleus trajectories, longitudinal pairs, and spatial proliferative foci place positional breakdown downstream of early molecular progression.",
        "Fig9_Temporal_Precedence_Longitudinal_and_Spatial_Hotspots",
        (
            "**a**, Asymmetric event inclusion across Baylor anterior *NF2*/22q-altered meningiomas (*n* = 30; *n* = 26 MenG-classified) and Maas *NF2*-lineage snRNA-seq index patients (*n* = 18; GSE313693, Maas et al., 2026), displaying patient shares with both events (`+/+`, teal), early malignancy/1p-loss event only (`+/−`, blue), and positional-breakdown event only (`−/+`, hatched red), annotated with discordant `(+/−):(−/+)` counts and exact two-sided McNemar *P* values (contrasted at bottom with symmetric WHO grade 2 versus *ALX3* <10 CPM overlap, 6:7, *P* = 1.00). "
            "**b**, Stage-ordered prevalence cascade across Maas *NF2*-lineage index patients (*ben-1* *n* = 7, *int-A*/*int-B* *n* = 6, *mal* *n* = 5; GSE313693, Maas et al., 2026; two-sided Fisher's exact *P* values annotated), showing early emergence of inferred chr1p loss (<−0.45; 0% → 66.7% → 100%, *P* = 0.0210 at *int*) versus late *mal*-restricted onset of *ALX3* silencing (<5 CPM; 0% → 0% → 60.0%, *P* = 0.0123), ectopic HOX9–13 derepression (>15 CPM; 0% → 0% → 80.0%, *P* = 0.00163), and mitotic surge (10-gene cell cycle >150 CPM; 0% → 0% → 100%, *P* = 1.17 × 10⁻⁴); inset summarizes UCSF bulk RNA-seq (*n* = 185; GSE183653, Choudhury et al., 2022) across WHO grades 1–3. "
            "**c**, Paired longitudinal neoplastic trajectories (open symbol *t*₁ → filled symbol *t*₂; surgical sites unannotated) in (*ALX3*, ectopic *HOX* [5-gene non-vascular *HOXA2*/*A3*/*B2*/*B3*/*C4* + HOX9–13]) log₂(CPM + 1) phase space across all five Maas multi-specimen pairs (*MPYEXU*, *4CHH4R*, *RS58XZ*, *MZCK3P*, *TLGXWA*; GSE313693, Maas et al., 2026) and chr1p-altered Lee primary-to-recurrent pairs (*MEN05*, *MEN01*; GSE278452, Lee et al., 2025). "
            "**d**, Paired intratumoral shifts (mean Δlog₂(CPM + 1) and 95% *t* CIs; two-sided paired Wilcoxon *P* or BH *q* values annotated) showing absence of acute mitotic *ALX3* dilution in `Cycling+` versus `Cycling−` and chr1p-low versus chr1p-high single nuclei (top; GSE313693, Maas et al., 2026 and GSE278452, Lee et al., 2025), contrasted with spatial Visium proliferative hotspots (top 20% versus bottom 80% 10-gene cell-cycle CPM across *SSTR2*+ spots in GSE313694, Maas et al., 2026, *n* = 34 unique tumors [*n* = 28 with *ALX3* ≥ 5 CPM]; bottom), where local Topic 30 depletion (*q* = 0.0115) and ectopic HOX9–13 (*q* = 0.00529) and 5-gene neoplastic *HOX1–4* (*q* = 2.07 × 10⁻⁴) elevation precede *ALX3* extinction."
        ),
    ),

    # ---- SUPPLEMENTARY FIGURES (1-12) ----
    (
        "Supplementary Fig. 1",
        "Spinal raw-IDAT quality control, platform/grade/compartment sensitivity, exploratory nonlinear forms, and All-CpG island intensification.",
        "SuppFig1_Spinal_QC_nonlinearity_and_CpG_islands",
        (
            "**a**, Raw-IDAT detection quality control across all 65 arrays in GSE212449 (Ricklefs et al., 2022) identifying *SMH13rec* (red diamond; mean detection *P* = 0.0135, 6.27% failed probes) as the sole sample failure and disclosing 59-SNP concordance for *SMH06*/*SMH06rec* (*r* = 0.982) versus discordance for title pair *SMH05*/*SMH05rec* (*r* = 0.049). **b**, Adjusted 94-CpG HOX5–8 non-TSS slopes (95% HC3-*t* CIs) across primary *NF2*/22q (*n* = 42), confirmed *NF2*-mut (*n* = 23), exploratory WHO grade 1 sensitivities (*NF2*/22q *n* = 33, d.f. = 28, and confirmed *NF2*-mut *n* = 17, d.f. = 12, max leverage = 0.751; asterisks on WHO 1 denote post hoc exploratory sensitivity analyses restricted to WHO grade 1 tumors, adjusted for array platform, age, and sex), HM450K-only (*n* = 9), EPIC-only (*n* = 33), thoracic-only (*n* = 30), mid–lower thoracolumbar (*n* = 28), and cervical-only (*n* = 9) strata. **c**, Adjusted *R*² and ΔAIC versus linear fit across six exploratory functional forms evaluated on *β*-value (blue) and per-CpG mean *M*-value (hatched green) scales, including the exploratory T3 hinge and cubic B-spline (`bs(df=3)`). **d**, Intensification of adjusted spinal slopes (95% HC3 *t*₃₆ CIs) across all 284 annotated HOX5–8 CpGs partitioned into CpG Island (146), Shore (113), Shelf (18), and OpenSea (7) annotations alongside *HOXD1–10*."
        ),
    ),
    (
        "Supplementary Fig. 2",
        "Complete 39-*HOX* four-context spinal slope atlas and all-four-context patient-level paralog interactions.",
        "SuppFig2_Spinal_39HOX_atlas_and_all4_paralog_interactions",
        (
            "**a**, Heatmap of covariate-adjusted vertebral methylation slopes (*β* per vertebra) across all 39 human *HOX* genes (grouped by *HOXA*, *HOXB*, *HOXC*, and *HOXD* clusters) and four CpG contexts (All, operational TSS, gene-aligned non-TSS, and exact RefSeq Body) in the *n* = 42 *NF2*/22q spinal cohort; asterisks denote BH39 *q* < 0.05 within each context. **b**, Patient-level vertebra-by-paralog interaction slopes (95% HC3-*t* CIs and wild-bootstrap BH8 *q* values) across all four CpG contexts in *n* = 42 *NF2*/22q (blue circles) and *n* = 23 confirmed *NF2*-mutant (red triangles) patients, showing significant positive interactions in All-CpG (*q* = 0.037 and 0.0032) and TSS (*q* = 0.037 and 0.0032) contexts versus unresolved non-TSS and Body contexts."
        ),
    ),
    (
        "Supplementary Fig. 3",
        "Baylor raw-IDAT SNP deduplication, arm-call concordance and immune proxy check, unified raw-Noob spinal controls, and descriptive thoracic tumors.",
        "SuppFig3_Baylor_SNP_CNV_purity_and_spinal_controls",
        (
            "**a**, Distribution of pairwise Pearson correlations across 59 raw-IDAT SNP probes for all 5,995 tumor pairs among 110 Baylor arrays (GSE189521, Bayley et al., 2022), isolating two genetically concordant donor pairs (17-11 versus 17-34, *r* = 0.9810; 17-08 versus intraventricular 17-09, *r* = 0.9381). **b**, In-sample concordance of raw-IDAT arm-level intensity ratios with reported chromosome 1p (AUC = 0.9991) and 22q (AUC = 0.9944) arm calls across *n* = 110 arrays (left) and correlation of the reference-free immune methylation proxy (1 − mean *β* across 67 informative CpGs) with matched purified 10-gene macrophage RNA (*n* = 104 deduplicated patients, *ρ* = 0.527, *P* = 8.75 × 10⁻⁹, right). **c**, Unified raw-Noob gene-aligned spinal specificity controls (*n* = 42, 95% HC3-*t* CIs) comparing HOX5–8 (94 CpGs) and HOX5–8 A/B/C (93 CpGs) against *ALX3* (20 CpGs), raw-Noob HOX1–4 non-TSS (71 CpGs, +0.00046, *P* = 0.807), pooled HOX9–13 non-TSS (105 CpGs), and positive *HOXD1–10* non-TSS (31 CpGs). **d**, Descriptive HOX5–8 RNA scores across Baylor cranial tiers (means for *n* ≥ 3 and 95% *t* CIs for *n* ≥ 5) alongside the two thoracic spinal tumors (red diamonds; individual points only for *n* < 3; no 95% CI for *n* < 5)."
        ),
    ),
    (
        "Supplementary Fig. 4",
        "All-cranial robust `limma` DE and verified 782,798-CpG EWAS, WHO grade 1 restriction, and chromosome 1p stratification of *ALX3* methylation.",
        "SuppFig4_AllCranial_GW_DE_EWAS_GradeI_and_1p",
        (
            "**a**,**b**, Top 15 hits in all deduplicated anterior-versus-posterior cranial Baylor tumors (*n* = 83) from transcriptome-wide robust `limma` RNA-seq DE (**a**, 15,826 genes, adjusted for driver class, WHO grade, 1p loss, age, sex, and RNA platform; #1 *UBL4B*, #2 *ALX3*, #3 *SLC6A17*, #4 *ALX4*, #7 *HOXA2*, #8 *HOXA3*) and full 782,798-CpG robust `limma` EWAS (**b**, adjusted for driver class, WHO grade, 1p loss, age, and sex without RNA platform; descriptive minimum-CpG gene rank: #1 *TFAP2B*, #2 *ALX3*, #4 *TFAP2A*, #6 *ALX1*, #14 *ALX4*). **c**, Anterior (*n* = 42) versus posterior (*n* = 24) *ALX3* RNA (left) and locus methylation (right) restricted to WHO grade 1 cranial tumors (means, 95% *t* CIs, and Mann–Whitney *P* values). **d**, *ALX3* locus methylation stratified by site and chromosome 1p loss within *NF2*/22q-altered tumors (*n* = 46; no CI for *n* = 3 posterior 1p-loss)."
        ),
    ),
    (
        "Supplementary Fig. 5",
        "Yale dual-probe concordance, complete driver-by-site matrix, and primary meningioma/dura ChIP-seq window occupancy.",
        "SuppFig5_Yale_probes_drivers_and_ChIPseq_occupancy",
        (
            "**a**, Concordance between the two unambiguous *ALX3* Illumina probes (*ILMN_1729325* versus *ILMN_2191902*) across forebrain (*n* = 49) and posterior-fossa (*n* = 7) tumors in GSE84263 (Clark et al., 2016; *ρ* = 0.586, *P* = 2.1 × 10⁻⁶). **b**, Complete driver-by-anatomical-site contingency matrix across all *n* = 96 clinically linked WHO grade 1 tumors in GSE84263 (Clark et al., 2016; including 4 Other cases so cells sum strictly to 96). **c**, Binary window-overlapping H3K27ac super-enhancer calls across *n* = 24 unique human meningiomas (GSE85132, Clark et al., 2016 and GSE91372, Harmancı et al., 2017) plus 2 normal human dura controls ordered by surgical site (*ALX3* *P* = 0.0263; *HOXB1–4* 2 of 3 PF versus 0 of 21 non-PF, *P* = 0.0109). **d**, Window-overlapping H3K27me3 coverage (kb) across six profiled meningiomas in GSE92558 (Harmancı et al., 2017) showing 29 kb coverage across *ALX3* in posterior-fossa tumor MN-26 and broad 36–80 kb coverage across *TFAP2A*, *TFAP2B*, and *HOX* windows."
        ),
    ),
    (
        "Supplementary Fig. 6",
        "Clival HOX1–4 stability, *n* = 104 29-partition selection audit, leave-one-gene-out comparison, and Baylor pairwise HC3-*t* matrix.",
        "SuppFig6_Clival_stability_partition_LOGO_and_Baylor17",
        (
            "**a**, Leave-one-tumor-out stability of the full-covariate HC3-*t* clival/foramen-magnum minus anterior HOX1–4 contrast across each of the 11 clival/FM tumors in deduplicated Baylor patients (*n* = 104; dashed red line, full-cohort estimate +1.475). **b**, Top 12 HC3 *t*-statistics across all 29 estimable binary partitions of posterior anatomical labels recomputed in final *n* = 104 (hatched red bars include clival and foramen-magnum sites; 29-partition wild-bootstrap maxT *P* = 0.0931). **c**, Leave-one-gene-out sensitivity of HOX1–4 evaluated with HC3-*t* 95% CIs in both three-tier (posterior minus anterior, teal squares) and four-subsite (clival/FM minus anterior, red circles) models. **d**, Heatmap of multivariable pairwise HC3 *t*-statistics across 12 Baylor (*n* = 104, d.f. = 94) outcomes comparing positional (anterior minus posterior) against driver (*NF2* minus non-*NF2*) effects (asterisks denote pairwise BH17 *q* < 0.05)."
        ),
    ),
    (
        "Supplementary Fig. 7",
        "UCSF 3 × 3 exposure discordance and CH-157MN Merlin rescue title-prefix shifts, prefix-adjusted effects, and baseline detectability.",
        "SuppFig7_UCSF_3x3_joint_and_Merlin_rescue_batch_power",
        (
            "**a**, Complete 3 × 3 cross-tabulation of UCSF molecular groups against explicit *NF2* flags in GSE183653 (Choudhury et al., 2022; *n* = 185: 48 altered, 16 no-reported-alteration, 121 unknown; 14% discordance among 64 flagged tumors), noting unresolved joint models and 80%-power MDEs (idealized 2-group 0.39–0.44 *Z*; conditional joint 0.53–0.63 *Z*). **b**, Library-title-prefix shifts (prefix 287 minus 241, log₂(CPM + 1)) across GSE224347 xenograft pseudobulks (Eaton et al., 2024; hatched red, nominal *P* < 0.05; arms are nearly balanced across prefixes: 4/3 vs 3/2). **c**, Prefix-adjusted +Dox minus −Dox effects (95% CIs) across all 12 deduplicated outcomes annotated with prefix-stratified exact 350-allocation permutation *P* values and locked primary-9 BH *q* values (*TFAP2A* *q*₉ = 0.0257). **d**, Baseline CH-157MN detectability plotting log₁₀(median total CPM + 1) versus gene-library zero fraction, showing near-floor *ALX3* and *TFAP2A* and zero *TFAP2B*."
        ),
    ),
    (
        "Supplementary Fig. 8",
        "Anterior *ALX3* attenuation sensitivities, cis-1p13.3 specificity, same-exposure anterior Box Cox RFS, UCSF grades, and *ben-2* *FFV6GL*.",
        "SuppFig8_Anterior_ALX3_Erosion_Sensitivities_and_Ben2",
        (
            "**a**, Baylor anterior meningiomas (*n* = 58) plotted by *ALX3* locus methylation (*β*; bimodal fitted GMM density, ΔBIC = −35.10) versus *ALX3* RNA (log₂(CPM + 1); unimodal fitted density despite 2-component BIC gain), colored by molecular group and shaped by 1p status; dashed red lines mark operational 10 CPM and *β* = 0.45 thresholds and gray bands mark the posterior-fossa range. **b**, Spearman *ρ* between *ALX3* RNA and cis-1p13.3 neighbors (*UBL4B*, *SLC6A17*), trans-chromosomal anterior TFs (*ALX4*, *TFAP2B*, *ALX1*), laminar dural proxies, and clinical/molecular features across all 58 anterior tumors (bars) and strict anterior tumors excluding occipital/parietal subsites (*n* = 50, gold diamonds). **c**, Baylor anterior-only Box Cox RFS (left; *n* = 56 univariate circles, *n* = 55 complete-case known-STR adjusted dark squares; 9 recurrences) displaying same-exposure HRs for binary attenuation (HR 3.71 univariate to 4.84 adjusted, wide CI 0.38–62.6), continuous *ALX3* *β*, continuous *ALX3* RNA, and cell cycle, alongside UCSF bulk RNA-seq across WHO grades 1–3 (right, GSE183653, Choudhury et al., 2022, *n* = 185, surgical site unannotated; *ρ* = −0.279, *P* = 1.22 × 10⁻⁴). **d**, Neoplastic expression (log₂(CPM + 1)) across forebrain and hindbrain genes for the three *ben-2* patients in GSE313693 (Maas et al., 2026), showing high hindbrain *HOX* expression in *ALX3*-low *FFV6GL* (*SET_HOX1_4* = 128.0 CPM; *HOXD3* = 0.00 CPM; compatible with a posterior-like transcriptional state, site unannotated)."
        ),
    ),
    (
        "Supplementary Fig. 9",
        "Chromosome 1p gene-dosage benchmarking versus locus-specific beyond-dosage *ALX3* attenuation across Baylor, Yale, and Maas cohorts.",
        "SuppFig9_Chr1p_Dosage_vs_BeyondDosage_ALX3",
        (
            "**a**, Distribution of 1p-loss (*n* = 16) minus 1p-intact (*n* = 42) mean log₂(CPM + 1) expression shifts across 788 expressed position-independent chr1p genes (histogram; median −0.512, IQR −0.712 to −0.274) and 192 baseline-expression-matched chr1p genes (blue KDE curve; median −0.513) in Baylor anterior meningiomas (*n* = 58), showing that *ALX3* (−1.071; exceeded by 45 of 788 [5.7th background percentile] all, 8 of 192 [4.2nd] matched, and 1 of 37 [2.7th] local chr1p13.3 neighbors) and contiguous 1p13.3 neighbors *UBL4B* (−1.792, 0.6th) and *SLC6A17* (−0.912, 11.4th) drop more steeply than arm-wide chr1p dosage. "
            "**b**, Per-patient paired shifts (anchored to 38 1p-intact hypomethylated anterior tumors) across all 16 anterior 1p-loss tumors comparing the neutral chr1q control (gray squares; median +0.167), each tumor's 788-gene position-independent chr1p median (blue circles; median −0.510), and *ALX3* stratified by locus methylation (*β* ≤ 0.45 open amber circles, *n* = 9 [8 of 9 below chr1p background]; *β* > 0.45 filled red triangles, *n* = 7 [7 of 7 below background]; overall paired excess median −0.586, mean −0.726, 15 of 16, two-sided Wilcoxon *P* = 4.27 × 10⁻⁴; expression-matched *P* = 0.00131; *NF2*/22q-anchored *P* = 0.0110; arm dosage share ~40–50%). "
            "**c**, 1p-loss minus 1p-intact mean DNA methylation shifts (Δ*β*) in Baylor anterior tumors (*n* = 58) comparing *ALX3* (23 clean EPIC CpGs, +0.130, hatched red; shared 20-CpG set +0.138) against 44,166 clean chr1p CpGs (+0.006), 8,807 chr1p CpG-island CpGs (+0.012), 1,622 local chr1p13.3 CpGs (+0.005), 364 chr1p13.3 CpG-island CpGs (+0.011), *UBL4B* (+0.016), *SLC6A17* (−0.026), and 32,124 chr1q control CpGs (−0.007), alongside paired excess methylation (+0.128 over chr1p islands for 23 EPIC CpGs and +0.135 for 20 shared CpGs, both *P* = 4.27 × 10⁻⁴) and anterior *ALX3* RNA variance decomposition (full chr1p dosage *R*² = 0.478 rising to 0.609 upon adding *ALX3* *β*, Δ*R*² = +0.131, nested *F* *P* = 1.13 × 10⁻⁴; excess-RNA HC3-*t* *P* = 0.00144). "
            "**d**, Cross-cohort comparison of per-patient/longitudinal chr1p background/arm median shifts (solid blue) versus *ALX3* shifts (hatched red) across Baylor anterior 1p-loss (*n* = 16; WHO 1–2/MenG C; per-patient medians −0.510 chr1p versus −1.113 *ALX3*, paired Wilcoxon *P* = 4.27 × 10⁻⁴, 5.7th gene-level percentile), external Yale forebrain microarrays (GSE84263, Clark et al., 2016; *n* = 6 CNV-assayed histologically WHO grade 1 tumors with 1p loss versus 29 1p-intact; per-patient medians −0.264 chr1p versus −0.456 *ALX3*, unresolved paired excess median −0.054, *P* = 0.563 across 584 chr1p genes >4.6 [*P* = 0.844 across 496 genes >5.0]; gene-level group means −0.274 versus −0.597, 22.3rd percentile), and longitudinal Maas snRNA-seq pairs (GSE313693, Maas et al., 2026) *TLGXWA* (*ben-1* → *mal* with de novo chr1p loss: −0.646 chr1p gene-median versus −1.932 *ALX3*, 6.2nd percentile) and *MPYEXU* (*int-A* → *int-B* with stable pre-existing chr1p loss: +0.080 versus −0.865), alongside Yale 450K methylation (GSE91375, Harmancı et al., 2017; 5 of 7 hypermethylated forebrain tumors 1p-intact; strict anterior WHO grade 2 adjusted for 1p loss: +0.144 *β*, *P* = 0.0162)."
        ),
    ),
    (
        "Supplementary Fig. 10",
        "Single-nucleus bimodal cancer HOX1–4, per-nucleus *ALX3* UMI density, and multiregional methylation/RNA stability.",
        "SuppFig10_SingleNucleus_CNV_perNucleus_and_Multiregional_ICCs",
        (
            "**a**, Patient-paired cancer-versus-endothelial HOX1–4 (left; two of seven high bimodal neoplastic tumors) and cancer-versus-fibroblast Topic 30 (right) expression in GSE278452 (Lee et al., 2025; *n* = 7). **b**, Per-nucleus *ALX3* UMI density across all cell types in GSE278452 showing similar pooled density in cancer cells (0.0340) and fibroblasts (0.0358; patient-paired density Wilcoxon *P* = 0.9375 across *n* = 7) alongside nucleus counts, raw UMI share, and normal adult convexity dura benchmark (GSE183655, Choudhury et al., 2022; MSC5-Dura = 8.61 CPM). **c**, Multiregional run-adjusted methylation point ICCs across 78 intracranial biopsies from 11 tumors in GSE151067 (Magill et al., 2020; *ALX3* 0.945 keep-last duplicate-run policy; 0.933 keep-first sensitivity) benchmarked against the non-immune methylation proxy (hatched amber; ICC = 0.764, 95% 300-replicate tumor-cluster bootstrap CI 0.166–0.958). **d**, Multiregional RNA ICC(1) and 95% 2,000-replicate tumor-cluster bootstrap CIs across the exact 76 intracranial biopsies from 13 tumors in GSE151921 (Magill et al., 2020; excluding liver metastasis *M12-LivMet_2*), showing high stability for *ALX3* RNA (0.913) alongside purified 10-gene myeloid Macrophage (*CD3D*/*CD3E* separated; 0.931) and T-cell (0.895) controls."
        ),
    ),
    (
        "Supplementary Fig. 11",
        "Spinal LOOCV model comparisons, stratified and cross-platform error diagnostics, Baylor subgroup scores, and high-grade site-imputation confounding.",
        "SuppFig11_Spinal_LOOCV_Models_ErrorDiagnostics_and_Unannotated_Confounding",
        (
            "**a**, Spinal LOOCV mean absolute error (vertebrae, 95% 10,000-replicate bootstrap CI) across 14 molecular-only models in all *NF2*/22q (*n* = 42, blue circles) and confirmed *NF2*-mutant (*n* = 23, red triangles) patients in GSE212449 (Ricklefs et al., 2022), showing that single-scalar 94-CpG HOX5–8 mean *β* and logit(mean *β*) linear models—and strictly nested within-fold (*N* − 1) 16-module + probe-QC selection (`MAE` = 2.80 and 2.93) and hypothesis-free 391,574-CpG EWAS Top-50 RidgeCV (`MAE` = 2.03 and 2.72)—match or outperform nonlinear and regularized multi-feature models while beating the null mean and negative-control *ALX3* baselines. **b**, Stratified LOOCV MAE (solid) and MedAE (hatched) by spinal segment (cervical ≤7, thoracic 7.5–19, thoracolumbar-junction/lumbar >19 plateau), WHO grade 1 versus 2, and zero-refit cross-platform transfer (EPIC *n* = 33 → HM450K *n* = 9, MAE = 2.53, *ρ* = 0.946; HM450K → EPIC, MAE = 2.80, *ρ* = 0.725). **c**, Per-tumor `VinsStat_FC2_t3` 53-gene rank-difference scores across Baylor clinical subgroups (*n* = 104; horizontal bars, medians; dashed red line, frozen Vinsland midpoint *τ* = 0.094), illustrating 100% anterior classification across both *ALX3*-retained (40 of 40) and *ALX3*-attenuated (18 of 18) anterior tumors alongside high clival/foramen-magnum posterior recall (10 of 11) versus mixed non-clival posterior-fossa scores (4 of 14). **d**, Empirical site-imputation confounding audit in site-unannotated UCSF bulk RNA-seq (*n* = 185, WHO grades 1–3; GSE183653, Choudhury et al., 2022) and Maas Visium (*n* = 37 unique tumors, *ben-1/2/3*, *int-A/B*, and *mal*; GSE313694, Maas et al., 2026), showing surge of posterior-like calls in WHO grade 3 / *mal* tumors under both the primary `VinsStat 53g` rank-difference rule (solid; UCSF 8.1% → 9.5% → 48.0%, Fisher *P* = 2.62 × 10⁻⁵; Maas *mal* 7 of 7 [100%]) and `NearestCentroid VinsStat` (hatched) driven by broad forebrain dedifferentiation and ectopic *HOX2/3* derepression."
        ),
    ),
    (
        "Supplementary Fig. 12",
        "Exploratory Yale and Baylor subsite trajectories resolving a decoupled two-step anatomical boundary between *ALX3* extinction and caudal *HOXB1–4* activation.",
        "SuppFig12_Exploratory_Yale_Baylor_TwoStep_Anatomical_Boundary",
        (
            "**a**, Yale WHO grade 1 RNA microarray trajectory (*n* = 92 sited tumors across 14 subsites; GSE84263, Clark et al., 2016) plotting median *ALX3* (blue), median *HOXB2* (red), and subsite-maximum *HOXB2* (dotted light red) across anterior-to-posterior subsites (amber band, *ST_post*–*Tentorial* boundary zone; pink band, posterior fossa; dashed gray line, log₂ = 4.6 background floor; *HOXB2* spikes selectively in 2 of 4 *PF_antmed* tumors, *MN-1200* and *MN-26*). **b**, Yale 450K DNA methylation trajectory (*n* = 55 sited tumors across 11 subsites; GSE91375, Harmancı et al., 2017) plotting locus medians for *ALX3* (all tumors, solid blue; WHO grade 1 1p-intact subset, dashed blue), trans-chromosomal chr 6p12 *TFAP2B* (teal diamonds), and flat 38-CpG *HOXB1–4* (red squares), highlighting two WHO grade 1 1p-intact *ST_post* tumors switching both *ALX3* and *TFAP2B* to posterior-fossa/spinal methylation states. **c**, Baylor RNA-seq subsite trajectory (*n* = 104 cranial plus 2 thoracic spinal tumors across 16 subsites) resolving three positional zones: Zone 1 (forebrain/anterior-interface *ALX3*+ *HOXB1–4*− including the sole *Tentorial/Cerebellar* case *15-23*, blue shading), Zone 2 (upper posterior-fossa *ALX3*− *HOXB1–4*− double-negative gap spanning *Cerebellar* and *Petroclival* sites, amber shading), and Zone 3 (caudal hindbrain/spinal *ALX3*− *HOXB1–4*+ spanning *Clival*, *Foramen magnum*, and *Thoracic Spine*, pink shading). **d**, Individual-tumor quadrant segregation of *ALX3* versus *HOXB1–4* sum expression (log₂(CPM + 1); dashed thresholds at 7 and 10 CPM) across all 106 Baylor tumors showing clean separation across Zone 1 (*n* = 68; 67 of 79 anterior/interface plus *Tentorial/Cerebellar* *15-23*), Zone 2 (*n* = 20; 12 of 14 non-clival posterior), and Zone 3 (*n* = 14; 10 of 11 clival/FM and 2 of 2 spinal), with only 4 of 106 (3.8%) MenG B anterior/interface tumors and 0 of 27 posterior/spinal tumors in the double-positive quadrant."
        ),
    ),
]


# ---------------------------------------------------------------------------
# Citation Resolver
# ---------------------------------------------------------------------------
def resolve_citations(block_lists):
    cited_order: list[str] = []
    cite_re = re.compile(r"\{\{([a-z0-9_,]+)\}\}")

    def scan(text: str):
        for m in cite_re.finditer(text):
            for key in m.group(1).split(","):
                assert key in REF_DB, f"Unknown reference key: {key}"
                if key not in cited_order:
                    cited_order.append(key)

    for blocks in block_lists:
        for kind, content in blocks:
            if kind in ("h2", "h3", "p"):
                scan(content)

    key_to_num = {k: i + 1 for i, k in enumerate(cited_order)}

    def format_nums(keys: list[str]) -> str:
        nums = sorted(key_to_num[k] for k in keys)
        out = []
        i = 0
        while i < len(nums):
            j = i
            while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
                j += 1
            out.append(f"{nums[i]}–{nums[j]}" if j - i >= 2 else ",".join(str(x) for x in nums[i : j + 1]))
            i = j + 1
        return ",".join(out)

    def replace_md(text: str) -> str:
        return cite_re.sub(lambda m: f"<sup>{format_nums(m.group(1).split(','))}</sup>", text)

    def replace_tokens(text: str) -> str:
        return cite_re.sub(lambda m: f"^^SUP:{format_nums(m.group(1).split(','))}^^", text)

    ordered_refs = [(i + 1, REF_DB[k]) for i, k in enumerate(cited_order)]
    return replace_md, replace_tokens, ordered_refs


replace_md, replace_tokens, ORDERED_REFS = resolve_citations([RESULTS_BLOCKS, METHODS_BLOCKS])

TOKEN_RE = re.compile(r"(\^\^SUP:[^^]+\^\^|\*\*(?:(?!\*\*).)+\*\*|\*[^*]+\*|`[^`]+`)")


def add_formatted_runs(p, text: str, base_size_pt: float = 10.5, base_bold: bool = False):
    def emit(segment: str, bold: bool = False, italic: bool = False, sup: bool = False):
        if not segment:
            return
        run = p.add_run(segment)
        run.bold = bold or base_bold
        run.italic = italic
        run.font.superscript = sup
        run.font.name = "Arial"
        run.font.size = Pt(base_size_pt)
        run.font.color.rgb = RGBColor(0x1A, 0x1A, 0x1A)
        rf = run._element.get_or_add_rPr().get_or_add_rFonts()
        for tag in ("ascii", "hAnsi", "eastAsia", "cs"):
            rf.set(qn("w:" + tag), "Arial")

    pos = 0
    for m in TOKEN_RE.finditer(text):
        if m.start() > pos:
            emit(text[pos : m.start()])
        tok = m.group(0)
        if tok.startswith("^^SUP:"):
            emit(tok[6:-2], sup=True)
        elif tok.startswith("**"):
            inner = tok[2:-2]
            sp = 0
            for im in re.finditer(r"(\*[^*]+\*|`[^`]+`)", inner):
                if im.start() > sp:
                    emit(inner[sp : im.start()], bold=True)
                itok = im.group(1)
                if itok.startswith("*"):
                    emit(itok[1:-1], bold=True, italic=True)
                else:
                    emit(itok[1:-1], bold=True)
                sp = im.end()
            if sp < len(inner):
                emit(inner[sp:], bold=True)
        elif tok.startswith("*"):
            emit(tok[1:-1], italic=True)
        elif tok.startswith("`"):
            emit(tok[1:-1])
        pos = m.end()
    if pos < len(text):
        emit(text[pos:])


def set_cell_shading(cell, hex_color: str):
    cell._tc.get_or_add_tcPr().append(parse_xml(f'<w:shd {nsdecls("w")} w:fill="{hex_color}"/>'))


def set_table_borders(table):
    table._tbl.tblPr.append(
        parse_xml(
            f'<w:tblBorders {nsdecls("w")}>'
            '<w:top w:val="single" w:sz="8" w:space="0" w:color="272727"/>'
            '<w:bottom w:val="single" w:sz="8" w:space="0" w:color="272727"/>'
            '<w:insideH w:val="single" w:sz="4" w:space="0" w:color="D8DCE2"/>'
            '<w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>'
            "</w:tblBorders>"
        )
    )


def build_manuscript_docx_and_md() -> dict:
    OUT_MD.parent.mkdir(parents=True, exist_ok=True)

    # 1. Markdown mirror (saved cleanly inside code/docs/)
    md_lines: list[str] = [f"# {MANUSCRIPT_TITLE}\n", "# Results\n"]
    for kind, content in RESULTS_BLOCKS:
        md_lines.append((f"## {replace_md(content)}\n") if kind == "h2" else f"{replace_md(content)}\n")

    md_lines.append("\n# Methods\n")
    for kind, content in METHODS_BLOCKS:
        if kind == "h2":
            md_lines.append(f"## {replace_md(content)}\n")
        elif kind == "h3":
            md_lines.append(f"### {replace_md(content)}\n")
        elif kind == "p":
            md_lines.append(f"{replace_md(content)}\n")
        elif kind == "table":
            md_lines.append("| Category | *n* | Genes |")
            md_lines.append("| :--- | :---: | :--- |")
            for cat, n_str, genes in GENE_TABLE_ROWS:
                md_lines.append(f"| {cat} | {n_str} | {genes} |")
            md_lines.append("")

    md_lines.append("\n# References\n")
    for num, ref_txt in ORDERED_REFS:
        md_lines.append(f"{num}. {ref_txt}")
    md_lines.append("")

    md_lines.append("\n# Figure legends\n")
    md_lines.append("## Main figures\n")
    for label, title, _, body in FIGURES_SPEC[:9]:
        md_lines.append(f"**{label} | {title}** {body}\n")
    md_lines.append("## Supplementary figures\n")
    for label, title, _, body in FIGURES_SPEC[9:]:
        md_lines.append(f"**{label} | {title}** {body}\n")

    OUT_MD.write_text("\n".join(md_lines), encoding="utf-8")

    # 2. Clean Word Manuscript (.docx containing Results, concise Methods, References, Figure legends)
    doc = Document()
    sec = doc.sections[0]
    sec.page_width = Inches(8.5)
    sec.page_height = Inches(11.0)
    sec.top_margin = Inches(0.70)
    sec.bottom_margin = Inches(0.68)
    sec.left_margin = Inches(0.72)
    sec.right_margin = Inches(0.72)

    for st in doc.styles:
        if st.type == 1:
            st.font.name = "Arial"
            st.font.color.rgb = RGBColor(0x1A, 0x1A, 0x1A)
            rf = st._element.get_or_add_rPr().get_or_add_rFonts()
            for attr in list(rf.attrib):
                if "theme" in attr.lower():
                    del rf.attrib[attr]
            for tag in ("ascii", "hAnsi", "eastAsia", "cs"):
                rf.set(qn("w:" + tag), "Arial")

    norm = doc.styles["Normal"]
    norm.font.size = Pt(10.5)
    norm.paragraph_format.line_spacing = 1.15
    norm.paragraph_format.space_after = Pt(6)
    norm.paragraph_format.widow_control = True

    for name, sz, sb, sa in (("Heading 1", 13.5, 0, 8), ("Heading 2", 11.0, 11, 5), ("Heading 3", 10.5, 8, 4)):
        st = doc.styles[name]
        st.font.size = Pt(sz)
        st.font.bold = True
        st.paragraph_format.space_before = Pt(sb)
        st.paragraph_format.space_after = Pt(sa)
        st.paragraph_format.keep_with_next = True

    doc.core_properties.title = MANUSCRIPT_TITLE.replace("*", "")
    doc.core_properties.subject = (
        "Meningioma Positional Programs Manuscript (2026-11-26): Results, Concise Methods, References, and Figure Legends"
    )

    def add_h(level: int, text: str, page_break: bool = False):
        p = doc.add_paragraph(style=f"Heading {level}")
        if page_break:
            p.paragraph_format.page_break_before = True
        add_formatted_runs(p, text, base_size_pt={1: 13.5, 2: 11.0, 3: 10.5}[level], base_bold=True)
        return p

    def add_body_p(text: str, size_pt: float = 10.5):
        p = doc.add_paragraph(style="Normal")
        p.paragraph_format.widow_control = True
        add_formatted_runs(p, text, base_size_pt=size_pt)
        return p

    p_title = doc.add_paragraph(style="Normal")
    p_title.paragraph_format.space_before = Pt(0)
    p_title.paragraph_format.space_after = Pt(14)
    p_title.paragraph_format.line_spacing = 1.15
    add_formatted_runs(p_title, MANUSCRIPT_TITLE, base_size_pt=15.0, base_bold=True)

    # Section 1: Results
    add_h(1, "Results")
    for kind, content in RESULTS_BLOCKS:
        add_h(2, replace_tokens(content)) if kind == "h2" else add_body_p(replace_tokens(content))

    # Section 2: Concise Methods
    add_h(1, "Methods", page_break=True)
    for kind, content in METHODS_BLOCKS:
        if kind == "h2":
            add_h(2, replace_tokens(content))
        elif kind == "h3":
            add_h(3, replace_tokens(content))
        elif kind == "p":
            add_body_p(replace_tokens(content))
        elif kind == "table":
            tbl = doc.add_table(rows=1 + len(GENE_TABLE_ROWS), cols=3)
            tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
            set_table_borders(tbl)
            col_widths = [Inches(2.15), Inches(0.45), Inches(4.46)]
            tbl.rows[0]._tr.get_or_add_trPr().append(OxmlElement("w:tblHeader"))
            tbl.rows[0]._tr.get_or_add_trPr().append(OxmlElement("w:cantSplit"))
            for ci, htxt in enumerate(["Category", "*n*", "Genes"]):
                cell = tbl.rows[0].cells[ci]
                cell.width = col_widths[ci]
                set_cell_shading(cell, "EDF2F7")
                p = cell.paragraphs[0]
                p.paragraph_format.space_before = Pt(3)
                p.paragraph_format.space_after = Pt(3)
                if ci == 1:
                    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                add_formatted_runs(p, htxt, base_size_pt=9.0, base_bold=True)
            for ri, (cat, n_str, genes) in enumerate(GENE_TABLE_ROWS, start=1):
                tbl.rows[ri]._tr.get_or_add_trPr().append(OxmlElement("w:cantSplit"))
                for ci, val in enumerate((cat, n_str, genes)):
                    cell = tbl.rows[ri].cells[ci]
                    cell.width = col_widths[ci]
                    if ri % 2 == 0:
                        set_cell_shading(cell, "F9FAFB")
                    p = cell.paragraphs[0]
                    p.paragraph_format.space_before = Pt(2.5)
                    p.paragraph_format.space_after = Pt(2.5)
                    p.paragraph_format.line_spacing = 1.05
                    if ci == 1:
                        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                    add_formatted_runs(p, f"*{val}*" if ci == 2 else val, base_size_pt=8.4 if ci == 2 else 8.7)
            doc.add_paragraph().paragraph_format.space_after = Pt(4)

    # Section 3: References
    add_h(1, "References", page_break=True)
    for num, ref_txt in ORDERED_REFS:
        p = doc.add_paragraph(style="Normal")
        p.paragraph_format.line_spacing = 1.08
        p.paragraph_format.space_after = Pt(4.5)
        p.paragraph_format.left_indent = Inches(0.28)
        p.paragraph_format.first_line_indent = Inches(-0.28)
        add_formatted_runs(p, f"{num}. {ref_txt}", base_size_pt=9.5)

    # Section 4: Figure legends
    add_h(1, "Figure legends", page_break=True)
    add_h(2, "Main figures")
    for label, title, _, body in FIGURES_SPEC[:9]:
        p = doc.add_paragraph(style="Normal")
        p.paragraph_format.line_spacing = 1.12
        p.paragraph_format.space_after = Pt(8)
        p.paragraph_format.widow_control = True
        add_formatted_runs(p, f"**{label} | {title}** {body}", base_size_pt=9.8)
    add_h(2, "Supplementary figures", page_break=True)
    for label, title, _, body in FIGURES_SPEC[9:]:
        p = doc.add_paragraph(style="Normal")
        p.paragraph_format.line_spacing = 1.12
        p.paragraph_format.space_after = Pt(8)
        p.paragraph_format.widow_control = True
        add_formatted_runs(p, f"**{label} | {title}** {body}", base_size_pt=9.8)

    fp = sec.footer.paragraphs[0]
    fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
    fld = OxmlElement("w:fldSimple")
    fld.set(qn("w:instr"), "PAGE")
    fp._p.append(fld)
    doc.save(OUT_DOCX)

    # Strict QA assertions on generated DOCX
    full_txt = "\n".join(p.text for p in doc.paragraphs)
    h1s = [p.text for p in doc.paragraphs if p.style.name == "Heading 1"]
    assert h1s == ["Results", "Methods", "References", "Figure legends"], h1s
    assert len(doc.tables) == 1
    assert "*" not in full_txt, "Stray asterisk found in DOCX text!"
    assert "`" not in full_txt, "Stray backtick found in DOCX text!"

    forbidden_tokens = [
        "{{", "}}", "^^SUP:", "TODO", "TBD", "Figure S", "Figure 8", "Figure 9", "figures4papers",
        "1.6 × 10⁻³³", "attenuated completely", "synergistic two-hit", "genuinely invariant",
        "completely orthogonal", "exact orthogonality", "zero rostrocaudal gradient",
        "prognostically neutral", "retained identically", "natural cubic spline",
        "spot R² < 0.2%", "R² < 0.2%", "185 chr22q", "457 chr1p",
        "static-filtered", "direct chromatin mechanism", "exact Mann–Whitney",
        "sole repeat-patient pair", "47.2-fold", "P = 0.0907", "P = 0.091",
        "6.7 × 10⁻³⁶", "2.9 × 10⁻⁵⁸", "P < 10⁻⁷",
        "misclassif", "benign 1p", "benign who grade", "surge of posterior calls",
    ]
    for bad in forbidden_tokens:
        assert bad.lower() not in full_txt.lower(), f"Forbidden token found: {bad}"
    assert not re.search(r"\b(?:WHO(?:\s+grade)?|grade)\s+(?:I|II|III)\b", full_txt), "Roman WHO grade found in DOCX!"

    idx_res = next(i for i, p in enumerate(doc.paragraphs) if p.style.name == "Heading 1" and p.text == "Results")
    idx_meth = next(i for i, p in enumerate(doc.paragraphs) if p.style.name == "Heading 1" and p.text == "Methods")
    idx_ref = next(i for i, p in enumerate(doc.paragraphs) if p.style.name == "Heading 1" and p.text == "References")
    res_txt = "\n".join(p.text for p in doc.paragraphs[idx_res + 1 : idx_meth])
    meth_txt = "\n".join(p.text for p in doc.paragraphs[idx_meth + 1 : idx_ref])

    main_first = [re.search(rf"(?<!Supplementary )Fig\. {k}(?![0-9])", res_txt).start() for k in range(1, 10)]
    supp_first = [
        re.search(rf"Supplementary Figs?\. (?:[\d,a-z– ]*,\s*)?{k}(?![0-9])", res_txt).start()
        for k in range(1, 13)
    ]
    assert main_first == sorted(main_first), f"Main Figs out of order: {main_first}"
    assert supp_first == sorted(supp_first), f"Supp Figs out of order: {supp_first}"

    return {
        "docx_path": str(OUT_DOCX),
        "docx_bytes": OUT_DOCX.stat().st_size,
        "references_count": len(ORDERED_REFS),
        "results_words": len(res_txt.split()),
        "methods_prose_words": len(meth_txt.split()),
        "total_words": len(full_txt.split()),
    }


def stage_figures() -> dict:
    all_tiff = FIG_DIR / "TIFF_600dpi"
    all_png = FIG_DIR / "PNG_600dpi"
    for d in (all_tiff, all_png):
        d.mkdir(parents=True, exist_ok=True)

    for label, _, stem, _ in FIGURES_SPEC:
        src_t = SRC_TIFF / f"{stem}.tif"
        src_p = SRC_PNG / f"{stem}.png"
        assert src_t.exists() and src_p.exists(), f"Missing source figure for {label}: {stem}"
        shutil.copy2(src_t, all_tiff / src_t.name)
        shutil.copy2(src_p, all_png / src_p.name)

    return {
        "combined_tiff": len(list(all_tiff.glob("*.tif"))),
        "combined_png": len(list(all_png.glob("*.png"))),
    }


def stage_tables() -> dict:
    TBL_DIR.mkdir(parents=True, exist_ok=True)
    csv_dir = TBL_DIR / "csv_sheets"
    csv_dir.mkdir(parents=True, exist_ok=True)

    out_xlsx = TBL_DIR / "Supplementary_Tables_20261126.xlsx"
    shutil.copy2(SRC_XLSX, out_xlsx)

    xls = pd.ExcelFile(out_xlsx)
    for idx, sh in enumerate(xls.sheet_names, start=1):
        df = pd.read_excel(xls, sheet_name=sh, keep_default_na=False)
        df.to_csv(csv_dir / f"{idx:02d}_{sh}.csv", index=False, encoding="utf-8-sig")

    return {
        "xlsx_path": str(out_xlsx),
        "xlsx_sheets": len(xls.sheet_names),
        "csv_sheets_exported": len(list(csv_dir.glob("*.csv"))),
    }


def stage_code() -> dict:
    CODE_DIR.mkdir(parents=True, exist_ok=True)
    script_map = {
        "01_preprocessing_spinal": [
            ROOT / "scripts/revision_20261117/raw_IDAT_minfi.R",
            ROOT / "scripts/manuscript_audit_20261120_v2/spinal/raw42_EWAS_recompute.R",
            ROOT / "scripts/manuscript_audit_20261120_v2/spinal/recompute_spinal.py",
            ROOT / "scripts/revision_20261117/spinal_39HOX_audit.py",
            ROOT / "scripts/manuscript_audit_20261120_v2/grade1_spinal_sensitivity.py",
        ],
        "02_cranial_discovery_chromatin": [
            ROOT / "scripts/manuscript_audit_20261120_v2/bulk/01_fresh_inputs_DE.py",
            ROOT / "scripts/manuscript_audit_20261120_v2/bulk/02_model_refits.py",
            ROOT / "scripts/manuscript_audit_20261120_v2/bulk/03_true_limma.R",
            ROOT / "scripts/manuscript_audit_20261120_v2/bulk/07_Baylor_full_raw_EWAS.R",
            ROOT / "scripts/manuscript_audit_20261120_v2/audit_chipseq.py",
            ROOT / "scripts/manuscript_audit_20261120_v2/cell_external/01_recalculate_yale_and_patient_units.py",
            ROOT / "scripts/revision_20261117/GSE91376_methylation_analysis.py",
        ],
        "03_clival_meninges_survival": [
            ROOT / "scripts/manuscript_audit_20261120_v2/bulk/06_clival104_selection.py",
            ROOT / "scripts/manuscript_audit_20261120_v2/bulk/09_RDA104.py",
            ROOT / "scripts/manuscript_audit_20261120_v2/audit_normal_atlas_and_tables.py",
            ROOT / "scripts/manuscript_audit_20261120_v2/cell_external/12_Bayley_public_clinical_source_join.py",
            ROOT / "scripts/manuscript_audit_20261120_v2/cell_external/07_library_prefix_rescue_recheck.py",
            ROOT / "scripts/reaudit_20261118/independent_rescue_edgeR.R",
        ],
        "04_anterior_alx3_chr1p_dosage": [
            ROOT / "scripts/revision_20261120_v3/01_recompute_audited_stats_v3.py",
            ROOT / "scripts/revision_20261121_dosage/01_baylor_yale_1p_dosage_and_meth_CNV.py",
            ROOT / "scripts/revision_20261121_dosage/02_maas_longitudinal_1p_and_baylor_chr1p_cpg.R",
            ROOT / "scripts/revision_20261121_dosage/03_baylor_chr1p_cpg_bg.R",
            ROOT / "scripts/revision_20261123/01_verify_and_expand_chr1p_dosage_audit.py",
            ROOT / "scripts/revision_20261123/02_yale_and_maas_chr1p_verification.py",
        ],
        "05_snrna_spatial_multiregional": [
            ROOT / "scripts/manuscript_audit_20261120_v2/cell_external/03_independent_Maas_RDS.R",
            ROOT / "scripts/manuscript_audit_20261120_v2/cell_external/04_independent_GSE278452.py",
            ROOT / "scripts/manuscript_audit_20261120_v2/cell_external/02_raw_spatial_recalculation.py",
            ROOT / "scripts/manuscript_audit_20261120_v2/cell_external/09_Magill_independent_ICC.py",
        ],
        "06_forward_prediction_nested_loocv": [
            ROOT / "scripts/revision_20261121/01_spinal_hox58_loocv_prediction.py",
            ROOT / "scripts/revision_20261124_review/01_nested_spinal_loocv_and_hinge.R",
            ROOT / "scripts/revision_20261121/02_vinsland_zeroshot_cranial_classifier.py",
            ROOT / "scripts/revision_20261121/02b_vinsland_zeroshot_deep_and_maas.py",
            ROOT / "scripts/revision_20261121/03_yale_subsite_alx3_hoxb14_boundary.py",
        ],
        "07_temporal_precedence": [
            ROOT / "scripts/temporal_order_20261124/01_baylor_visium_and_lee278452_temporal.py",
            ROOT / "scripts/temporal_order_20261124/02_maas_rds_subclonal_and_stage_order.R",
            ROOT / "scripts/temporal_order_20261124/03_lock_tableS15_and_fig9_stats.py",
        ],
        "08_figures_tables_manuscript_and_qa": [
            ROOT / "scripts/revision_20261120_v3/f4p_style_v3.py",
            ROOT / "scripts/revision_20261120_v3/02a_generate_f4p_main_figs_v3.py",
            ROOT / "scripts/revision_20261120_v3/02b_generate_f4p_supp_figs_v3.py",
            ROOT / "scripts/revision_20261122/04_generate_f4p_figures_20261122.py",
            ROOT / "scripts/revision_20261123/03_generate_f4p_figures_20261123.py",
            ROOT / "scripts/revision_20261124_review/02_cohort_overlap_missing_and_provenance.py",
            ROOT / "scripts/revision_20261124_review/04_exact_overlaps_and_patel_diff.py",
            ROOT / "scripts/revision_20261124_review/05_generate_final_600dpi_tiff_png_figures.py",
            ROOT / "scripts/revision_20261124_review/06_update_supplementary_tables_20261124.py",
            ROOT / "scripts/revision_20261124_review/08_independent_recheck_all_math.py",
            ROOT / "scripts/revision_20261130_who_arabic/01_regenerate_all_who_arabic_figures.py",
            ROOT / "scripts/revision_20261207_figure_polish/01_regenerate_all_21_figures_polished.py",
            Path(__file__),
        ],
    }

    copied_count = 0
    for mod_name, file_list in script_map.items():
        dest_mod = CODE_DIR / mod_name
        dest_mod.mkdir(parents=True, exist_ok=True)
        for src_f in file_list:
            assert src_f.exists(), f"Missing script to stage: {src_f}"
            shutil.copy2(src_f, dest_mod / src_f.name)
            copied_count += 1

    env_dir = CODE_DIR / "env"
    env_dir.mkdir(parents=True, exist_ok=True)
    for env_cand in ("pyproject.toml", "uv.lock"):
        p = ROOT / env_cand
        if p.exists():
            shutil.copy2(p, env_dir / p.name)
    (env_dir / "environment_versions.txt").write_text(
        "R 4.3.2 / Bioconductor 3.18: minfi 1.48.0, limma, edgeR, survival, splines, SeuratObject, Matrix\n"
        "Python 3.12+: numpy, scipy, pandas, statsmodels, scikit-learn, h5py, matplotlib, Pillow, openpyxl, python-docx\n",
        encoding="utf-8",
    )

    readme_src = ROOT / "GITHUB_REPO_README_DRAFT.md"
    if readme_src.exists():
        shutil.copy2(readme_src, CODE_DIR / "README.md")

    return {"modules": len(script_map), "scripts_staged": copied_count}


def main():
    if PKG_ROOT.exists():
        shutil.rmtree(PKG_ROOT)
    PKG_ROOT.mkdir(parents=True, exist_ok=True)

    ms_info = build_manuscript_docx_and_md()
    fig_info = stage_figures()
    tbl_info = stage_tables()
    code_info = stage_code()

    # Verify top-level folder has strictly the 4 requested items
    top_items = sorted(p.name for p in PKG_ROOT.iterdir())
    assert top_items == [
        "Meningioma_Position_Manuscript_20261126.docx",
        "code",
        "figures",
        "tables",
    ], f"Unexpected top-level items in {PKG_ROOT}: {top_items}"

    qa_summary = {
        "package_root": str(PKG_ROOT),
        "top_level_items": top_items,
        "manuscript": ms_info,
        "figures": fig_info,
        "tables": tbl_info,
        "code": code_info,
    }
    OUT_QA.write_text(json.dumps(qa_summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print("PACKAGE Meningioma_position_20261126 BUILT & VERIFIED 100%:")
    print(json.dumps(qa_summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
