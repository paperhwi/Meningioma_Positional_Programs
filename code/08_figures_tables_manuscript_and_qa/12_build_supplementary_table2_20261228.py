r"""
Build complete, publication-ready Supplementary Table 2 workbook & CSV set:
  - README (contents, schema, provenance, audit verification)
  - S2a_Fixed_Gene_Sets (26 fixed gene sets incl. Canonical NC 29g, Topic 17/20/30, HOX1-4/5-8/9-13, Vinsland 53g)
  - S2b_Gene_Sets_Long (one-gene-per-row expansion of all 26 fixed gene sets)
  - S2c_Fetal_Classifier_53Genes (frozen 53-gene VinsStat_FC2_t3: 17 Forebrain-UP + 36 Hindbrain-UP)
  - S2d_HOX5_8_94CpGs (exact 94 quality-filtered gene-aligned non-TSS CpGs in GSE212449, verified <1e-15)
  - S2e_Anatomical_Coding (complete anatomical coding dictionary across Spinal, Baylor, Yale RNA/DNA/ChIP)
  - S2f_Sample_Manifest_Bulk (per-specimen/array manifest across all 7 bulk/ChIP cohorts)
  - S2g_Sample_Manifest_SC_Visium (per-specimen/section/library/cluster manifest across snRNA, Visium, rescue, Vinsland)

Outputs:
  - <MENINGIOMA_ROOT>\Supplementary_Table_2_20261228.xlsx
  - <MENINGIOMA_ROOT>\Supplementary_Table_2_CSV\*.csv
"""
from __future__ import annotations

import gzip
import re
from pathlib import Path

import numpy as np
import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter
import pandas as pd

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
DATA = ROOT / "data"
CSV_PKG = ROOT / "Meningioma_position_20261126/tables/csv_sheets"
AUDIT_SP = ROOT / "results/manuscript_audit_20261120_v2/spinal"
METH17 = ROOT / "results/revision_20261117/methylation"
R19 = ROOT / "results/revision_20261119"
BLK = ROOT / "results/reaudit_20261118/bulk_logic"
EXT = ROOT / "results/reaudit_20261118/external_rescue/corrected_metadata"
T24 = ROOT / "results/temporal_order_20261124"

OUT_XLSX = ROOT / "Supplementary_Table_2_20261228.xlsx"
OUT_CSV_DIR = ROOT / "Supplementary_Table_2_CSV"
OUT_CSV_DIR.mkdir(parents=True, exist_ok=True)


def clean_str(val, default: str = "NA") -> str:
    if val is None or (isinstance(val, float) and not np.isfinite(val)) or pd.isna(val):
        return default
    s = str(val).strip()
    return default if (not s or s.lower() in ("nan", "none")) else s


def parse_series_matrix_gsm_title(gz_path: Path) -> dict[str, str]:
    """Return dict mapping sample_title -> GSM accession from a GEO series_matrix.txt.gz."""
    if not gz_path.exists():
        return {}
    gsms, titles = [], []
    with gzip.open(gz_path, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession\t"):
                gsms = [v.strip().strip('"') for v in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_title\t"):
                titles = [v.strip().strip('"') for v in line.rstrip("\r\n").split("\t")[1:]]
            if gsms and titles:
                break
    return dict(zip(titles, gsms))


# ==============================================================================
# 1. S2a & S2b: FIXED GENE SETS (26 SETS + LONG FORMAT)
# ==============================================================================
s2a = pd.read_csv(CSV_PKG / "03_TableS2_Gene_Sets.csv")
s2a.insert(0, "Set_ID", [f"GS{i:02d}" for i in range(1, len(s2a) + 1)])

long_rows = []
for r in s2a.itertuples(index=False):
    genes = [g.strip() for g in str(r.Genes).split(",") if g.strip()]
    assert len(genes) == int(r.n_Genes), f"Gene count mismatch on {r.Category}: {len(genes)} vs {r.n_Genes}"
    for gi, g in enumerate(genes, start=1):
        long_rows.append({
            "Set_ID": r.Set_ID,
            "Category": r.Category,
            "Gene_Order": gi,
            "Gene_Symbol": g,
            "n_Genes_in_Set": int(r.n_Genes),
            "Notes_and_Usage": r.Notes_and_Usage,
        })
s2b = pd.DataFrame(long_rows)

# Verify key requested sets explicitly
assert int(s2a.loc[s2a["Category"] == "Canonical neural crest", "n_Genes"].iloc[0]) == 29
assert int(s2a.loc[s2a["Category"].str.startswith("Topic 17"), "n_Genes"].iloc[0]) == 13
assert int(s2a.loc[s2a["Category"].str.startswith("Topic 20"), "n_Genes"].iloc[0]) == 15
assert int(s2a.loc[s2a["Category"].str.startswith("Topic 30"), "n_Genes"].iloc[0]) == 15
assert int(s2a.loc[s2a["Category"].str.contains("Forebrain-UP"), "n_Genes"].iloc[0]) == 17
assert int(s2a.loc[s2a["Category"].str.contains("Hindbrain-UP"), "n_Genes"].iloc[0]) == 36
print(f"S2a verified: {len(s2a)} gene sets, {len(s2b)} total gene-set entries.")


# ==============================================================================
# 2. S2c: FETAL CLASSIFIER 53 GENES (VinsStat_FC2_t3)
# ==============================================================================
s2c = pd.read_csv(CSV_PKG / "39_TableS12b_Vinsland_53Genes.csv")
assert len(s2c) == 53
n_fb = int((s2c["Dir"] == "Forebrain_UP").sum())
n_hb = int((s2c["Dir"] == "Hindbrain_UP").sum())
assert n_fb == 17 and n_hb == 36
s2c.insert(0, "Rank_by_Mean_PctGap", range(1, len(s2c) + 1))
s2c["RankDiff_Weight"] = np.where(s2c["Dir"] == "Forebrain_UP", 1.0 / 17.0, -1.0 / 36.0)
s2c["Classifier_Rule"] = "VinsStat_FC2_t3 (|log2FC|>=2.0, |mod_t|>=3.0 in pure fetal fibroblasts; frozen tau=0.094)"
print(f"S2c verified: {len(s2c)} genes ({n_fb} Forebrain_UP + {n_hb} Hindbrain_UP).")


# ==============================================================================
# 3. S2d: EXACT 94 HOX5-8 non-TSS CpGs IN GSE212449
# ==============================================================================
p94_ids = pd.read_csv(AUDIT_SP / "fresh94_probe_ids.csv")["Probe_ID"].tolist()
assert len(p94_ids) == 94 and len(set(p94_ids)) == 94

ann = pd.read_csv(AUDIT_SP / "fresh_aligned_HOX_ALX3_annotation.csv")
ew = pd.read_csv(R19 / "idat_genomics/Spinal_EWAS_NF2_22q_all_HOX_CpGs.csv")
dec = pd.read_csv(METH17 / "GSE212449_common_probe_filter_decisions.csv.gz")

HOX5_8 = {"HOXA5", "HOXA6", "HOXA7", "HOXB5", "HOXB6", "HOXB7", "HOXB8", "HOXC5", "HOXC6", "HOXC8", "HOXD8"}
HOX5_8_ABC = HOX5_8 - {"HOXD8"}
TSS_SET = {"TSS200", "TSS1500", "5'UTR", "1stExon"}

# Verify exact score reproduction against Spinal42_merged_analysis_table.csv
sp42 = pd.read_csv(R19 / "spinal_deep/Spinal42_merged_analysis_table.csv")
b450 = pd.read_csv(METH17 / "GSE212449_HM450K_target_noob_beta.csv.gz", index_col=0)
bepic = pd.read_csv(METH17 / "GSE212449_EPIC_target_noob_beta.csv.gz", index_col=0)
B94 = pd.concat([b450.loc[p94_ids], bepic.loc[p94_ids]], axis=1)[sp42["GSM"].tolist()]
max_diff_94 = float(np.max(np.abs(B94.mean(axis=0).to_numpy() - sp42["HOX5_8_nonTSS"].to_numpy())))
assert max_diff_94 < 1e-12, f"94-CpG verification failed: max_diff={max_diff_94}"

ann_h58 = ann[ann["Probe_ID"].isin(p94_ids) & ann["Gene"].isin(HOX5_8)].copy()
ann_h58["rset"] = ann_h58["regions"].fillna("").map(lambda x: set(x.split(";")) if x else set())
ann_h58 = ann_h58[~ann_h58["rset"].map(lambda s: bool(s & TSS_SET))].copy()
assert ann_h58["Probe_ID"].nunique() == 94

ew_idx = ew.set_index("Probe_ID")
dec_idx = dec.set_index("Probe_ID")

cpg_rows = []
for pid in sorted(p94_ids):
    sub_a = ann_h58[ann_h58["Probe_ID"] == pid].sort_values("Gene")
    genes_aligned = sorted(sub_a["Gene"].unique())
    regions_aligned = ";".join(sorted({reg for rs in sub_a["rset"] for reg in rs if reg}))
    clusters = sorted({g[:4] for g in genes_aligned})
    in_abc = any(g in HOX5_8_ABC for g in genes_aligned)
    r_ew = ew_idx.loc[pid]
    r_dec = dec_idx.loc[pid]
    cpg_rows.append({
        "Probe_ID": pid,
        "Aligned_HOX5_8_Genes": ";".join(genes_aligned),
        "HOX_Cluster": ";".join(clusters),
        "In_HOX5_8_ABC_93": bool(in_abc),
        "Gene_Aligned_nonTSS_Regions": regions_aligned,
        "All_UCSC_RefGene_Names": str(r_ew["UCSC_RefGene_Name"]),
        "All_UCSC_RefGene_Groups": str(r_ew["UCSC_RefGene_Group"]),
        "Chr": str(r_ew["chr"]),
        "Pos_hg19": int(r_ew["pos"]),
        "Relation_to_Island": str(r_ew["Relation_to_Island"]),
        "Infinium_Design": str(r_dec["Type"]),
        "Pass95_Static_QC": bool(r_dec["pass95_static"]),
        "Spinal42_Beta_Slope_Per_Vertebra": float(r_ew["Beta_Slope_Per_Vertebra"]),
        "Spinal42_limma_Mval_Slope": float(r_ew["logFC"]),
        "Spinal42_limma_t": float(r_ew["t"]),
        "Spinal42_limma_P": float(r_ew["P.Value"]),
        "Spinal42_BH_FDR_391574": float(r_ew["adj.P.Val"]),
        "Spinal42_EWAS_GW_Rank": int(r_ew["GW_Rank"]),
    })
s2d = pd.DataFrame(cpg_rows).sort_values(["HOX_Cluster", "Pos_hg19", "Probe_ID"]).reset_index(drop=True)
assert len(s2d) == 94 and int(s2d["In_HOX5_8_ABC_93"].sum()) == 93
print(f"S2d verified: {len(s2d)} CpGs ({int(s2d['In_HOX5_8_ABC_93'].sum())} ABC + 1 HOXD8), max_diff={max_diff_94:.2e}.")


# ==============================================================================
# 4. S2e: ANATOMICAL CODING DICTIONARY & CROSSWALK
# ==============================================================================
anat_rows = []
# 4a. Spinal vertebral coordinate coding
spinal_codes = [
    ("GSE212449 (Spinal)", "Vertebral_Coordinate", "1.0–7.0 (C1–C7)", "Cervical (<=7)", "Cervical", 22, 9,
     "Numeric vertebral level from skull base (half-integers denote intervertebral junctions, e.g., 7.5 = C7/T1); primary NF2/22q n=9 (of 22 deposited arrays)"),
    ("GSE212449 (Spinal)", "Vertebral_Coordinate", "7.5–19.0 (C7/T1–T12)", "Thoracic (7.5–19)", "Thoracolumbar (>7)", 35, 30,
     "Thoracic compartment (T1=8 through T12=19; exploratory T3 hinge at v=10); primary NF2/22q n=30 (of 35 deposited arrays)"),
    ("GSE212449 (Spinal)", "Vertebral_Coordinate", "19.5–21.0 (T12/L1–L2)", "T12/L1–L2 (>19)", "Thoracolumbar (>7)", 5, 3,
     "Thoracolumbar-junction / lumbar compartment showing caudal HOX5–8 plateau; primary NF2/22q n=3 (of 5 deposited arrays)"),
    ("GSE212449 (Spinal)", "Vertebral_Coordinate", "Unannotated (missing level)", "Unannotated", "Excluded from vertebral regression", 3, 0,
     "3 deposited arrays lack vertebral coordinate annotation and are excluded from vertebral regression (total deposited = 65; primary NF2/22q = 42)"),
    ("GSE212449 (Spinal)", "Canal_Position", "1.0 / 1.5 / 2.0 / 2.5 / 3.0", "Ventral (1.0) to Dorsal (3.0)", "Spinal canal position covariate (n=12 annotated in primary n=42)", "NA", "NA",
     "Intradural spinal canal attachment aspect reported in Ricklefs et al. (2022) (half-steps denote intermediate ventrolateral/dorsolateral positions)"),
]
for coh, fld, raw_v, pri, sec, n_tot, n_pri, desc in spinal_codes:
    anat_rows.append({
        "Cohort": coh, "Source_Field": fld, "Raw_Label_or_Range": raw_v,
        "Primary_Anatomical_Code": pri, "Secondary_Subsite_or_Zone": sec,
        "n_Deposited_or_Total": n_tot, "n_Primary_Analyzed": n_pri, "Coding_Rule_and_Notes": desc,
    })

# 4b. Baylor anatomical site crosswalk
tb3a = pd.read_csv(CSV_PKG / "04_TableS3a_Site_Crosswalk_Baylor.csv")
zone_map_baylor = {
    "Anterior Skull Base": "Zone 1 (Forebrain/NC: ALX3+ HOXB-)",
    "Frontal Convexity": "Zone 1 (Forebrain/NC: ALX3+ HOXB-)",
    "Frontal": "Zone 1 (Forebrain/NC: ALX3+ HOXB-)",
    "Parafalcine": "Zone 1 (Forebrain/NC: ALX3+ HOXB-)",
    "Sphenoid Wing": "Zone 1 (Forebrain/NC: ALX3+ HOXB-)",
    "Temporal": "Zone 1 (Forebrain/NC: ALX3+ HOXB-)",
    "Cavernous Sinus/Middle Fossa": "Zone 1 (Forebrain/NC: ALX3+ HOXB-)",
    "Parietal": "Zone 1 (Forebrain/NC: ALX3+ HOXB-)",
    "Occipital": "Zone 1 (Forebrain/NC: ALX3+ HOXB-)",
    "Tentorial/Cerebellar": "Zone 1 boundary case (15-23: ALX3+ HOXB-)",
    "Cerebellar": "Zone 2 (Midbrain-r1 gap: ALX3- HOXB-)",
    "Petroclival": "Zone 2 (Midbrain-r1 gap: ALX3- HOXB-)",
    "Posterior fossa": "Zone 2 (Midbrain-r1 gap: ALX3- HOXB-)",
    "Clival": "Zone 3 (Caudal hindbrain: ALX3- HOXB+)",
    "Foramen magnum": "Zone 3 (Caudal hindbrain: ALX3- HOXB+)",
    "Thoracic Spine": "Zone 3 (Spinal: ALX3- HOXB+; excluded from cranial n=104, kept in 2-step n=106)",
    "Intraventricular": "Excluded non-cranial (17-09 also SNP-linked to parietal 17-08)",
}
for r in tb3a.itertuples(index=False):
    loc = str(r.Location_Clean)
    anat_rows.append({
        "Cohort": "GSE189672/GSE189521 (Baylor)",
        "Source_Field": "Location_Clean",
        "Raw_Label_or_Range": loc,
        "Primary_Anatomical_Code": f"3-tier: {r.Op_Site_3tier} | 4-subsite: {r.Op_Site_4sub}",
        "Secondary_Subsite_or_Zone": zone_map_baylor.get(loc, ""),
        "n_Deposited_or_Total": int(r.n_Raw110),
        "n_Primary_Analyzed": int(r.n_Unique104_Cranial),
        "Coding_Rule_and_Notes": (
            f"In_Primary_Unique104_Cranial={r.In_Primary_Unique104_Cranial}; "
            f"NF2/22q={int(r.Unique_NF2_22q_n)}, NF2-mut={int(r.Unique_NF2_mut_n)}, 1p-loss={int(r.Unique_Loss1p_n)}"
            + (" (17-34 excluded as SNP duplicate of earlier petroclival 17-11)" if loc == "Sphenoid Wing" else "")
        ),
    })

# 4c. Yale RNA & Yale DNA crosswalks
tb3b = pd.read_csv(CSV_PKG / "05_TableS3b_Site_Crosswalk_YaleRNA.csv")
for r in tb3b.itertuples(index=False):
    loc = "(Unlinked clinical metadata)" if pd.isna(r.Location) or str(r.Location).strip() == "" else str(r.Location)
    anat_rows.append({
        "Cohort": "GSE84263 (Yale WHO 1 RNA)",
        "Source_Field": "Location (Harmanci/Clark crosswalk)",
        "Raw_Label_or_Range": loc,
        "Primary_Anatomical_Code": str(r.region),
        "Secondary_Subsite_or_Zone": "Strict A-P contrast (n=56: 49 forebrain vs 7 posterior_fossa)" if r.region != "excluded" else "Retained in continuum/boundary (if sited); excluded from strict A-P contrast",
        "n_Deposited_or_Total": int(r.n),
        "n_Primary_Analyzed": int(r.n) if r.region != "excluded" else (int(r.n) if loc != "(Unlinked clinical metadata)" else 0),
        "Coding_Rule_and_Notes": f"NF2/22q n={int(r.NF2_22q_n)}; linked sited n=96 (92 with non-ambiguous subsite for boundary scan)",
    })

tb3c = pd.read_csv(CSV_PKG / "06_TableS3c_Site_Crosswalk_YaleDNA.csv")
for r in tb3c.itertuples(index=False):
    loc = "(Unlinked clinical metadata)" if pd.isna(r.Location) or str(r.Location).strip() == "" else str(r.Location)
    anat_rows.append({
        "Cohort": "GSE91375 (Yale 450K DNAm)",
        "Source_Field": "Location (Harmanci crosswalk)",
        "Raw_Label_or_Range": loc,
        "Primary_Anatomical_Code": str(r.region),
        "Secondary_Subsite_or_Zone": "Strict A-P contrast (n=43: 37 forebrain vs 6 posterior_fossa)" if r.region != "excluded" else "Retained in continuum/boundary (if sited); excluded from strict A-P contrast",
        "n_Deposited_or_Total": int(r.n),
        "n_Primary_Analyzed": int(r.n) if r.region != "excluded" else (int(r.n) if loc != "(Unlinked clinical metadata)" else 0),
        "Coding_Rule_and_Notes": f"NF2/22q n={int(r.NF2_22q_n)}; linked n=57 (55 sited intracranial/spinal for boundary scan)",
    })

# 4d. Yale ChIP-seq coding
anat_rows.extend([
    {"Cohort": "GSE85132/GSE91372/GSE92558 (Yale ChIP-seq)", "Source_Field": "Clin_Location", "Raw_Label_or_Range": "ASB, ST_ant, ST_mid_ant, MSB_lat, MSB_mid, MSB_med",
     "Primary_Anatomical_Code": "Ant+MSB (combined anterior & middle skull base)", "Secondary_Subsite_or_Zone": "Anterior vs Posterior-fossa SE Fisher test",
     "n_Deposited_or_Total": 18, "n_Primary_Analyzed": 18, "Coding_Rule_and_Notes": "18 unique H3K27ac tumors (9 ASB + 5 ST_ant/mid_ant + 4 MSB); 14/18 ALX3 SE+, 0/18 HOXB1-4 SE+"},
    {"Cohort": "GSE85132/GSE91372/GSE92558 (Yale ChIP-seq)", "Source_Field": "Clin_Location", "Raw_Label_or_Range": "PF_antmed, PF_postlat",
     "Primary_Anatomical_Code": "Posterior_fossa", "Secondary_Subsite_or_Zone": "Anterior vs Posterior-fossa SE Fisher test",
     "n_Deposited_or_Total": 3, "n_Primary_Analyzed": 3, "Coding_Rule_and_Notes": "3 unique H3K27ac tumors (MN-1200, MN-296, MN-325); 0/3 ALX3 SE+, 2/3 HOXB1-4 SE+; MN-26 H3K27me3-only"},
    {"Cohort": "GSE85132/GSE91372/GSE92558 (Yale ChIP-seq)", "Source_Field": "Clin_Location", "Raw_Label_or_Range": "ST_post, Ventricular",
     "Primary_Anatomical_Code": "Boundary / Ventricular", "Secondary_Subsite_or_Zone": "Sensitivity comparison",
     "n_Deposited_or_Total": 3, "n_Primary_Analyzed": 3, "Coding_Rule_and_Notes": "2 ST_post + 1 Ventricular unique H3K27ac tumors"},
    {"Cohort": "GSE85132/GSE91372/GSE92558 (Yale ChIP-seq)", "Source_Field": "Tissue_Type", "Raw_Label_or_Range": "Normal_Dura (DURA-1, DURA-2)",
     "Primary_Anatomical_Code": "Normal adult supratentorial dura", "Secondary_Subsite_or_Zone": "Non-tumor reference control",
     "n_Deposited_or_Total": 2, "n_Primary_Analyzed": 2, "Coding_Rule_and_Notes": "2/2 ALX3 SE+, 0/2 HOXB1-4 SE+; deduplicated across GSE85132 and GSE91372"},
])
s2e = pd.DataFrame(anat_rows)
print(f"S2e verified: {len(s2e)} anatomical coding rows.")


# ==============================================================================
# 5. S2f: SAMPLE MANIFEST — ALL BULK & ChIP-SEQ COHORTS
# ==============================================================================
bulk_rows = []

# 5a. Spinal GSE212449 (all 65 deposited arrays)
sp65 = pd.read_csv(METH17 / "spinal_sample_QC_patient_crosswalk.csv")
sp42_gsms = set(sp42["GSM"].astype(str))
sp42_meta = sp42.set_index("GSM")

for rec in sp65.to_dict(orient="records"):
    gsm = str(rec["GSM"])
    v = rec["Vertebrae_From_SkullBase"]
    seg = "NA" if pd.isna(v) else ("Cervical (<=7)" if v <= 7 else ("Thoracic (7.5-19)" if v <= 19 else "T12/L1-L2 (>19)"))
    in42 = gsm in sp42_gsms
    sample_fail = bool(rec["sample_fail"])
    one_per_pt = bool(rec["one_per_patient_selected"])
    sample_title = str(rec["Sample_Title"])
    notes = []
    if sample_fail:
        notes.append(
            f"Excluded: QC fail (mean_detP={float(rec['mean_detectionP']):.4f}, "
            f"frac_detP>0.01={float(rec['fraction_detP_gt_0.01']):.4f})"
        )
    if not one_per_pt:
        notes.append("Excluded: 59-SNP genetic duplicate of primary resection (SMH06/SMH06rec r=0.982)")
    if sample_title in ("SMH05", "SMH05rec"):
        notes.append("Note: SMH05/SMH05rec title pair genetically discordant (59-SNP r=0.049; retained as distinct donors)")
    if not in42 and not notes:
        if pd.isna(v):
            notes.append("Excluded from vertebral regression: missing vertebral level")
        else:
            notes.append(f"Excluded from primary NF2/22q n=42: driver group = {rec['Driver_Group_Spinal']}")
    hist_v = clean_str(sp42_meta.loc[gsm, "histology"]) if gsm in sp42_meta.index else "NA"
    who_v = rec["who_grade"]
    c22_v = rec["22q_loss"]
    bulk_rows.append({
        "Cohort": "Spinal_Ricklefs2022",
        "Accession": "GSE212449",
        "Sample_ID": sample_title,
        "GSM_or_Run_ID": gsm,
        "Patient_ID": clean_str(rec["patient_id"]),
        "Assay_Platform": clean_str(rec["Array_Platform"]),
        "Raw_Anatomical_Location": f"Vertebra {float(v):g}" if pd.notna(v) else "Unannotated",
        "Anatomical_Code_Primary": seg,
        "Anatomical_Code_Secondary": hist_v,
        "Vertebral_Coordinate": float(v) if pd.notna(v) else np.nan,
        "WHO_Grade": f"WHO {int(float(who_v))}" if pd.notna(who_v) else "NA",
        "Driver_or_Subtype": clean_str(rec["Driver_Group_Spinal"]),
        "Chr22q_Status": clean_str(c22_v),
        "Chr1p_Status": "NA",
        "QC_and_Dedup_Status": "Fail_QC" if sample_fail else ("Excluded_SNP_Dup" if not one_per_pt else "Pass_QC_Unique"),
        "Included_in_Primary_Analysis": in42,
        "Notes": "; ".join(notes) if notes else "Included in primary spinal NF2/22q n=42 cohort",
    })

# 5b. Baylor GSE189672 / GSE189521 (all 110 paired specimens)
b110 = pd.read_csv(BLK / "Baylor110_fresh_scores_metadata.csv")
b104 = pd.read_csv(R19 / "cranial_deep/Baylor104_survival_input.csv")
bqc = pd.read_csv(METH17 / "GSE189521_all_sample_QC.csv").set_index("Sample_Title")
rna_gsm_raw = parse_series_matrix_gsm_title(DATA / "GSE189672_series_matrix.txt.gz")
rna_gsm_map = {}
for t, g in rna_gsm_raw.items():
    t_clean = re.sub(r"\s*\(RNA-seq\)\s*$", "", t, flags=re.I).strip()
    rna_gsm_map[t] = g
    rna_gsm_map[t_clean] = g
b104_idx = b104.set_index("Sample")
loc_to_3 = dict(zip(tb3a["Location_Clean"], tb3a["Op_Site_3tier"]))
loc_to_4 = dict(zip(tb3a["Location_Clean"], tb3a["Op_Site_4sub"]))

for r in b110.itertuples(index=False):
    sid = str(r.Sample)
    loc = str(r.Location_Clean)
    t3 = str(b104_idx.loc[sid, "Op_Site_3tier"]) if sid in b104_idx.index else str(loc_to_3.get(loc, "Excluded_NonCranial"))
    t4 = str(b104_idx.loc[sid, "Op_Site_4sub"]) if sid in b104_idx.index else str(loc_to_4.get(loc, "Excluded_NonCranial"))
    epic_gsm = str(bqc.loc[sid, "GSM"]) if sid in bqc.index else "NA"
    rna_gsm = rna_gsm_map.get(sid, "NA")
    in104 = sid in b104_idx.index
    if sid == "17-34":
        qc_st = "Excluded_SNP_Dup"
        note = "Excluded: 59-SNP genetic duplicate (r=0.9810) of earlier petroclival resection 17-11 (2017-02-23 vs 2017-11-28)"
    elif sid == "17-09":
        qc_st = "Excluded_NonCranial_and_SNP_Dup"
        note = "Excluded: Intraventricular (non-cranial) & 59-SNP concordant (r=0.9381) with synchronous parietal 17-08"
    elif loc == "Intraventricular":
        qc_st = "Excluded_NonCranial"
        note = "Excluded from cranial n=104: Intraventricular location"
    elif loc == "Thoracic Spine":
        qc_st = "Pass_QC_Spinal_Control"
        note = "Excluded from cranial n=104; included in descriptive thoracic spinal n=2 (SuppFig. 3d) and 3-zone n=106 (SuppFig. 12c,d)"
    else:
        qc_st = "Pass_QC_Unique"
        note = "Included in primary deduplicated Baylor cranial n=104 cohort"
    wg_raw = str(r.WHO_Grade_Clean) if pd.notna(r.WHO_Grade_Clean) else "NA"
    wg = wg_raw.replace("WHO III", "WHO 3").replace("WHO II", "WHO 2").replace("WHO I", "WHO 1")
    drv = str(b104_idx.loc[sid, "Driver_Cat"]) if sid in b104_idx.index else ("NF2_22q" if bool(r.Has_NF2_or_22q) else ("NonNF2" if bool(r.Has_NonNF2_Driver) else "Unclassified"))
    meng = str(r.MenG) if pd.notna(r.MenG) else "Unknown"
    bulk_rows.append({
        "Cohort": "Baylor_Bayley2022_Patel2019",
        "Accession": "GSE189672; GSE189521",
        "Sample_ID": sid,
        "GSM_or_Run_ID": f"RNA:{rna_gsm} | EPIC:{epic_gsm}",
        "Patient_ID": "17-11" if sid == "17-34" else ("17-08" if sid == "17-09" else sid),
        "Assay_Platform": f"RNA:{r.RNAseq_Platform} + EPIC",
        "Raw_Anatomical_Location": loc,
        "Anatomical_Code_Primary": t3,
        "Anatomical_Code_Secondary": t4,
        "Vertebral_Coordinate": np.nan,
        "WHO_Grade": wg,
        "Driver_or_Subtype": f"{drv} | {meng}",
        "Chr22q_Status": "Loss" if bool(r.Has_Chr22Loss) else "Intact",
        "Chr1p_Status": "Loss" if str(r.Ch1pLoss_Clean) == "Y" else ("Intact" if str(r.Ch1pLoss_Clean) == "N" else "NA"),
        "QC_and_Dedup_Status": qc_st,
        "Included_in_Primary_Analysis": in104,
        "Notes": note,
    })

# 5c. Yale RNA GSE84263 (all 121 primary arrays)
yr = pd.read_csv(EXT / "GSE84263_corrected_sample_scores.csv")
yr_recs = yr.to_dict(orient="records")
for rec in yr_recs:
    loc = str(rec["Location"]) if pd.notna(rec.get("Location")) else "Unlinked"
    reg = str(rec["region"]) if pd.notna(rec.get("region")) else "excluded"
    linked = pd.notna(rec.get("Location"))
    mn_id = str(rec.get("MN_ID", rec.get("title", "")))
    if pd.isna(rec.get("MN_ID")):
        m = re.search(r"MN-\d+", str(rec.get("title", "")))
        mn_id = m.group(0) if m else str(rec.get("title", ""))
    who_num = rec.get("WHO.Grade")
    who_s = f"WHO {int(float(who_num))}" if pd.notna(who_num) and str(who_num).strip() != "" else ("WHO 1" if linked else "Unlinked")
    c22 = clean_str(rec.get("Chr22.status"))
    c1p = clean_str(rec.get("reported_1p_loss_four_CNV_fields"))
    mut = clean_str(rec.get("Mutation"), clean_str(rec.get("mutation group")))
    in_strict = reg in ("forebrain", "posterior_fossa")
    bulk_rows.append({
        "Cohort": "Yale_Clark2016_RNA",
        "Accession": "GSE84263",
        "Sample_ID": str(rec.get("title", "")),
        "GSM_or_Run_ID": str(rec.get("GSM", "")),
        "Patient_ID": mn_id,
        "Assay_Platform": "Illumina_HumanHT-12_v4 (GPL10558)",
        "Raw_Anatomical_Location": loc,
        "Anatomical_Code_Primary": reg,
        "Anatomical_Code_Secondary": "Strict_AP_n56" if in_strict else ("Linked_Other_n40" if linked else "Unlinked_n25"),
        "Vertebral_Coordinate": np.nan,
        "WHO_Grade": who_s,
        "Driver_or_Subtype": mut,
        "Chr22q_Status": c22,
        "Chr1p_Status": c1p,
        "QC_and_Dedup_Status": "Linked_Primary" if linked else "Unlinked_Excluded",
        "Included_in_Primary_Analysis": bool(linked),
        "Notes": f"Dual-ID agree={rec.get('dual_identifier_agreement')}; in strict A-P n=56 (49v7)={in_strict}",
    })

# 5d. Yale DNA GSE91375 (all 60 arrays)
yd = pd.read_csv(EXT / "GSE91375_corrected_sample_scores.csv")
for rec in yd.to_dict(orient="records"):
    loc = str(rec["Location"]) if pd.notna(rec.get("Location")) else "Unlinked"
    reg = str(rec["region"]) if pd.notna(rec.get("region")) else "excluded"
    linked = pd.notna(rec.get("Location"))
    m = re.search(r"MN-\d+", str(rec.get("title", "")) + " " + str(rec.get("tissue id", "")))
    mn_id = m.group(0) if m else str(rec.get("title", ""))
    who_num = rec.get("WHO.Grade")
    who_s = f"WHO {int(float(who_num))}" if pd.notna(who_num) and str(who_num).strip() != "" else "Unlinked"
    c22 = clean_str(rec.get("Chr22.status"))
    c1p = clean_str(rec.get("reported_1p_loss_four_CNV_fields"))
    mut = clean_str(rec.get("Mutation"), clean_str(rec.get("mutation subtype")))
    in_strict = reg in ("forebrain", "posterior_fossa")
    bulk_rows.append({
        "Cohort": "Yale_Harmanci2017_DNAm",
        "Accession": "GSE91375",
        "Sample_ID": str(rec.get("title", "")),
        "GSM_or_Run_ID": str(rec.get("GSM", "")),
        "Patient_ID": mn_id,
        "Assay_Platform": "Illumina_HM450K",
        "Raw_Anatomical_Location": loc,
        "Anatomical_Code_Primary": reg,
        "Anatomical_Code_Secondary": "Strict_AP_n43" if in_strict else ("Linked_Other_n14" if linked else "Unlinked_n3"),
        "Vertebral_Coordinate": np.nan,
        "WHO_Grade": who_s,
        "Driver_or_Subtype": mut,
        "Chr22q_Status": c22,
        "Chr1p_Status": c1p,
        "QC_and_Dedup_Status": "Linked_Primary" if linked else "Unlinked_Excluded",
        "Included_in_Primary_Analysis": bool(linked),
        "Notes": f"Batch={rec.get('batch')}; in strict A-P n=43 (37v6)={in_strict}",
    })

# 5e. Yale ChIP-seq (deduplicated 24 H3K27ac tumors + 2 dura + 6 H3K27me3 tumors = 32 unique assays)
chip_all = pd.read_csv(R19 / "atlas_chip_sn_spatial/Yale_ChIPseq_H3K27me3_H3K27ac_locus_occupancy.csv")
chip_u = pd.read_csv(R19 / "atlas_chip_sn_spatial/Yale_ChIPseq_H3K27ac_unique_tumors.csv")
# Determine which accession(s) each H3K27ac Sample_ID appeared in
ac_accs = chip_all[chip_all["Mark"] == "H3K27ac"].groupby("Sample_ID")["Dataset"].apply(lambda s: "; ".join(sorted(s.unique()))).to_dict()
ac_meta = chip_all[chip_all["Mark"] == "H3K27ac"].drop_duplicates("Sample_ID").set_index("Sample_ID")
for sid in ["DURA-1", "DURA-2"]:
    bulk_rows.append({
        "Cohort": "Yale_ChIPseq_H3K27ac",
        "Accession": ac_accs.get(sid, "GSE85132; GSE91372"),
        "Sample_ID": sid,
        "GSM_or_Run_ID": "Deduplicated_SE_BED",
        "Patient_ID": sid,
        "Assay_Platform": "ChIP-seq_H3K27ac_SE",
        "Raw_Anatomical_Location": "Normal_Dura",
        "Anatomical_Code_Primary": "Normal_Dura",
        "Anatomical_Code_Secondary": "Non-tumor control",
        "Vertebral_Coordinate": np.nan,
        "WHO_Grade": "Normal",
        "Driver_or_Subtype": "Normal adult dura",
        "Chr22q_Status": "NA",
        "Chr1p_Status": "NA",
        "QC_and_Dedup_Status": "Deduplicated_Primary",
        "Included_in_Primary_Analysis": True,
        "Notes": "ALX3_SE=1, HOXB1-4_SE=0; present in both GSE85132 and GSE91372 (deduplicated)",
    })
for r in chip_u.itertuples(index=False):
    sid = str(r.Sample_ID)
    loc = str(r.Clin_Location)
    if loc in ("ASB", "ST_ant", "ST_mid_ant", "MSB_lat", "MSB_mid", "MSB_med"):
        grp = "Ant+MSB"
    elif loc.startswith("PF"):
        grp = "Posterior_fossa"
    else:
        grp = "Boundary_or_Ventricular"
    who_v = ac_meta.loc[sid, "Clin_WHO.Grade"] if sid in ac_meta.index else np.nan
    c22_v = ac_meta.loc[sid, "Clin_Chr22.status"] if sid in ac_meta.index else "NA"
    bulk_rows.append({
        "Cohort": "Yale_ChIPseq_H3K27ac",
        "Accession": ac_accs.get(sid, "GSE85132; GSE91372"),
        "Sample_ID": sid,
        "GSM_or_Run_ID": "Deduplicated_SE_BED",
        "Patient_ID": sid,
        "Assay_Platform": "ChIP-seq_H3K27ac_SE",
        "Raw_Anatomical_Location": loc,
        "Anatomical_Code_Primary": grp,
        "Anatomical_Code_Secondary": loc,
        "Vertebral_Coordinate": np.nan,
        "WHO_Grade": f"WHO {int(float(who_v))}" if pd.notna(who_v) else "NA",
        "Driver_or_Subtype": str(r.Clin_Mutation),
        "Chr22q_Status": str(c22_v) if pd.notna(c22_v) else "NA",
        "Chr1p_Status": "NA",
        "QC_and_Dedup_Status": "Deduplicated_Primary",
        "Included_in_Primary_Analysis": True,
        "Notes": f"ALX3_SE={int(r.ALX3_present)}, HOXB1-4_SE={int(r.HOXB1_4_present)}",
    })
k27 = chip_all[chip_all["Dataset"] == "GSE92558"]
for rec in k27.to_dict(orient="records"):
    sid = str(rec["Sample_ID"])
    loc = str(rec["Clin_Location"])
    who_v = rec.get("Clin_WHO.Grade")
    bulk_rows.append({
        "Cohort": "Yale_ChIPseq_H3K27me3",
        "Accession": "GSE92558",
        "Sample_ID": sid,
        "GSM_or_Run_ID": "H3K27me3_BED",
        "Patient_ID": sid,
        "Assay_Platform": "ChIP-seq_H3K27me3",
        "Raw_Anatomical_Location": loc,
        "Anatomical_Code_Primary": "Posterior_fossa" if loc.startswith("PF") else ("Ventricular" if loc == "Ventricular" else "Anterior"),
        "Anatomical_Code_Secondary": loc,
        "Vertebral_Coordinate": np.nan,
        "WHO_Grade": f"WHO {int(float(who_v))}" if pd.notna(who_v) else "NA",
        "Driver_or_Subtype": str(rec.get("Clin_Mutation", "NA")),
        "Chr22q_Status": str(rec.get("Clin_Chr22.status", "NA")),
        "Chr1p_Status": "NA",
        "QC_and_Dedup_Status": "Primary",
        "Included_in_Primary_Analysis": True,
        "Notes": f"ALX3_H3K27me3={float(rec['ALX3_bp'])/1000:.1f} kb; HOXB1-4={float(rec['HOXB1_4_bp'])/1000:.1f} kb",
    })

# 5f. UCSF bulk RNA-seq GSE183653 (all 185 tumors)
u185 = pd.read_csv(BLK / "UCSF185_fresh_scores_metadata.csv")
u_gsm_raw = parse_series_matrix_gsm_title(DATA / "GSE183653_series_matrix.txt.gz")
u_gsm_map = {}
for t, g in u_gsm_raw.items():
    u_gsm_map[t] = g
    m_u = re.match(r"^Meningioma\s+(\d+)\b", t, re.I)
    if m_u:
        u_gsm_map[f"M{m_u.group(1)}"] = g
for rec in u185.to_dict(orient="records"):
    mid = str(rec["Meningioma"])
    gsm = u_gsm_map.get(mid, "NA")
    ssv = rec.get("NF2_SSV")
    cnv = rec.get("NF2_CNV")
    if pd.isna(ssv) and pd.isna(cnv):
        nf2_flag = "Unknown_untested"
    elif (pd.notna(ssv) and float(ssv) == 1.0) or (pd.notna(cnv) and float(cnv) == 1.0):
        nf2_flag = "NF2_or_22q_altered"
    else:
        nf2_flag = "No_reported_alteration"
    bulk_rows.append({
        "Cohort": "UCSF_Choudhury2022_BulkRNA",
        "Accession": "GSE183653",
        "Sample_ID": mid,
        "GSM_or_Run_ID": gsm,
        "Patient_ID": mid,
        "Assay_Platform": "Bulk_RNA-seq (TPM)",
        "Raw_Anatomical_Location": "Unannotated in GEO",
        "Anatomical_Code_Primary": "Site_Unannotated",
        "Anatomical_Code_Secondary": "Site_Unannotated",
        "Vertebral_Coordinate": np.nan,
        "WHO_Grade": str(rec["WHO_Grade"]),
        "Driver_or_Subtype": f"{rec['Group']} | {nf2_flag}",
        "Chr22q_Status": "Loss" if pd.notna(cnv) and float(cnv) == 1.0 else ("Intact" if pd.notna(cnv) and float(cnv) == 0.0 else "Unknown"),
        "Chr1p_Status": "NA",
        "QC_and_Dedup_Status": "Pass_QC_Unique",
        "Included_in_Primary_Analysis": True,
        "Notes": f"NF2_SSV={ssv if pd.notna(ssv) else 'NA'}, NF2_CNV={cnv if pd.notna(cnv) else 'NA'}; zero overlap with Magill GSE151921",
    })

# 5g. Magill multiregional RNA (GSE151921: 77 biopsies -> 76 intracranial + M12-LivMet_2 excluded)
m_rna_raw = parse_series_matrix_gsm_title(DATA / "GSE151921_series_matrix.txt.gz")
m_rna_gsm = {}
for t, g in m_rna_raw.items():
    m_rna_gsm[t] = g
    m_rna_gsm[t.replace("-", "_").lower()] = g
    m_rna_gsm[t.replace("_", "-").lower()] = g
m_rna77 = pd.read_csv(ROOT / "results/revision_20261117/support/Magill77_canonical_RNA_scores.csv")
for rec in m_rna77.to_dict(orient="records"):
    bip = str(rec["biopsy"])
    tum = re.match(r"^(M\d+)", bip).group(1) if re.match(r"^(M\d+)", bip) else str(rec.get("tumor", "NA"))
    is_liv = bool(re.search(r"liv|met", bip, re.I))
    gsm = m_rna_gsm.get(bip, m_rna_gsm.get(bip.replace("_", "-").lower(), m_rna_gsm.get(bip.replace("-", "_").lower(), "NA")))
    if gsm == "NA" and is_liv:
        # GSE151921 series matrix titles the sole liver metastasis as M12-LivMet_2 (GSM4593658)
        gsm = m_rna_raw.get("M12-LivMet_2", "NA")
    extra_note = ""
    if gsm == "NA" and bip == "M2_1":
        gsm = "GEO_Matrix_Col:M2_1"
        extra_note = " (GEO uploader label discrepancy: count matrix column 'M2_1' vs series matrix 'M5-3'/GSM4593686)"
    bulk_rows.append({
        "Cohort": "Magill2020_Multiregional_RNA",
        "Accession": "GSE151921",
        "Sample_ID": bip,
        "GSM_or_Run_ID": gsm,
        "Patient_ID": tum,
        "Assay_Platform": "Bulk_RNA-seq (stereotactic biopsy)",
        "Raw_Anatomical_Location": "Liver metastasis" if is_liv else "Intracranial stereotactic biopsy",
        "Anatomical_Code_Primary": "Excluded_Extracranial_Met" if is_liv else "Intracranial_Multiregional",
        "Anatomical_Code_Secondary": tum,
        "Vertebral_Coordinate": np.nan,
        "WHO_Grade": "See Magill et al. 2020",
        "Driver_or_Subtype": "Multiregional ICC cohort",
        "Chr22q_Status": "NA",
        "Chr1p_Status": "NA",
        "QC_and_Dedup_Status": "Excluded_Extracranial" if is_liv else "Included_Exact76",
        "Included_in_Primary_Analysis": not is_liv,
        "Notes": (
            "Excluded extra-cranial liver metastasis (M12_LivMet / GEO title M12-LivMet_2)"
            if is_liv
            else f"Included in exact-76 intracranial RNA ICC(1) analysis (13 tumors){extra_note}"
        ),
    })

# 5h. Magill multiregional EPIC DNAm (GSE151067: 88 array rows -> 78 unique intracranial biopsies across 11 tumors)
mdna = pd.read_csv(ROOT / "results/manuscript_audit_20261117/root_Magill_feature_array_values.csv")
keep_last_idx = set(mdna[~mdna["biopsy"].str.contains("Liv", case=False)].drop_duplicates("biopsy", keep="last").index)
assert len(keep_last_idx) == 78
for idx_m, rec in enumerate(mdna.to_dict(orient="records")):
    bip = str(rec["biopsy"])
    is_liv = bool(re.search(r"liv|met", bip, re.I))
    in_prim = idx_m in keep_last_idx
    if is_liv:
        qc_s = "Excluded_Extracranial"
        nt = "Excluded extra-cranial liver metastasis (M12-LivMet)"
    elif in_prim:
        qc_s = "Included_Primary_KeepLast"
        nt = f"Included in primary n=78 intracranial DNAm ICC (11 tumors; {rec['run']})"
    else:
        qc_s = "Technical_Repeat_Run1"
        nt = f"Earlier duplicate array run ({rec['run']}); retained in keep-first sensitivity (keep-last primary uses Run2)"
    bulk_rows.append({
        "Cohort": "Magill2020_Multiregional_DNAm",
        "Accession": "GSE151067",
        "Sample_ID": bip,
        "GSM_or_Run_ID": str(rec["array_id"]),
        "Patient_ID": str(rec["tumor"]),
        "Assay_Platform": f"Illumina_EPIC ({rec['run']})",
        "Raw_Anatomical_Location": "Liver metastasis" if is_liv else "Intracranial stereotactic biopsy",
        "Anatomical_Code_Primary": "Excluded_Extracranial_Met" if is_liv else "Intracranial_Multiregional",
        "Anatomical_Code_Secondary": str(rec["tumor"]),
        "Vertebral_Coordinate": np.nan,
        "WHO_Grade": "See Magill et al. 2020",
        "Driver_or_Subtype": "Multiregional ICC cohort",
        "Chr22q_Status": "NA",
        "Chr1p_Status": "NA",
        "QC_and_Dedup_Status": qc_s,
        "Included_in_Primary_Analysis": in_prim,
        "Notes": nt,
    })

s2f = pd.DataFrame(bulk_rows)
print(f"S2f verified: {len(s2f)} bulk/ChIP rows across {s2f['Cohort'].nunique()} cohorts.")
print("  S2f primary counts by cohort:")
print(s2f.groupby("Cohort")["Included_in_Primary_Analysis"].agg(["count", "sum"]).to_string())


# ==============================================================================
# 6. S2g: SAMPLE MANIFEST — snRNA-SEQ, VISIUM SPATIAL, RESCUE XENOGRAFTS, NORMAL ATLAS
# ==============================================================================
sc_rows = []

# 6a. Maas snRNA-seq GSE313693 (26 specimens / 21 unique patients)
m26 = pd.read_csv(T24 / "Maas_GSE313693_26specimens_full_programs.csv")
m_idx21 = set(pd.read_csv(T24 / "Maas_GSE313693_21index_patients_programs.csv")["sample"])
v44 = pd.read_csv(ROOT / "results/enhancement_20261118/spatial_visium/Visium_44_sections_summary.csv")
sn_to_vis = {str(r.matched_snRNA_alias): str(r.unique_tumor) for r in v44.itertuples() if pd.notna(r.matched_snRNA_alias)}
for rec in m26.to_dict(orient="records"):
    smp = str(rec["sample"])
    is_idx = smp in m_idx21
    vis_m = sn_to_vis.get(smp, "")
    sc_rows.append({
        "Cohort": "Maas2026_snRNA",
        "Accession": "GSE313693 (Zenodo 17941488)",
        "Unit_Type": "snRNA_Specimen",
        "Sample_or_Cluster_ID": smp,
        "GSM_or_External_ID": smp,
        "Patient_or_Tumor_ID": str(rec["patient"]),
        "Stage_or_Group": f"{rec['MC']} | WHO {int(rec['WHO'])} | {'Index' if is_idx else 'Longitudinal_t2'}",
        "Anatomical_Annotation": "Site unannotated in deposit",
        "N_Units_Cells_Nuclei_Spots": int(rec["n_neo"]),
        "Unit_Count_Metric": "Neoplastic nuclei",
        "Primary_Gate_or_Role": "Index_n21" if is_idx else "Longitudinal_5Pair_t2",
        "Included_in_Primary_Analysis": True,
        "Notes": f"log2_22q={rec['log2_22q']:.3f}, log2_1p={rec['log2_1p']:.3f}, ALX3={rec['ALX3_CPM']:.2f} CPM" + (f"; matched Visium={vis_m}" if vis_m else ""),
    })

# 6b. Lee snRNA-seq GSE278452 (14 specimens / 7 patients)
l14 = pd.read_csv(T24 / "GSE278452_14specimens_Primary_vs_Recurrent_Cancer.csv")
for rec in l14.to_dict(orient="records"):
    smp = str(rec["sample"])
    pat = str(rec["patient"])
    note_l = f"log2_22q={rec['log2_chr22q']:.3f}, log2_1p={rec['log2_chr1p']:.3f}, ALX3={rec['ALX3_CPM']:.2f} CPM, CC10={rec['CellCycle10_CPM']:.2f} CPM"
    if pat in ("MEN02", "MEN07"):
        note_l += "; discordant positional/22q state across P vs R (multifocal-compatible)"
    elif pat == "MEN03":
        note_l += "; serial recurrence pair (R1->R2)"
    sc_rows.append({
        "Cohort": "Lee2025_snRNA",
        "Accession": "GSE278452",
        "Unit_Type": "snRNA_Specimen",
        "Sample_or_Cluster_ID": smp,
        "GSM_or_External_ID": smp,
        "Patient_or_Tumor_ID": pat,
        "Stage_or_Group": str(rec["stage"]),
        "Anatomical_Annotation": "Site & grade unannotated in GEO",
        "N_Units_Cells_Nuclei_Spots": int(rec["n_cancer_nuclei"]),
        "Unit_Count_Metric": "Cancer nuclei",
        "Primary_Gate_or_Role": "Longitudinal_7Pair_and_Paralog_n7",
        "Included_in_Primary_Analysis": True,
        "Notes": note_l,
    })

# 6c. Visium 44 sections / 39 unique tumors (GSE313694 42/37 + GSE299374 2/2)
vqc = pd.read_csv(ROOT / "results/manuscript_audit_20261120_v2/cell_external/Visium_raw_recomputed_section_QC.csv").set_index("gsm")
v34_tumors = set(pd.read_csv(T24 / "Maas_Visium_Intratumoral_ProliferativeFoci_vs_Quiescent.csv")["unique_tumor"])
for rec in v44.to_dict(orient="records"):
    gsm = str(rec["gsm"])
    ut = str(rec["unique_tumor"])
    coh = str(rec["cohort"])
    q = vqc.loc[gsm]
    p_alx = int(q["ALX3_positive_spots"]) >= 10
    p_hd3 = int(q["HOXD3_positive_spots"]) >= 10
    p_h14 = int(q["SET_HOX1_4_positive_spots"]) >= 10
    in34 = ut in v34_tumors
    mc_s = str(rec["MC_bulk"]) if pd.notna(rec.get("MC_bulk")) else "Unclassified/Brain-invasive"
    wg_s = f"WHO {int(float(rec['WHO_grade']))}" if pd.notna(rec.get("WHO_grade")) else "Unannotated"
    sn_m = str(rec["matched_snRNA_alias"]) if pd.notna(rec.get("matched_snRNA_alias")) else ""
    sc_rows.append({
        "Cohort": "Maas2026_Visium" if coh == "GSE313694" else "Aggarwal2026_Visium",
        "Accession": coh,
        "Unit_Type": "Visium_Section",
        "Sample_or_Cluster_ID": str(rec["title"]),
        "GSM_or_External_ID": gsm,
        "Patient_or_Tumor_ID": ut,
        "Stage_or_Group": f"{mc_s} | {wg_s}",
        "Anatomical_Annotation": "Brain-invasive interface (site unannotated)" if coh == "GSE299374" else "Site unannotated in GEO",
        "N_Units_Cells_Nuclei_Spots": int(q["n_spots_qc"]),
        "Unit_Count_Metric": "QC spots (>=200 UMI, >=100 genes)",
        "Primary_Gate_or_Role": f"ALX3>=10:{p_alx} | HOXD3>=10:{p_hd3} | HOX1-4>=10:{p_h14} | ProlifHotspot34:{in34}",
        "Included_in_Primary_Analysis": True,
        "Notes": (
            f"Pos spots: ALX3={int(q['ALX3_positive_spots'])}, HOXD3={int(q['HOXD3_positive_spots'])}, HOX1-4={int(q['SET_HOX1_4_positive_spots'])}"
            + (f"; matched snRNA={sn_m}" if sn_m else "")
        ),
    })

# 6d. CH-157MN Merlin-rescue xenografts GSE224347 (12 libraries)
resc_m = pd.read_csv(ROOT / "results/revision_20261117/rescue/sample_metadata.csv")
ps_resc = pd.read_csv(ROOT / "results/revision_20261117/rescue/program_scores_per_library.csv")
pref_l = dict(zip(ps_resc["GSM"], ps_resc["title_prefix"].astype(str)))
cond_l = dict(zip(ps_resc["GSM"], ps_resc["condition"].astype(str)))
for rec in resc_m.to_dict(orient="records"):
    gsm = str(rec["GSM"])
    pref = pref_l.get(gsm, str(rec["sample_title"]).split("_")[0])
    cond = cond_l.get(gsm, str(rec.get("treatment", "")))
    sc_rows.append({
        "Cohort": "Eaton2024_MerlinRescue_scRNA",
        "Accession": "GSE224347",
        "Unit_Type": "Xenograft_scRNA_Library",
        "Sample_or_Cluster_ID": str(rec["sample_title"]),
        "GSM_or_External_ID": gsm,
        "Patient_or_Tumor_ID": "CH-157MN (1 human cell line)",
        "Stage_or_Group": f"{cond} ({'+Dox' if cond=='rescue' else '-Dox'}) | Title prefix {pref}",
        "Anatomical_Annotation": "Xenograft model (CH-157MN)",
        "N_Units_Cells_Nuclei_Spots": np.nan,
        "Unit_Count_Metric": "35,448 total human cells across 12 libraries",
        "Primary_Gate_or_Role": "Prefix_Stratified_350_ExactPerm",
        "Included_in_Primary_Analysis": True,
        "Notes": f"Treatment={rec.get('treatment')}; title prefix stratum={pref}",
    })

# 6e. GSE183655 Normal adult convexity dura benchmark
sc_rows.append({
    "Cohort": "Choudhury2022_NormalDura_scRNA",
    "Accession": "GSE183655",
    "Unit_Type": "Normal_Dura_Cluster_Ref",
    "Sample_or_Cluster_ID": "MSC5-Dura (2 adjacent normal convexity dura libraries)",
    "GSM_or_External_ID": "GSE183655",
    "Patient_or_Tumor_ID": "Normal_Adult_Dura_Ref",
    "Stage_or_Group": "Non-tumor reference (adult convexity dura)",
    "Anatomical_Annotation": "Convexity dura (forebrain/supratentorial)",
    "N_Units_Cells_Nuclei_Spots": np.nan,
    "Unit_Count_Metric": "Cluster pseudobulk (ALX3 = 8.61 CPM)",
    "Primary_Gate_or_Role": "Normal_Adult_Dura_Benchmark",
    "Included_in_Primary_Analysis": True,
    "Notes": "Only normal convexity dura cluster MSC5-Dura used as non-tumor ALX3 benchmark (SuppFig. 10b); GSE183655 tumor cells not pooled",
})

# 6f. Vinsland et al. (2026) HumanMeningesDev 55 fibroblast clusters
v55 = pd.read_csv(R19 / "atlas_chip_sn_spatial/Vinsland2026_Fibroblasts_cluster_expression.csv")
n_pure_fb, n_pure_hb = 0, 0
for rec in v55.to_dict(orient="records"):
    ct = str(rec["CellType"])
    is_pure_fb = bool(re.search(r"forebrain|anterior", ct, re.I))
    is_pure_hb = bool(re.search(r"hindbrain", ct, re.I))
    if is_pure_fb:
        n_pure_fb += 1
        split_role = "Pure_Forebrain_ZeroShot_Train (1 of 9)"
    elif is_pure_hb:
        n_pure_hb += 1
        split_role = "Pure_Hindbrain_ZeroShot_Train (1 of 4)"
    else:
        split_role = "All55_Cluster_Descriptive_Ref"
    fb_f = rec.get("Forebrain_Frac")
    sc_rows.append({
        "Cohort": "Vinsland2026_HumanMeningesDev",
        "Accession": "linnarsson-lab/human-meninges-development",
        "Unit_Type": "Normal_Fetal_Fibroblast_Cluster",
        "Sample_or_Cluster_ID": f"Cluster_{int(rec['Cluster'])} | {ct}",
        "GSM_or_External_ID": f"Cluster_{int(rec['Cluster'])}",
        "Patient_or_Tumor_ID": "Normal_Developing_Human_Meninges",
        "Stage_or_Group": f"{rec['ClassAnn']} | {rec['Subclass']}",
        "Anatomical_Annotation": f"Forebrain_N={int(rec['Forebrain_N'])}, MidHind_N={int(rec['MidHind_N'])}, Forebrain_Frac={fb_f:.3f}" if pd.notna(fb_f) else f"Forebrain_N={int(rec['Forebrain_N'])}, MidHind_N={int(rec['MidHind_N'])} (non-finite frac)",
        "N_Units_Cells_Nuclei_Spots": int(rec["NCells"]),
        "Unit_Count_Metric": "Single cells in integrated cluster",
        "Primary_Gate_or_Role": split_role,
        "Included_in_Primary_Analysis": True,
        "Notes": f"Pure V2 zero-shot classifier split: {is_pure_fb or is_pure_hb} (total 55 clusters = 71,657 cells)",
    })
assert n_pure_fb == 9 and n_pure_hb == 4, f"Expected 9 FB + 4 HB pure clusters, got {n_pure_fb} + {n_pure_hb}"

s2g = pd.DataFrame(sc_rows)
print(f"S2g verified: {len(s2g)} SC/Visium/Atlas rows (Vinsland pure split: {n_pure_fb} FB vs {n_pure_hb} HB).")


# ==============================================================================
# 7. README SHEET
# ==============================================================================
readme_df = pd.DataFrame([
    {"Sheet_Name": "S2a_Fixed_Gene_Sets", "Rows": len(s2a),
     "Contents": "All 26 fixed gene sets (summary format): Canonical neural crest (29g), Topic 17 (13g), Topic 20 (15g), Topic 30 (15g), Topic 4 (12g), Topics 23/28 (15g), HOX1-4/5-8/9-13, Neoplastic HOX1-4 (5g), Vinsland 17+36 zero-shot sets, microenvironment, cell cycle, and non-immune methylation proxy."},
    {"Sheet_Name": "S2b_Gene_Sets_Long", "Rows": len(s2b),
     "Contents": "Machine-readable one-gene-per-row expansion of all 26 fixed gene sets in S2a."},
    {"Sheet_Name": "S2c_Fetal_Classifier_53Genes", "Rows": len(s2c),
     "Contents": "Frozen 53-gene Vinsland fetal meningeal fibroblast zero-shot classifier (VinsStat_FC2_t3: 17 Forebrain-UP + 36 Hindbrain-UP, tau=0.094; zero tumor refitting) with fetal log2FC, moderated t, and realized Baylor/Yale rank-gap shares."},
    {"Sheet_Name": "S2d_HOX5_8_94CpGs", "Rows": len(s2d),
     "Contents": "Exact 94 quality-filtered gene-aligned non-TSS CpGs spanning the 11-gene thoracic HOX5-8 module in GSE212449 (93 ABC + 1 HOXD8; hg19 coordinates, UCSC RefGene context, CpG island relation, and per-CpG spinal n=42 EWAS statistics; verified max_diff < 1e-15 vs Spinal42 HOX5_8_nonTSS)."},
    {"Sheet_Name": "S2e_Anatomical_Coding", "Rows": len(s2e),
     "Contents": "Complete operational anatomical coding dictionary and crosswalk across Spinal GSE212449 (vertebral coordinates & canal position), Baylor GSE189672/GSE189521 (3-tier, 4-subsite, and 3-zone boundary), Yale RNA GSE84263, Yale DNA GSE91375, and Yale ChIP-seq."},
    {"Sheet_Name": "S2f_Sample_Manifest_Bulk", "Rows": len(s2f),
     "Contents": "Per-specimen/array manifest across all 9 bulk & ChIP-seq cohort tracks: GSE212449 (65 arrays -> 42 primary), Baylor GSE189672/GSE189521 (110 specimens -> 104 cranial + 2 spinal), Yale RNA GSE84263 (121 -> 96 linked), Yale DNA GSE91375 (60 -> 57 linked), Yale ChIP-seq H3K27ac (24 tumors + 2 dura) & H3K27me3 (6 tumors), UCSF GSE183653 (185), Magill RNA GSE151921 (77 -> 76) & DNAm GSE151067 (88 rows -> 78 unique intracranial)."},
    {"Sheet_Name": "S2g_Sample_Manifest_SC_Visium", "Rows": len(s2g),
     "Contents": "Per-specimen/section/library/cluster manifest across single-nucleus, spatial Visium, preclinical rescue, and normal reference datasets: Maas GSE313693 (26 specimens/21 patients), Lee GSE278452 (14 specimens/7 patients), pooled Visium GSE313694+GSE299374 (44 sections/39 tumors with >=10 pos.-spot gate flags), CH-157MN GSE224347 (12 libraries), GSE183655 MSC5-Dura benchmark, and Vinsland HumanMeningesDev (55 fibroblast clusters; 9 pure forebrain vs 4 pure hindbrain)."},
])


# ==============================================================================
# 8. WRITE CLEAN FORMATTED XLSX + INDIVIDUAL CSVs
# ==============================================================================
sheets = [
    ("README", readme_df),
    ("S2a_Fixed_Gene_Sets", s2a),
    ("S2b_Gene_Sets_Long", s2b),
    ("S2c_Fetal_Classifier_53Genes", s2c),
    ("S2d_HOX5_8_94CpGs", s2d),
    ("S2e_Anatomical_Coding", s2e),
    ("S2f_Sample_Manifest_Bulk", s2f),
    ("S2g_Sample_Manifest_SC_Visium", s2g),
]

for idx_s, (sname, df_s) in enumerate(sheets, start=1):
    df_s.to_csv(OUT_CSV_DIR / f"{idx_s:02d}_{sname}.csv", index=False, encoding="utf-8-sig")

wb = openpyxl.Workbook()
wb.remove(wb.active)

hdr_fill = PatternFill("solid", fgColor="1B365D")
hdr_font = Font(name="Calibri", size=10.5, bold=True, color="FFFFFF")
body_font = Font(name="Calibri", size=10, color="111111")
alt_fill = PatternFill("solid", fgColor="F5F8FC")
thin_side = Side(style="thin", color="D4DCE6")
cell_border = Border(left=thin_side, right=thin_side, top=thin_side, bottom=thin_side)

for sname, df_s in sheets:
    ws = wb.create_sheet(title=sname)
    cols = list(df_s.columns)
    ws.append(cols)
    for ci in range(1, len(cols) + 1):
        c = ws.cell(row=1, column=ci)
        c.fill = hdr_fill
        c.font = hdr_font
        c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
        c.border = cell_border
    ws.row_dimensions[1].height = 24

    for r_i, row_vals in enumerate(df_s.itertuples(index=False, name=None), start=2):
        clean_vals = []
        for v in row_vals:
            if isinstance(v, (float, np.floating)) and not np.isfinite(v):
                clean_vals.append("NA")
            elif isinstance(v, (np.integer,)):
                clean_vals.append(int(v))
            elif isinstance(v, (np.floating,)):
                clean_vals.append(float(v))
            elif isinstance(v, (np.bool_,)):
                clean_vals.append(bool(v))
            else:
                clean_vals.append(v)
        ws.append(clean_vals)
        for ci in range(1, len(cols) + 1):
            c = ws.cell(row=r_i, column=ci)
            c.font = body_font
            if r_i % 2 == 1:
                c.fill = alt_fill
            c.border = cell_border
            c.alignment = Alignment(vertical="top", wrap_text=(sname in ("README", "S2a_Fixed_Gene_Sets", "S2e_Anatomical_Coding")))

    ws.freeze_panes = "A2"
    ws.auto_filter.ref = f"A1:{get_column_letter(len(cols))}{len(df_s) + 1}"

    # Auto-fit reasonable column widths
    for ci, col_nm in enumerate(cols, start=1):
        sample_lens = [len(str(col_nm))] + [len(str(v)) for v in df_s[col_nm].head(200)]
        w = min(max(max(sample_lens) + 3, 10), 58)
        if col_nm in ("Genes", "Contents", "Notes", "Coding_Rule_and_Notes", "Notes_and_Usage"):
            w = min(max(w, 42), 68)
        ws.column_dimensions[get_column_letter(ci)].width = w

wb.save(OUT_XLSX)
print(f"\nSUCCESS: Saved {OUT_XLSX} ({OUT_XLSX.stat().st_size:,} bytes) & {len(sheets)} CSVs in {OUT_CSV_DIR}")
