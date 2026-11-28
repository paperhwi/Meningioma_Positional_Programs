"""
Forensic Audit for Reviewer/PI Questions 2, 3, 4, 5, 6:
  Q2: Cohort-by-cohort breakdown into Patients, Unique Tumors, Specimens/Biopsies, Sections,
      and exact cross-dataset / multi-assay patient overlap within the same research groups
      (Baylor, Yale, Heidelberg/Maas, UCSF/Choudhury/Magill/Aggarwal/Eaton, Hamburg/Ricklefs, Seoul/Lee).
  Q3: Exact numerators, denominators, and missing counts for MenG C enrichment in Baylor
      anterior ALX3-attenuated (82.4% = 14/17, 1 missing of 18) vs retained (5.4% = 2/37, 3 missing of 40),
      including exact sample IDs of missing cases and full-denominator sensitivity.
  Q4: Exact clinical variable provenance across GSE189672, GSE189521, Bayley et al. (2022) Box deposit,
      and Patel et al. (2019, PNAS) — identifying which variables/samples originated in Patel 2019 vs Bayley 2022.
  Q5 & Q6: Scan all Supplementary_Tables_20261124.xlsx sheets, figure legends, and figure plotting scripts
      for GSE224347 / GSE313693 / GSE313694 / GSE84263 citations and any occurrences of
      'misclass*' or 'benign ... 1p' / 'benign WHO grade I'.
"""
from __future__ import annotations

import gzip
import json
import re
from pathlib import Path

import openpyxl
import pandas as pd

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
OUT = ROOT / "results/revision_20261124_review"
OUT.mkdir(parents=True, exist_ok=True)

# ----------------------------------------------------------------------
# Q3: Exact Baylor Anterior (n=58) MenG C Numerators, Denominators, Missing
# ----------------------------------------------------------------------
b104 = pd.read_csv(ROOT / "results/revision_20261121/Baylor104_Vinsland_ZeroShot_Predictions.csv")
b110 = pd.read_csv(ROOT / "results/revision_20261117/core/Baylor110_canonical_sample_scores.csv")
print("=== Q3: BAYLOR ANTERIOR n=58 MenG BREAKDOWN ===")
print("b104 cols:", list(b104.columns))
ant = b104[b104["Op_Site_3tier"] == "Anterior"].copy()
print(f"Total anterior unique patients: {len(ant)}")
print("Eroded_Combined counts:", ant["Eroded_Combined"].value_counts(dropna=False).to_dict())
if "MenG" in ant.columns:
    meng_col = "MenG"
else:
    meng_cols = [c for c in ant.columns if "meng" in c.lower() or "group" in c.lower() or "subtype" in c.lower()]
    print("Candidate MenG cols in b104:", meng_cols)
    meng_col = meng_cols[0] if meng_cols else None

# Also merge with b110 to inspect all clinical columns!
print("b110 cols:", [c for c in b110.columns if not c.startswith("Z_")][:45])
id_col_104 = "Sample_ID" if "Sample_ID" in b104.columns else b104.columns[0]
id_col_110 = "Sample_ID" if "Sample_ID" in b110.columns else b110.columns[0]
print("id_col_104:", id_col_104, "id_col_110:", id_col_110)

# Check Baylor58_Anterior_Erosion_BH7_v3.csv and Baylor58_patient_level_chr1p_dosage_table.csv
bh7 = pd.read_csv(ROOT / "results/revision_20261120_v3/Baylor58_Anterior_Erosion_BH7_v3.csv")
print("\nBaylor58_Anterior_Erosion_BH7_v3.csv:\n", bh7.to_string(index=False))

b58_pat = pd.read_csv(ROOT / "results/revision_20261123_chr1p/Baylor58_patient_level_chr1p_dosage_table.csv")
print("\nb58_pat cols:", list(b58_pat.columns))
for grp_val, grp_nm in [(1, "Attenuated (n=18)"), (0, "Retained (n=40)")]:
    # define attenuated (<10 CPM or beta > 0.45)
    pass

# Check exact MenG distribution in anterior n=58 from b110
ant_ids = set(ant[id_col_104].astype(str))
b_ant = b110[b110[id_col_110].astype(str).isin(ant_ids)].copy()
print(f"Matched anterior in b110: {len(b_ant)}")
for c in b_ant.columns:
    if any(k in c.lower() for k in ["meng", "patel", "methyl", "alx3", "site", "grade", "1p", "rec"]):
        if b_ant[c].dtype == object or b_ant[c].nunique() < 10:
            print(f"  col {c}: {b_ant[c].value_counts(dropna=False).to_dict()}")

# ----------------------------------------------------------------------
# Q4: Inspect GSE189672_series_matrix, GSE189521_Clinical_data.xlsx,
#     Bayley Box file, Baylor2022_articletext.txt, Patel2019_EPMC.json
# ----------------------------------------------------------------------
print("\n=== Q4: BAYLOR CLINICAL VARIABLE PROVENANCE (GSE189672 / GSE189521 / BAYLEY 2022 / PATEL 2019) ===")
gse_xl = ROOT / "data/GSE189521_Clinical_data.xlsx"
if gse_xl.exists():
    wb_gse = openpyxl.load_workbook(gse_xl, read_only=True)
    print("GSE189521_Clinical_data.xlsx sheets:", wb_gse.sheetnames)
    for sh in wb_gse.sheetnames:
        df_sh = pd.read_excel(gse_xl, sheet_name=sh)
        print(f"  Sheet {sh}: shape={df_sh.shape}, cols={list(df_sh.columns)}")
        print(df_sh.head(3).to_string())

for box_cand in sorted(ROOT.rglob("*Bayley*")):
    if box_cand.is_file() and box_cand.suffix.lower() in (".csv", ".xlsx", ".tsv", ".txt", ".json"):
        print("Found Bayley file:", box_cand.relative_to(ROOT), box_cand.stat().st_size)

for pat_cand in sorted(ROOT.rglob("*Patel*")):
    if pat_cand.is_file():
        print("Found Patel file:", pat_cand.relative_to(ROOT), pat_cand.stat().st_size)

with gzip.open(ROOT / "data/GSE189672_series_matrix.txt.gz", "rt", encoding="utf-8", errors="replace") as f:
    for ln in f:
        if ln.startswith("!Series_") or ln.startswith("!Sample_characteristics") or ln.startswith("!Sample_title"):
            print("GSE189672:", ln.strip()[:160])

# ----------------------------------------------------------------------
# Q2: Exact Multi-Assay Overlaps in Yale, Maas, Magill, UCSF, Baylor, Spinal, Lee
# ----------------------------------------------------------------------
print("\n=== Q2: EXACT MULTI-ASSAY PATIENT OVERLAPS ===")
# 1) Yale: GSE84263 (RNA, n=96), GSE91375 (450K DNAm, n=57), GSE91372/GSE85132 (H3K27ac SE, n=24+2 dura), GSE92558 (H3K27me3, n=6)
y_rna = pd.read_csv(ROOT / "results/revision_20261117/external_last_search/GSE84263_exact_GSM_site_driver_join.csv")
y_dna = pd.read_csv(ROOT / "results/revision_20261117/external_last_search/GSE91376_paper57_MN_clinical_join.csv")
print("Yale RNA shape:", y_rna.shape, "cols:", list(y_rna.columns)[:12])
print("Yale DNA shape:", y_dna.shape, "cols:", list(y_dna.columns)[:12])

# Find ChIP-seq tables in results/ or Supplementary_Tables_20261124.xlsx
wb_supp = openpyxl.load_workbook(ROOT / "Supplementary_Tables_20261124.xlsx", data_only=True)
print("\nSupplementary_Tables_20261124.xlsx sheetnames (51):", wb_supp.sheetnames)
for sh in ["TableS1_Cohorts", "TableS3a_Site_Crosswalk_Baylor", "TableS3b_Yale_RNA_Metadata", "TableS3c_Yale_DNAm_Metadata", "TableS7a_Yale_ChIPseq_Occupancy"]:
    if sh in wb_supp.sheetnames:
        df_s = pd.read_excel(ROOT / "Supplementary_Tables_20261124.xlsx", sheet_name=sh)
        print(f"\n--- {sh} (shape {df_s.shape}) ---")
        print("Cols:", list(df_s.columns))
        print(df_s.head(4).to_string())

# Check Maas overlap (GSE313693 snRNA vs GSE313694 Visium) via Maas2026_All_Sample_Information.xlsx
maas_xl = ROOT / "data/followup_2_3_20261116/Maas2026_All_Sample_Information.xlsx"
if maas_xl.exists():
    wb_m = openpyxl.load_workbook(maas_xl, read_only=True)
    print("\nMaas2026_All_Sample_Information.xlsx sheets:", wb_m.sheetnames)
    for sh in wb_m.sheetnames:
        df_m = pd.read_excel(maas_xl, sheet_name=sh)
        print(f"  Maas sheet {sh}: shape={df_m.shape}, cols={list(df_m.columns)}")
        print(df_m.head(5).to_string())

# Check UCSF overlap: GSE183653 (bulk RNA n=185) vs GSE183655 (scRNA) vs Magill GSE151067 & GSE151921
u_clin = ROOT / "data/Choudhury2022_MOESM19_UCSF_clinical_CNV.xlsx"
if u_clin.exists():
    wb_u = openpyxl.load_workbook(u_clin, read_only=True)
    print("\nChoudhury2022_MOESM19 sheets:", wb_u.sheetnames)
    for sh in wb_u.sheetnames:
        df_u = pd.read_excel(u_clin, sheet_name=sh)
        print(f"  UCSF sheet {sh}: shape={df_u.shape}, cols={list(df_u.columns)[:15]}")

mag_rna = pd.read_csv(ROOT / "results/revision_20261117/support/Magill77_canonical_RNA_scores.csv")
print("\nMagill RNA shape:", mag_rna.shape, "cols:", list(mag_rna.columns)[:10])

# Scan ALL sheets of Supplementary_Tables_20261124.xlsx for Q5/Q6 keywords!
print("\n=== Q5 & Q6 SCAN ACROSS ALL 51 SUPPLEMENTARY EXCEL SHEETS ===")
for sh in wb_supp.sheetnames:
    ws = wb_supp[sh]
    for r_i, row in enumerate(ws.iter_rows(values_only=True), start=1):
        for c_i, val in enumerate(row, start=1):
            if val is None:
                continue
            s = str(val)
            for kw in ["misclass", "benign 1p", "benign WHO", "GSE84263", "GSE224347", "GSE313693", "GSE313694", "Harmanci", "Harmancı", "Clark", "Eaton", "Maas", "Patel"]:
                if kw.lower() in s.lower():
                    print(f"  [{sh} R{r_i}C{c_i}] ({kw}): {s[:160]}")
