"""
Exact pairwise & multi-way patient/sample overlap calculation across ALL cohorts (Item 2)
and exact column-level comparison of Patel et al. (2019) vs Bayley et al. (2022) / GSE189521 / GSE189672 (Item 4).
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import openpyxl
import pandas as pd

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
OUT = ROOT / "results/revision_20261124_review"

# 1. Item 4: Check Patel2019_SD1.xlsx + Patel2019_PMC.html + GSE189521_Clinical_data.xlsx + Sample_Data_Bayley_et_al_public.csv
print("=== ITEM 4: PATEL 2019 vs BAYLEY 2022 EXACT PROVENANCE ===")
gse_df = pd.read_excel(ROOT / "data/GSE189521_Clinical_data.xlsx", header=2)
print("GSE189521_Clinical_data.xlsx exact columns (32):", list(gse_df.columns))

box_df = pd.read_csv(ROOT / "results/manuscript_audit_20261120_v2/root/clinical_endpoint_sources/Sample_Data_Bayley_et_al_public.csv")
print("Sample_Data_Bayley_et_al_public.csv exact columns (40):", list(box_df.columns))

patel_sd1 = ROOT / "results/manuscript_audit_20261120_v2/root/clinical_endpoint_sources/Patel2019_SD1.xlsx"
if patel_sd1.exists():
    try:
        wb_p = openpyxl.load_workbook(patel_sd1, read_only=True)
        print("Patel2019_SD1.xlsx sheets:", wb_p.sheetnames)
    except Exception as e:
        print("Patel2019_SD1.xlsx read note:", e, patel_sd1.read_bytes()[:200])

patel_html = (ROOT / "results/manuscript_audit_20261120_v2/root/clinical_endpoint_sources/Patel2019_PMC.html").read_text(encoding="utf-8", errors="replace")
gse_mentions = sorted(set(re.findall(r"GSE\d+", patel_html)))
print("GSE accessions mentioned in Patel 2019 PMC HTML:", gse_mentions)

# Check how Bayley R script (Analysis _script_Bayley_et_al.R) references Patel 2019 or RNA_type!
bayley_r = (ROOT / "results/manuscript_audit_20261120_v2/clinical_source/Analysis _script_Bayley_et_al.R").read_text(encoding="utf-8", errors="replace")
for m in re.finditer(r"(Patel|RNA_type|ProbRNA|PLS|MenG|Sample_Data|101|DCC)", bayley_r, flags=re.I):
    s = bayley_r[max(0, m.start() - 60) : min(len(bayley_r), m.end() + 120)].replace("\n", " ")
    print("  [Bayley R script]:", s)
    if m.start() > 15000:
        break

# 2. Item 2: Exact Multi-Assay Patient Overlaps
print("\n=== ITEM 2: EXACT MULTI-ASSAY PATIENT OVERLAPS BY RESEARCH GROUP ===")

# (A) Yale Group (Clark 2016 + Harmanci 2017)
y_rna_all = pd.read_csv(ROOT / "results/revision_20261117/external_last_search/GSE84263_exact_GSM_site_driver_join.csv")
y_rna_96 = pd.read_csv(ROOT / "results/revision_20261121/Yale96_Vinsland_ZeroShot_Predictions.csv")
y_dna_57 = pd.read_csv(ROOT / "results/revision_20261117/external_last_search/GSE91376_paper57_MN_clinical_join.csv")
t_chip = pd.read_excel(ROOT / "Supplementary_Tables_20261124.xlsx", sheet_name="TableS7b_ChIPseq_H3K27ac_me3")

mn_rna_96 = set(y_rna_96["Sample ID"].dropna().astype(str))
mn_rna_121 = set(y_rna_all["Sample ID"].dropna().astype(str))
mn_dna_57 = set(y_dna_57["Sample ID"].dropna().astype(str))
mn_k27me3_6 = set(t_chip[(t_chip["Dataset"] == "GSE92558") & (t_chip["Tissue_Type"] == "Meningioma")]["Sample_ID"].astype(str))
mn_k27ac_91372 = set(t_chip[(t_chip["Dataset"] == "GSE91372") & (t_chip["Tissue_Type"] == "Meningioma")]["Sample_ID"].astype(str))
mn_k27ac_85132 = set(t_chip[(t_chip["Dataset"] == "GSE85132") & (t_chip["Tissue_Type"] == "Meningioma")]["Sample_ID"].astype(str))
mn_k27ac_u24 = mn_k27ac_91372 | mn_k27ac_85132
all_yale_used = mn_rna_96 | mn_dna_57 | mn_k27ac_u24 | mn_k27me3_6

print(f"Yale unique MN IDs:")
print(f"  GSE84263 total GSMs = {len(y_rna_all)} (unique Sample IDs = {len(mn_rna_121)}); analyzed WHO grade I linked = {len(y_rna_96)} (unique MN IDs = {len(mn_rna_96)})")
print(f"  GSE91375 450K DNAm linked = {len(y_dna_57)} (unique MN IDs = {len(mn_dna_57)})")
print(f"  H3K27ac SE: GSE91372 = {len(mn_k27ac_91372)} tumors (+2 dura), GSE85132 = {len(mn_k27ac_85132)} tumors (+2 same dura), overlap = {len(mn_k27ac_91372 & mn_k27ac_85132)}, union unique tumors = {len(mn_k27ac_u24)}")
print(f"  H3K27me3 GSE92558 = {len(mn_k27me3_6)} tumors")
print(f"  Overlap GSE84263(96 WHO I) & GSE91375(57 DNAm) = {len(mn_rna_96 & mn_dna_57)}: {sorted(mn_rna_96 & mn_dna_57)}")
print(f"  Overlap GSE84263(all 121) & GSE91375(57 DNAm) = {len(mn_rna_121 & mn_dna_57)}")
print(f"  Overlap H3K27ac(24) & GSE84263(96) = {len(mn_k27ac_u24 & mn_rna_96)} (vs all 121: {len(mn_k27ac_u24 & mn_rna_121)})")
print(f"  Overlap H3K27ac(24) & GSE91375(57) = {len(mn_k27ac_u24 & mn_dna_57)}")
print(f"  Overlap H3K27me3(6) & H3K27ac(24) = {len(mn_k27me3_6 & mn_k27ac_u24)}: {sorted(mn_k27me3_6 & mn_k27ac_u24)}")
print(f"  Overlap H3K27me3(6) & GSE91375(57) = {len(mn_k27me3_6 & mn_dna_57)} | & GSE84263(96) = {len(mn_k27me3_6 & mn_rna_96)}")
print(f"  Total unique Yale meningioma patients across analyzed cohorts (96 RNA + 57 DNAm + 24 H3K27ac + 6 H3K27me3) = {len(all_yale_used)}")

# (B) Heidelberg / Maas et al. (2026): GSE313693 (snRNA-seq) & GSE313694 (Visium)
maas_info = pd.read_excel(ROOT / "data/followup_2_3_20261116/Maas2026_All_Sample_Information.xlsx")
vis44 = pd.read_csv(ROOT / "results/enhancement_20261118/spatial_visium/Visium_44_sections_summary.csv")
m_matched4 = pd.read_csv(ROOT / "results/enhancement_20261118/spatial_visium/Maas2026_matched_snRNA_Visium_4tumors.csv")
print("\nMaas 2026 overlap:")
both_sn_vis = maas_info[maas_info["snRNA-seq"].notna() & maas_info["Visium (Method)"].notna()]
print(f"  Maas specimens with BOTH snRNA-seq and Visium ({len(both_sn_vis)}):\n", both_sn_vis.to_string(index=False))
print("  Maas2026_matched_snRNA_Visium_4tumors.csv:\n", m_matched4.to_string(index=False))
print("  Visium 44 sections summary cols:", list(vis44.columns))
v_maas = vis44[vis44["Cohort"].astype(str).str.contains("313694|Maas", case=False)] if "Cohort" in vis44.columns else vis44
print(vis44.to_string(index=False))

# (C) UCSF / Raleigh Lab: Magill (GSE151067 & GSE151921), Choudhury (GSE183653 & GSE183655), Eaton (GSE224347), Aggarwal (GSE299374)
mag_rna = pd.read_csv(ROOT / "results/revision_20261117/support/Magill77_canonical_RNA_scores.csv")
print("\nMagill RNA biopsies (77 total incl. 1 liver met):", len(mag_rna))
mag_rna["tumor"] = mag_rna["biopsy"].astype(str).map(lambda s: s.split("-")[0])
print("Magill RNA tumors (13):", sorted(mag_rna["tumor"].unique()), mag_rna["tumor"].value_counts().sort_index().to_dict())
for f_m in sorted((ROOT / "results").rglob("*Magill*")) + sorted((ROOT / "results").rglob("*151067*")):
    if f_m.is_file() and f_m.suffix == ".csv" and ("meth" in f_m.name.lower() or "151067" in f_m.name.lower() or "icc" in f_m.name.lower()):
        print("  Magill file:", f_m.relative_to(ROOT))

# Check Choudhury GSE183653 vs GSE183655 vs Magill overlap in Choudhury2022_MOESM4_Tables_S1_S14.xlsx!
ch_m4 = ROOT / "data/Choudhury2022_MOESM4_Tables_S1_S14.xlsx"
if ch_m4.exists():
    wb_c4 = openpyxl.load_workbook(ch_m4, read_only=True)
    print("\nChoudhury2022_MOESM4 sheets:", wb_c4.sheetnames)
    for sh in wb_c4.sheetnames[:4]:
        df_c = pd.read_excel(ch_m4, sheet_name=sh, nrows=6)
        print(f"  {sh}: cols={list(df_c.columns)[:12]}")
