"""
Revision 2026-11-23 — Module 2 (clean):
External replication of chr1p-loss ALX3 attenuation vs position-independent chr1p genes in:
  1) Yale GSE84263 WHO grade I forebrain microarrays (n=49)
  2) Yale GSE91375 forebrain DNA methylation (n=37)
  3) Maas GSE313693 longitudinal snRNA-seq (n=5 pairs)
  4) Exact Baylor EPIC CpG counts
"""
from __future__ import annotations

import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf

sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
DOS = ROOT / "results/revision_20261121_dosage"
R21 = ROOT / "results/revision_20261121"
OUT = ROOT / "results/revision_20261123_chr1p"
OUT.mkdir(parents=True, exist_ok=True)

coords = pd.read_csv(DOS / "hg38_gene_coords.csv").drop_duplicates("Gene").set_index("Gene")
de_ap83 = pd.read_csv(ROOT / "results/manuscript_audit_20261120_v2/bulk/RNA_true_limma_AP83_trendFALSE.csv").set_index("Gene")

# ------------------------------------------------------------------------------
# 1. YALE GSE84263 WHO GRADE I FOREBRAIN MICROARRAYS (n=49)
# ------------------------------------------------------------------------------
print("=== 1. YALE GSE84263 FOREBRAIN MICROARRAYS: 1p-LOSS vs POSITION-INDEPENDENT chr1p ===")
with open(R21 / "_cache_yale_gse84263_full_gene_matrix.pkl", "rb") as f:
    raw_obj = pickle.load(f)
y_mat = next(x for x in raw_obj if isinstance(x, pd.DataFrame) and x.shape[0] > 5000)
y_flags = pd.read_csv(ROOT / "results/reaudit_20261118/external_rescue/corrected_metadata/GSE84263_corrected_sample_flags_full_source.csv")
y_scores = pd.read_csv(ROOT / "results/reaudit_20261118/external_rescue/corrected_metadata/GSE84263_corrected_sample_scores.csv")

print("y_flags region counts:", y_flags["region"].value_counts(dropna=False).to_dict())
print("y_flags onep_evidence_class counts:", y_flags["onep_evidence_class"].value_counts(dropna=False).to_dict())
print("y_flags reported_1p_loss_four_CNV_fields counts:", y_flags["reported_1p_loss_four_CNV_fields"].value_counts(dropna=False).to_dict())

# Match strict forebrain n=49
y_fb = y_flags[y_flags["region"].astype(str).str.lower() == "forebrain"].copy()
print(f"Yale strict Forebrain n={len(y_fb)}; onep_evidence_class:", y_fb["onep_evidence_class"].value_counts(dropna=False).to_dict())
print("Yale Forebrain reported_1p_loss_four_CNV_fields:", y_fb["reported_1p_loss_four_CNV_fields"].value_counts(dropna=False).to_dict())
print("Yale Forebrain Location:", y_fb["Location"].value_counts(dropna=False).to_dict())

# Align samples to y_mat
y_fb = y_fb[y_fb["GSM"].isin(y_mat.columns)].copy()
# Compare BOTH: (a) assayed 1p-loss vs assayed 1p-intact (exact CNV-assayed), and (b) reported_1p_loss == True vs False
for mode_name, loss_mask, int_mask in [
    ("Assayed_CNV_only", y_fb["onep_evidence_class"] == "reported_1p_loss", y_fb["onep_evidence_class"] == "CNV_available_no_1p_loss_reported"),
    ("All_Forebrain_reported_flag", y_fb["reported_1p_loss_four_CNV_fields"] == True, y_fb["reported_1p_loss_four_CNV_fields"] == False),
]:
    s_los = y_fb.loc[loss_mask, "GSM"].values
    s_int = y_fb.loc[int_mask, "GSM"].values
    print(f"\n[{mode_name}] 1p-loss n={len(s_los)}, 1p-intact n={len(s_int)}")
    if len(s_los) >= 3 and len(s_int) >= 10:
        yg = pd.DataFrame({"Gene": y_mat.index})
        yg["Chr"] = yg["Gene"].map(coords["Chr"])
        yg["Start"] = yg["Gene"].map(coords["Start"])
        yg["AP83_P"] = yg["Gene"].map(de_ap83["P.Value"])
        yg["is_chr1p"] = (yg["Chr"] == "1") & (yg["Start"] < 121700000)
        yg["is_chr1p_nonpos"] = yg["is_chr1p"] & (~yg["Gene"].isin(["ALX3", "UBL4B", "SLC6A17"])) & ((yg["AP83_P"].isna()) | (yg["AP83_P"] >= 0.05))
        yg["is_chr1q"] = (yg["Chr"] == "1") & (yg["Start"] >= 125000000)
        yg = yg.set_index("Gene")
        int_mean = y_mat.loc[yg.index, s_int].mean(axis=1)
        yg["intact_mean"] = int_mean
        yg["d_loss_vs_intact"] = y_mat.loc[yg.index, s_los].mean(axis=1) - int_mean

        # Dynamic expressed genes (> 5.0 or > 4.6 intact mean on log2 microarray)
        alx_int = float(yg.loc["ALX3", "intact_mean"])
        for thresh in [4.6, 5.0]:
            bg = yg[yg["is_chr1p_nonpos"] & (yg["intact_mean"] > thresh)]
            bg_m = bg[bg["intact_mean"].between(alx_int - 0.75, alx_int + 0.75)]
            v_alx = float(yg.loc["ALX3", "d_loss_vs_intact"])
            v_ubl = float(yg.loc["UBL4B", "d_loss_vs_intact"]) if "UBL4B" in yg.index else np.nan
            v_slc = float(yg.loc["SLC6A17", "d_loss_vs_intact"]) if "SLC6A17" in yg.index else np.nan
            print(f"  thresh>{thresh}: chr1p_nonpos (n={len(bg)}) med={bg['d_loss_vs_intact'].median():+.4f} IQR=[{bg['d_loss_vs_intact'].quantile(0.25):+.4f},{bg['d_loss_vs_intact'].quantile(0.75):+.4f}] | "
                  f"ALX3={v_alx:+.4f} (pct={100*(bg['d_loss_vs_intact']<=v_alx).mean():.1f}%, matched n={len(bg_m)} med={bg_m['d_loss_vs_intact'].median():+.4f} pct={100*(bg_m['d_loss_vs_intact']<=v_alx).mean():.1f}%) | "
                  f"UBL4B={v_ubl:+.4f}, SLC6A17={v_slc:+.4f}")
        bg46 = yg[yg["is_chr1p_nonpos"] & (yg["intact_mean"] > 4.6)]
        bg50 = yg[yg["is_chr1p_nonpos"] & (yg["intact_mean"] > 5.0)]
        ref_bg46 = y_mat.loc[bg46.index, s_int].median(axis=1)
        pat_bg46 = y_mat.loc[bg46.index, s_los].sub(ref_bg46, axis=0).median(axis=0)
        ref_bg50 = y_mat.loc[bg50.index, s_int].median(axis=1)
        pat_bg50 = y_mat.loc[bg50.index, s_los].sub(ref_bg50, axis=0).median(axis=0)
        pat_alx = y_mat.loc["ALX3", s_los] - float(y_mat.loc["ALX3", s_int].median())
        pat_ex46 = pat_alx - pat_bg46
        pat_ex50 = pat_alx - pat_bg50
        mw_alx = stats.mannwhitneyu(y_mat.loc["ALX3", s_los], y_mat.loc["ALX3", s_int]).pvalue
        w_p46 = stats.wilcoxon(pat_ex46).pvalue if len(pat_ex46) >= 4 else np.nan
        w_p50 = stats.wilcoxon(pat_ex50).pvalue if len(pat_ex50) >= 4 else np.nan
        print(f"  Yale ALX3 MW (loss vs intact) P={mw_alx:.4g}")
        print(f"  per-patient excess >4.6 (584g, n={len(s_los)}): bg med={pat_bg46.median():+.4f}, ALX3 med={pat_alx.median():+.4f}, excess med={pat_ex46.median():+.4f} (mean={pat_ex46.mean():+.4f}, {(pat_ex46<0).sum()}/{len(pat_ex46)} <0, W P={w_p46:.4g})")
        print(f"  per-patient excess >5.0 (496g, n={len(s_los)}): bg med={pat_bg50.median():+.4f}, ALX3 med={pat_alx.median():+.4f}, excess med={pat_ex50.median():+.4f} (mean={pat_ex50.mean():+.4f}, {(pat_ex50<0).sum()}/{len(pat_ex50)} <0, W P={w_p50:.4g})")
        if mode_name == "Assayed_CNV_only":
            bg46.to_csv(OUT / "Yale_GSE84263_chr1p_dosage_comparison.csv")
            pd.DataFrame({
                "GSM": s_los,
                "Sample_ID": y_fb.set_index("GSM").loc[s_los, "Sample ID"].values,
                "Location": y_fb.set_index("GSM").loc[s_los, "Location"].values,
                "chr1p_bg_shift_gt46_584g": pat_bg46.values,
                "ALX3_shift": pat_alx.values,
                "ALX3_excess_gt46_584g": pat_ex46.values,
                "chr1p_bg_shift_gt50_496g": pat_bg50.values,
                "ALX3_excess_gt50_496g": pat_ex50.values,
                "chr1p_bg_shift": pat_bg46.values,
                "ALX3_excess": pat_ex46.values,
            }).to_csv(OUT / "Yale_GSE84263_1ploss_paired_excess.csv", index=False)

# ------------------------------------------------------------------------------
# 2. YALE GSE91375 FOREBRAIN 450K METHYLATION (n=37)
# ------------------------------------------------------------------------------
print("\n=== 2. YALE GSE91375 FOREBRAIN METHYLATION (n=37): 1p-LOSS & WHO GRADE II ===")
y91_f = pd.read_csv(ROOT / "results/reaudit_20261118/external_rescue/corrected_metadata/GSE91375_corrected_sample_flags_full_source.csv")
y91_s = pd.read_csv(ROOT / "results/reaudit_20261118/external_rescue/corrected_metadata/GSE91375_corrected_sample_scores.csv")
y91 = y91_s.merge(y91_f[["GSM", "onep_evidence_class", "WHO.Grade"]], on="GSM", how="left", suffixes=("", "_f"))
y91_fb = y91[y91["region"].astype(str).str.lower() == "forebrain"].copy()
print(f"Yale GSE91375 Forebrain n={len(y91_fb)}")
print("  onep_evidence_class:", y91_fb["onep_evidence_class"].value_counts(dropna=False).to_dict())
print("  reported_1p_loss_four_CNV_fields:", y91_fb["reported_1p_loss_four_CNV_fields"].value_counts(dropna=False).to_dict())
# Check hypermethylated (>0.45) by 1p status
alx_col = next(c for c in y91_fb.columns if "alx3" in c.lower() and "tss" not in c.lower())
print(f"  Using ALX3 meth col: {alx_col}")
y91_fb["hyper045"] = y91_fb[alx_col] > 0.45
y91_fb["is_g2"] = y91_fb["WHO.Grade"].astype(str).str.contains("II|2", na=False).astype(int)
y91_fb["loss1p"] = y91_fb["reported_1p_loss_four_CNV_fields"].fillna(False).astype(int)
print("  Hyper (>0.45) x loss1p:\n", pd.crosstab(y91_fb["hyper045"], y91_fb["loss1p"]))
y91_strict = y91_fb[y91_fb["Location"] != "ST_post"].copy()
print(f"  Strict anterior (excl ST_post) n={len(y91_strict)}; loss1p={y91_strict['loss1p'].sum()}, grade II={y91_strict['is_g2'].sum()}")
m_y91 = smf.ols(f"{alx_col} ~ is_g2 + loss1p", data=y91_strict).fit(cov_type="HC3", use_t=True)
print(f"  Yale strict ant (n={len(y91_strict)}) {alx_col} ~ Grade2 + loss1p: Grade2 beta={m_y91.params['is_g2']:+.4f} (P={m_y91.pvalues['is_g2']:.4g}), loss1p beta={m_y91.params['loss1p']:+.4f} (P={m_y91.pvalues['loss1p']:.4g})")

# ------------------------------------------------------------------------------
# 3. MAAS LONGITUDINAL SUMMARY
# ------------------------------------------------------------------------------
print("\n=== 3. MAAS GSE313693 LONGITUDINAL 5 PAIRS ===")
m5 = pd.read_csv(DOS / "Maas5_longitudinal_paired_chr1p_and_ALX3.csv")
print(m5[["patient", "MC1", "MC2", "t1_chr1p_vs_cohNonNeo", "t2_chr1p_vs_cohNonNeo",
          "t2_vs_t1_umiLog2_chr1p", "t2_vs_t1_geneMed_chr1p",
          "ALX3_CPM1", "ALX3_CPM2", "ALX3_log2FC_cpm1", "ALX3_pct_in_chr1p"]].to_string(index=False))

# ------------------------------------------------------------------------------
# 4. BAYLOR EXACT EPIC CpG COUNTS
# ------------------------------------------------------------------------------
print("\n=== 4. BAYLOR EXACT EPIC CpG COUNTS ===")
ann = pd.read_csv(ROOT / "results/manuscript_audit_20261120_v2/bulk/full_Baylor_EWAS/AllCranial83_all782798_CpGs.csv.gz",
                  usecols=["Probe_ID", "chr", "pos", "UCSC_RefGene_Name", "Relation_to_Island"])
is_alx = ann["UCSC_RefGene_Name"].fillna("").str.contains(r"(?:^|;)ALX3(?:$|;)")
is_1p = (ann["chr"] == "chr1") & (ann["pos"] < 121500000) & (~is_alx)
is_1p_isl = is_1p & (ann["Relation_to_Island"] == "Island")
is_1p13 = (ann["chr"] == "chr1") & (ann["pos"].between(107600000, 111600000)) & (~is_alx)
is_1p13_isl = is_1p13 & (ann["Relation_to_Island"] == "Island")
print(f"  ALX3 clean EPIC CpGs = {int(is_alx.sum())}")
print(f"  chr1p all excl ALX3  = {int(is_1p.sum())}")
print(f"  chr1p Island excl    = {int(is_1p_isl.sum())}")
print(f"  chr1p13.3 excl       = {int(is_1p13.sum())}")
print(f"  chr1p13.3 Island     = {int(is_1p13_isl.sum())}")
