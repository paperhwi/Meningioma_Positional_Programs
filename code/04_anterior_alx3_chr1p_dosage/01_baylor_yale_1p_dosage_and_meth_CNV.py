"""
Deep Reviewer Audit Response — Item 2 (Baylor & Yale 1p13.3 Dosage vs Beyond-Dosage ALX3 Attenuation & CNV-Adjusted Methylation):
  2a) Within chr1p-loss anterior meningiomas (n=16 vs n=42 intact; and NF2/22q n=16 vs 14; and 1p-loss hypo n=9 vs hyper n=7):
      - Compare ALX3 drop (Delta log2(CPM+1), CPM fold-change, Z-drop) against ALL expressed position-independent chr1p genes
        (both all chr1p non-positional genes, baseline-expression-matched chr1p genes, and chr1p13.3 local neighbors).
      - Per-patient paired excess drop: (ALX3 shift from 1p-intact median) minus (patient's chr1p non-positional median shift).
      - Same test for UBL4B and SLC6A17 local controls!
      - Variance decomposition (R^2 / semi-partial R^2) of anterior ALX3 RNA: chr1p CNV dosage vs ALX3 methylation / grade / cell cycle.
  2b) Does ALX3 methylation elevation persist after adjusting for continuous copy number (CNV_1p, focal CNV_ALX3_1p13, binary Loss1p),
      global methylation, and non-immune purity across all anterior (n=58), NF2/22q anterior (n=30), 1p-intact anterior (n=42),
      1p-loss anterior (n=16), and sub-contexts (TSS, non-TSS/Body, Island, Shore, Shelf, OpenSea)?
  2c) External check in Yale GSE91375 forebrain DNA methylation (n=37) with Chr1p loss metadata if available.
  Also exports hg38_gene_coords.csv from Vinsland2026_loom for exact coordinate sharing with R script 02.
"""
from __future__ import annotations
import json
from pathlib import Path
import h5py
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
import statsmodels.api as sm

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
OUT = ROOT / "results/revision_20261121_dosage"
OUT.mkdir(parents=True, exist_ok=True)

# 1. Export exact hg38 gene coordinates from Vinsland2026 loom
def dec(arr):
    return [x.decode("utf-8", errors="ignore") if isinstance(x, (bytes, np.bytes_)) else str(x) for x in arr]

with h5py.File(ROOT / "data/revision_20261119/Vinsland2026_loom/HumanMeningesDev_All_cells.agg.loom", "r") as f:
    genes_v = dec(f["row_attrs"]["Gene"][:])
    chrs_v = dec(f["row_attrs"]["Chromosome"][:])
    starts_v = f["row_attrs"]["Start"][:]
    ends_v = f["row_attrs"]["End"][:] if "End" in f["row_attrs"] else starts_v

coords_df = pd.DataFrame({
    "Gene": genes_v,
    "Chr": [str(c).replace("chr", "") for c in chrs_v],
    "Start": np.asarray(starts_v, dtype=np.int64),
    "End": np.asarray(ends_v, dtype=np.int64),
}).drop_duplicates(subset=["Gene"], keep="first")
coords_df.to_csv(OUT / "hg38_gene_coords.csv", index=False)
print(f"Exported hg38_gene_coords.csv: {len(coords_df)} genes")
for g in ["ALX3", "UBL4B", "SLC6A17", "CSF1", "AHCYL1", "STRIP1", "GPR61", "GNAI3", "GNAT2", "AMPD2", "EPS8L3", "GSTM1"]:
    sub = coords_df[coords_df["Gene"] == g]
    if len(sub):
        r = sub.iloc[0]
        print(f"  Coord {g}: chr{r.Chr}:{r.Start:,}-{r.End:,}")

# 2. Load Baylor anterior (n=58) + full 15,826 log2(CPM+1) + raw CPM + full CNV/purity + probe contexts + AP83 DE
ant = pd.read_csv(ROOT / "results/revision_20261120/Baylor58_Anterior_Patient_Table.csv")
meta_r = pd.read_csv(ROOT / "results/manuscript_audit_20261120_v2/bulk/metadata_for_R.csv")
ctx = pd.read_csv(ROOT / "results/revision_20261117/methylation/baylor_raw_IDAT_probe_context_sample_scores.csv")
de_ap83 = pd.read_csv(ROOT / "results/manuscript_audit_20261120_v2/bulk/RNA_true_limma_AP83_trendFALSE.csv")

# Merge additional covariates cleanly
ant = ant.merge(
    meta_r[["Sample", "Age_num", "Sex_M", "Platform_Illumina", "TotalChrDeletions",
            "CNV_1q", "CNV_6q", "CNV_10q", "CNV_14q", "CNV_22q", "Global_Median_Beta", "Global_Mean_Beta"]],
    on="Sample", how="left"
).merge(
    ctx[["Sample", "ALX3_Body_operational_Beta", "ALX3_TSS200_Beta", "ALX3_TSS1500_Beta",
         "ALX3_Island_Beta", "ALX3_Shore_Beta", "ALX3_Shelf_Beta", "ALX3_OpenSea_Beta"]],
    on="Sample", how="left"
)
ant["Age"] = ant["Age_num"]
ant["is_MenGC"] = (ant["MenG"] == "MenG C").astype(float)
ant.loc[ant["MenG"] == "Unknown", "is_MenGC"] = np.nan
ant["Plat_Nov"] = ant["Platform_Illumina"].astype(int)

# Load 15,826 log2(CPM+1) matrix
logcpm = pd.read_csv(ROOT / "results/manuscript_audit_20261120_v2/bulk/RNA15826_logCPM.csv.gz", index_col=0)
assert all(s in logcpm.columns for s in ant["Sample"]), "Missing anterior samples in RNA15826"
log_ant = logcpm[ant["Sample"].values].copy()
cpm_ant = np.power(2.0, log_ant) - 1.0  # exact CPM = 2^log2(CPM+1) - 1

# Map 15,826 expressed genes to hg38 coordinates
coord_map = coords_df.set_index("Gene")
gene_info = pd.DataFrame({"Gene": log_ant.index})
gene_info["Chr"] = gene_info["Gene"].map(coord_map["Chr"])
gene_info["Start"] = gene_info["Gene"].map(coord_map["Start"])
gene_info["End"] = gene_info["Gene"].map(coord_map["End"])
de_map = de_ap83.set_index("Gene")
gene_info["AP83_logFC"] = gene_info["Gene"].map(de_map["logFC"])
gene_info["AP83_P"] = gene_info["Gene"].map(de_map["P.Value"])
gene_info["AP83_FDR"] = gene_info["Gene"].map(de_map["adj.P.Val"])

# chr1p in hg38: centromere starts ~121.7 Mb (chr1p11.1 ends ~121.7 Mb; 1q starts ~125.1 Mb)
# chr1p13.3 in hg38: ~107.0 Mb to 111.0 Mb (ALX3 is at ~110.06 Mb; UBL4B ~110.04 Mb; SLC6A17 ~110.15 Mb)
gene_info["is_chr1p"] = (gene_info["Chr"] == "1") & (gene_info["Start"] < 121700000)
gene_info["is_chr1p13"] = (gene_info["Chr"] == "1") & (gene_info["Start"] >= 106700000) & (gene_info["Start"] <= 115600000)
gene_info["is_chr1p13_3"] = (gene_info["Chr"] == "1") & (gene_info["Start"] >= 107000000) & (gene_info["Start"] <= 111000000)
gene_info["is_chr1q"] = (gene_info["Chr"] == "1") & (gene_info["Start"] >= 125000000)
gene_info["is_chr1p_nonpos"] = gene_info["is_chr1p"] & (~gene_info["Gene"].isin(["ALX3", "UBL4B", "SLC6A17"])) & (gene_info["AP83_P"] >= 0.05)

print(f"\nGene counts in 15,826 expressed universe:")
print(f"  Mapped to hg38: {gene_info['Chr'].notna().sum()} / {len(gene_info)}")
print(f"  All chr1p: {gene_info['is_chr1p'].sum()}")
print(f"  Position-independent chr1p (AP83 P>=0.05, excl ALX3/UBL4B/SLC6A17): {gene_info['is_chr1p_nonpos'].sum()}")
print(f"  chr1p13 (106.7-115.6 Mb): {gene_info['is_chr1p13'].sum()}; chr1p13.3 (107-111 Mb): {gene_info['is_chr1p13_3'].sum()}")
print(f"  chr1q (>=125 Mb): {gene_info['is_chr1q'].sum()}")

# ==============================================================================
# PART 2A: 1p-loss drop of ALX3 vs ALL chr1p position-independent genes!
# ==============================================================================
s_intact = ant.loc[ant["Loss1p"] == 0, "Sample"].values
s_loss = ant.loc[ant["Loss1p"] == 1, "Sample"].values
s_loss_hypo = ant.loc[(ant["Loss1p"] == 1) & (ant["HyperMeth_045"] == 0), "Sample"].values
s_loss_hyper = ant.loc[(ant["Loss1p"] == 1) & (ant["HyperMeth_045"] == 1), "Sample"].values
s_intact_hyper = ant.loc[(ant["Loss1p"] == 0) & (ant["HyperMeth_045"] == 1), "Sample"].values
s_intact_hypo = ant.loc[(ant["Loss1p"] == 0) & (ant["HyperMeth_045"] == 0), "Sample"].values

s_nf2_intact = ant.loc[(ant["NF2_22q"] == 1) & (ant["Loss1p"] == 0), "Sample"].values
s_nf2_loss = ant.loc[(ant["NF2_22q"] == 1) & (ant["Loss1p"] == 1), "Sample"].values

print(f"\nAnterior groups: intact={len(s_intact)} (hypo={len(s_intact_hypo)}, hyper={len(s_intact_hyper)}), "
      f"1p-loss={len(s_loss)} (hypo={len(s_loss_hypo)}, hyper={len(s_loss_hyper)}); "
      f"NF2/22q intact={len(s_nf2_intact)}, loss={len(s_nf2_loss)}")

chr1p_genes = gene_info[gene_info["is_chr1p"]].copy().set_index("Gene")
L_int = log_ant.loc[chr1p_genes.index, s_intact]
L_los = log_ant.loc[chr1p_genes.index, s_loss]
L_los_hypo = log_ant.loc[chr1p_genes.index, s_loss_hypo]
L_los_hyper = log_ant.loc[chr1p_genes.index, s_loss_hyper]
L_int_hypo = log_ant.loc[chr1p_genes.index, s_intact_hypo]
L_int_hyper = log_ant.loc[chr1p_genes.index, s_intact_hyper]
L_nf2_int = log_ant.loc[chr1p_genes.index, s_nf2_intact]
L_nf2_los = log_ant.loc[chr1p_genes.index, s_nf2_loss]

C_int = cpm_ant.loc[chr1p_genes.index, s_intact]
C_los = cpm_ant.loc[chr1p_genes.index, s_loss]
C_los_hypo = cpm_ant.loc[chr1p_genes.index, s_loss_hypo]
C_los_hyper = cpm_ant.loc[chr1p_genes.index, s_loss_hyper]
C_int_hypo = cpm_ant.loc[chr1p_genes.index, s_intact_hypo]

chr1p_genes["mean_log_intact"] = L_int.mean(axis=1)
chr1p_genes["med_log_intact"] = L_int.median(axis=1)
chr1p_genes["med_cpm_intact"] = C_int.median(axis=1)
chr1p_genes["med_cpm_loss"] = C_los.median(axis=1)
chr1p_genes["cpm_ratio_loss_vs_intact"] = C_los.median(axis=1) / C_int.median(axis=1)
chr1p_genes["dlog_mean_loss_vs_intact"] = L_los.mean(axis=1) - L_int.mean(axis=1)
chr1p_genes["dlog_med_loss_vs_intact"] = L_los.median(axis=1) - L_int.median(axis=1)
chr1p_genes["dlog_mean_nf2_loss_vs_intact"] = L_nf2_los.mean(axis=1) - L_nf2_int.mean(axis=1)
chr1p_genes["dlog_mean_losshypo_vs_inthypo"] = L_los_hypo.mean(axis=1) - L_int_hypo.mean(axis=1)
chr1p_genes["dlog_mean_losshyper_vs_inthypo"] = L_los_hyper.mean(axis=1) - L_int_hypo.mean(axis=1)
chr1p_genes["dlog_mean_inthyper_vs_inthypo"] = L_int_hyper.mean(axis=1) - L_int_hypo.mean(axis=1)
chr1p_genes["cpm_ratio_losshypo_vs_inthypo"] = C_los_hypo.median(axis=1) / C_int_hypo.median(axis=1)
chr1p_genes["cpm_ratio_losshyper_vs_inthypo"] = C_los_hyper.median(axis=1) / C_int_hypo.median(axis=1)

# Also compute continuous slope of each chr1p gene on CNV_1p across anterior n=58
cnv1p_vec = ant.set_index("Sample").loc[log_ant.columns, "CNV_1p"].values
cnv_sd = cnv1p_vec.std(ddof=1)
slopes_1p = []
r_1p = []
for g in chr1p_genes.index:
    y = log_ant.loc[g].values
    sl, _, rv, _, _ = stats.linregress(cnv1p_vec, y)
    slopes_1p.append(sl)
    r_1p.append(rv)
chr1p_genes["slope_per_CNV1p"] = slopes_1p
chr1p_genes["r_with_CNV1p"] = r_1p

chr1p_genes.to_csv(OUT / "Baylor58_all_chr1p_genes_dosage_comparison.csv")

nonpos = chr1p_genes[chr1p_genes["is_chr1p_nonpos"]]
# Baseline-expression matched chr1p non-positional genes (within +/- 0.75 log2(CPM+1) of ALX3 intact mean!)
alx3_base = chr1p_genes.loc["ALX3", "mean_log_intact"]
nonpos_matched = nonpos[(nonpos["mean_log_intact"] >= alx3_base - 0.75) & (nonpos["mean_log_intact"] <= alx3_base + 0.75)]
p13_3 = chr1p_genes[chr1p_genes["is_chr1p13_3"]].sort_values("dlog_mean_loss_vs_intact")

print("\n=== 2A. GENE-LEVEL chr1p DROP: ALX3 vs ALL POSITION-INDEPENDENT chr1p GENES ===")
for col_name, desc in [
    ("dlog_mean_loss_vs_intact", "All 1p-loss (16) vs 1p-intact (42) mean Δlog2(CPM+1)"),
    ("dlog_med_loss_vs_intact", "All 1p-loss (16) vs 1p-intact (42) median Δlog2(CPM+1)"),
    ("dlog_mean_nf2_loss_vs_intact", "NF2/22q 1p-loss (16) vs 1p-intact (14) mean Δlog2(CPM+1)"),
    ("dlog_mean_losshypo_vs_inthypo", "1p-loss HypoMeth (9) vs 1p-intact HypoMeth (38)"),
    ("dlog_mean_losshyper_vs_inthypo", "1p-loss HyperMeth (7) vs 1p-intact HypoMeth (38)"),
    ("dlog_mean_inthyper_vs_inthypo", "1p-intact HyperMeth (4) vs 1p-intact HypoMeth (38)"),
    ("cpm_ratio_loss_vs_intact", "CPM median ratio (1p-loss / 1p-intact)"),
    ("cpm_ratio_losshypo_vs_inthypo", "CPM median ratio (1p-loss Hypo / intact Hypo)"),
    ("cpm_ratio_losshyper_vs_inthypo", "CPM median ratio (1p-loss Hyper / intact Hypo)"),
]:
    bg_all = nonpos[col_name].dropna()
    bg_m = nonpos_matched[col_name].dropna()
    v_alx3 = chr1p_genes.loc["ALX3", col_name]
    v_ubl = chr1p_genes.loc["UBL4B", col_name]
    v_slc = chr1p_genes.loc["SLC6A17", col_name]
    pct_all = 100.0 * (bg_all <= v_alx3).mean()
    pct_m = 100.0 * (bg_m <= v_alx3).mean()
    pct_ubl = 100.0 * (bg_all <= v_ubl).mean()
    pct_slc = 100.0 * (bg_all <= v_slc).mean()
    print(f"\n[{desc}]")
    print(f"  chr1p non-pos (n={len(bg_all)}): med={bg_all.median():.4f}, mean={bg_all.mean():.4f}, IQR=[{bg_all.quantile(0.25):.4f}, {bg_all.quantile(0.75):.4f}], P05={bg_all.quantile(0.05):.4f}")
    print(f"  chr1p expr-matched (n={len(bg_m)}, base {alx3_base-0.75:.2f}-{alx3_base+0.75:.2f}): med={bg_m.median():.4f}, IQR=[{bg_m.quantile(0.25):.4f}, {bg_m.quantile(0.75):.4f}], P05={bg_m.quantile(0.05):.4f}")
    print(f"  ALX3    = {v_alx3:.4f} (pct_all={pct_all:.1f}%, pct_matched={pct_m:.1f}%)")
    print(f"  UBL4B   = {v_ubl:.4f} (pct_all={pct_ubl:.1f}%)")
    print(f"  SLC6A17 = {v_slc:.4f} (pct_all={pct_slc:.1f}%)")

print("\n--- chr1p13.3 local neighborhood (107-111 Mb, n=%d genes) ---" % len(p13_3))
print(p13_3[["Start", "mean_log_intact", "dlog_mean_loss_vs_intact", "dlog_mean_losshypo_vs_inthypo", "dlog_mean_losshyper_vs_inthypo", "cpm_ratio_loss_vs_intact", "AP83_FDR"]].head(20).to_string())

# ==============================================================================
# PART 2A-2: PER-PATIENT PAIRED EXCESS DROP (gene_shift_i - chr1p_nonpos_median_shift_i)
# ==============================================================================
# Anchor each gene to its median in 1p-intact hypomethylated tumors (n=38 clean reference!)
ref_med_chr1p = log_ant.loc[nonpos.index, s_intact_hypo].median(axis=1)
ref_med_chr1p_m = log_ant.loc[nonpos_matched.index, s_intact_hypo].median(axis=1)

# Per-patient chr1p background shift (median & mean across all position-independent chr1p genes)
patient_chr1p_med_shift = log_ant.loc[nonpos.index].sub(ref_med_chr1p, axis=0).median(axis=0)
patient_chr1p_mean_shift = log_ant.loc[nonpos.index].sub(ref_med_chr1p, axis=0).mean(axis=0)
patient_chr1p_matched_med_shift = log_ant.loc[nonpos_matched.index].sub(ref_med_chr1p_m, axis=0).median(axis=0)

# Also chr1q neutral background shift for sanity check!
chr1q_genes = gene_info[gene_info["is_chr1q"]]["Gene"].values
ref_med_chr1q = log_ant.loc[chr1q_genes, s_intact_hypo].median(axis=1)
patient_chr1q_med_shift = log_ant.loc[chr1q_genes].sub(ref_med_chr1q, axis=0).median(axis=0)

ant["chr1p_bg_shift_med"] = ant["Sample"].map(patient_chr1p_med_shift)
ant["chr1p_bg_shift_mean"] = ant["Sample"].map(patient_chr1p_mean_shift)
ant["chr1p_matched_bg_shift_med"] = ant["Sample"].map(patient_chr1p_matched_med_shift)
ant["chr1q_bg_shift_med"] = ant["Sample"].map(patient_chr1q_med_shift)

for g in ["ALX3", "UBL4B", "SLC6A17"]:
    ref_g = float(log_ant.loc[g, s_intact_hypo].median())
    ant[f"{g}_shift"] = ant["Sample"].map(log_ant.loc[g]) - ref_g
    ant[f"{g}_excess_over_chr1p"] = ant[f"{g}_shift"] - ant["chr1p_bg_shift_med"]
    ant[f"{g}_excess_over_chr1p_matched"] = ant[f"{g}_shift"] - ant["chr1p_matched_bg_shift_med"]

print("\n=== 2A-2. PER-PATIENT PAIRED EXCESS DROP OVER chr1p NON-POSITIONAL BACKGROUND ===")
paired_rows = []
strata = [
    ("All_1p_loss (n=16)", ant["Loss1p"] == 1),
    ("1p_loss_HypoMeth (n=9)", (ant["Loss1p"] == 1) & (ant["HyperMeth_045"] == 0)),
    ("1p_loss_HyperMeth (n=7)", (ant["Loss1p"] == 1) & (ant["HyperMeth_045"] == 1)),
    ("1p_intact_HyperMeth (n=4)", (ant["Loss1p"] == 0) & (ant["HyperMeth_045"] == 1)),
    ("1p_intact_HypoMeth (n=38)", (ant["Loss1p"] == 0) & (ant["HyperMeth_045"] == 0)),
    ("MenG_C (n=16)", ant["MenG"] == "MenG C"),
    ("MenG_B (n=10)", ant["MenG"] == "MenG B"),
    ("MenG_A (n=28)", ant["MenG"] == "MenG A"),
]
for sname, mask in strata:
    sub = ant[mask]
    bg_med = sub["chr1p_bg_shift_med"].median()
    bg_mean = sub["chr1p_bg_shift_med"].mean()
    q_med = sub["chr1q_bg_shift_med"].median()
    print(f"\n[{sname}] chr1p_bg med={bg_med:+.3f} (mean={bg_mean:+.3f}), chr1q_bg med={q_med:+.3f}")
    for g in ["ALX3", "UBL4B", "SLC6A17"]:
        sh = sub[f"{g}_shift"].values
        ex = sub[f"{g}_excess_over_chr1p"].values
        ex_m = sub[f"{g}_excess_over_chr1p_matched"].values
        w_p = stats.wilcoxon(ex).pvalue if len(ex) >= 4 else np.nan
        t_st, t_p = stats.ttest_1samp(ex, 0.0)
        w_pm = stats.wilcoxon(ex_m).pvalue if len(ex_m) >= 4 else np.nan
        pct_exceed = 100.0 * (ex < 0).mean()
        # Fraction of total gene drop explained by chr1p background
        frac_dosage = (bg_mean / sh.mean()) if abs(sh.mean()) > 0.05 else np.nan
        print(f"  {g:8s}: shift med={np.median(sh):+.3f} (mean={np.mean(sh):+.3f}) | "
              f"excess_vs_chr1p med={np.median(ex):+.3f} (mean={np.mean(ex):+.3f}, W P={w_p:.4g}, t P={t_p:.4g}, {pct_exceed:.0f}% <0) | "
              f"excess_matched med={np.median(ex_m):+.3f} (W P={w_pm:.4g}) | bg/total={frac_dosage:.1%}")
        paired_rows.append({
            "Stratum": sname, "n": len(sub), "Gene": g,
            "chr1p_bg_shift_med": bg_med, "chr1p_bg_shift_mean": bg_mean,
            "Gene_shift_med": float(np.median(sh)), "Gene_shift_mean": float(np.mean(sh)),
            "Excess_over_chr1p_med": float(np.median(ex)), "Excess_over_chr1p_mean": float(np.mean(ex)),
            "Excess_Wilcoxon_P": float(w_p) if np.isfinite(w_p) else np.nan,
            "Excess_ttest_P": float(t_p),
            "Excess_matched_med": float(np.median(ex_m)),
            "Excess_matched_Wilcoxon_P": float(w_pm) if np.isfinite(w_pm) else np.nan,
            "Frac_below_chr1p_bg": float((ex < 0).mean()),
        })
pd.DataFrame(paired_rows).to_csv(OUT / "Baylor58_paired_excess_over_chr1p_background.csv", index=False)

# Also directly compare ALX3 excess drop in 1p-loss HyperMeth (n=7) vs 1p-loss HypoMeth (n=9)
ex_loss_hyper = ant.loc[(ant["Loss1p"] == 1) & (ant["HyperMeth_045"] == 1), "ALX3_excess_over_chr1p"]
ex_loss_hypo = ant.loc[(ant["Loss1p"] == 1) & (ant["HyperMeth_045"] == 0), "ALX3_excess_over_chr1p"]
mw_hh = stats.mannwhitneyu(ex_loss_hyper, ex_loss_hypo, alternative="two-sided")
print(f"\nDirect check within 1p-loss: ALX3 excess drop in HyperMeth(7) [med={ex_loss_hyper.median():+.3f}, mean={ex_loss_hyper.mean():+.3f}] "
      f"vs HypoMeth(9) [med={ex_loss_hypo.median():+.3f}, mean={ex_loss_hypo.mean():+.3f}]: MW P={mw_hh.pvalue:.4g}")

# ==============================================================================
# PART 2A-3: VARIANCE DECOMPOSITION OF ANTERIOR ALX3 RNA (CNV dosage vs Methylation vs Aggressive state)
# ==============================================================================
print("\n=== 2A-3. VARIANCE DECOMPOSITION OF ANTERIOR ALX3 RNA (n=58) ===")
vd_models = [
    ("M1_Loss1p_only", "RNA_ALX3 ~ Loss1p"),
    ("M2_CNV1p_focal", "RNA_ALX3 ~ Loss1p + CNV_1p + CNV_ALX3_1p13"),
    ("M3_chr1p_bg_only", "RNA_ALX3 ~ chr1p_bg_shift_med"),
    ("M4_All_dosage_CNV_and_bg", "RNA_ALX3 ~ Loss1p + CNV_1p + CNV_ALX3_1p13 + chr1p_bg_shift_med"),
    ("M5_ALX3_Beta_only", "RNA_ALX3 ~ ALX3_All_Beta"),
    ("M6_Dosage_plus_ALX3_Beta", "RNA_ALX3 ~ Loss1p + CNV_1p + CNV_ALX3_1p13 + chr1p_bg_shift_med + ALX3_All_Beta"),
    ("M7_Dosage_plus_Beta_plus_Clin", "RNA_ALX3 ~ Loss1p + CNV_1p + CNV_ALX3_1p13 + chr1p_bg_shift_med + ALX3_All_Beta + Grade_High + CellCycle_Z + Meth_NonImmune_Purity + Age + Sex_M"),
    ("M8_CNV_plus_Beta_NF2_30", "RNA_ALX3 ~ Loss1p + CNV_1p + CNV_ALX3_1p13 + chr1p_bg_shift_med + ALX3_All_Beta"),
]
vd_rows = []
for mname, form in vd_models:
    d_use = ant[ant["NF2_22q"] == 1].copy() if "NF2_30" in mname else ant.copy()
    m = smf.ols(form, data=d_use).fit(cov_type="HC3", use_t=True)
    # Also ordinary F-test comparison where applicable
    print(f"\n[{mname}] n={int(m.nobs)}, R2={m.rsquared:.4f}, adjR2={m.rsquared_adj:.4f}")
    for term in m.params.index:
        if term == "Intercept": continue
        ci = m.conf_int().loc[term]
        print(f"  {term:24s}: beta={m.params[term]:+.4f} (SE={m.bse[term]:.4f}, t={m.tvalues[term]:+.2f}, P={m.pvalues[term]:.4g}, CI=[{ci[0]:+.4f}, {ci[1]:+.4f}])")
    vd_rows.append({"Model": mname, "n": int(m.nobs), "R2": float(m.rsquared), "adjR2": float(m.rsquared_adj),
                    "ALX3_Beta_coef": float(m.params.get("ALX3_All_Beta", np.nan)),
                    "ALX3_Beta_P_HC3t": float(m.pvalues.get("ALX3_All_Beta", np.nan))})

# Nested F-test: adding ALX3_All_Beta on top of full dosage (Loss1p + CNV_1p + CNV_ALX3_1p13 + chr1p_bg_shift_med)
m_dos_ols = smf.ols("RNA_ALX3 ~ Loss1p + CNV_1p + CNV_ALX3_1p13 + chr1p_bg_shift_med", data=ant).fit()
m_dos_beta_ols = smf.ols("RNA_ALX3 ~ Loss1p + CNV_1p + CNV_ALX3_1p13 + chr1p_bg_shift_med + ALX3_All_Beta", data=ant).fit()
f_add_beta = m_dos_beta_ols.compare_f_test(m_dos_ols)
print(f"\nNested F-test adding ALX3_All_Beta on top of FULL chr1p dosage (Loss1p+CNV_1p+CNV_ALX3_1p13+chr1p_bg): "
      f"Delta R2 = +{m_dos_beta_ols.rsquared - m_dos_ols.rsquared:.4f} ({m_dos_ols.rsquared:.4f} -> {m_dos_beta_ols.rsquared:.4f}), "
      f"F={f_add_beta[0]:.2f}, P={f_add_beta[1]:.4g}")

# Compare same variance decomposition for UBL4B and SLC6A17!
for ctrl_g in ["RNA_UBL4B", "RNA_SLC6A17"]:
    m_d = smf.ols(f"{ctrl_g} ~ Loss1p + CNV_1p + CNV_ALX3_1p13 + chr1p_bg_shift_med", data=ant).fit()
    m_db = smf.ols(f"{ctrl_g} ~ Loss1p + CNV_1p + CNV_ALX3_1p13 + chr1p_bg_shift_med + ALX3_All_Beta", data=ant).fit(cov_type="HC3", use_t=True)
    m_db_ols = smf.ols(f"{ctrl_g} ~ Loss1p + CNV_1p + CNV_ALX3_1p13 + chr1p_bg_shift_med + ALX3_All_Beta", data=ant).fit()
    f_c = m_db_ols.compare_f_test(m_d)
    print(f"Control {ctrl_g}: dosage R2={m_d.rsquared:.4f} -> +ALX3_Beta R2={m_db_ols.rsquared:.4f} "
          f"(Delta R2=+{m_db_ols.rsquared - m_d.rsquared:.4f}, F P={f_c[1]:.4g}, HC3-t Beta={m_db.params['ALX3_All_Beta']:+.3f}, P={m_db.pvalues['ALX3_All_Beta']:.4g})")

# ==============================================================================
# PART 2B: DOES ALX3 METHYLATION ELEVATION PERSIST AFTER ADJUSTING FOR COPY NUMBER?
# ==============================================================================
print("\n=== 2B. CNV-ADJUSTED ALX3 METHYLATION ELEVATION MODELS (HC3 use_t=True) ===")
meth_rows = []
meth_specs = [
    # All anterior n=58
    ("Ant58_Grade_adj_Loss1p_CNV1p_CNVALX3", ant, "ALX3_All_Beta ~ Grade_High + Loss1p + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta + Age + Sex_M", "Grade_High"),
    ("Ant58_MenGC_adj_Loss1p_CNV1p_CNVALX3", ant.dropna(subset=["is_MenGC"]), "ALX3_All_Beta ~ is_MenGC + Loss1p + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta + Age + Sex_M", "is_MenGC"),
    ("Ant58_CellCycle_adj_Loss1p_CNV1p_CNVALX3", ant, "ALX3_All_Beta ~ CellCycle_Z + Loss1p + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta + Age + Sex_M", "CellCycle_Z"),
    ("Ant58_MIB1_adj_Loss1p_CNV1p_CNVALX3", ant.dropna(subset=["MIB_num"]), "ALX3_All_Beta ~ MIB_num + Loss1p + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta + Age + Sex_M", "MIB_num"),
    ("Ant58_Grade_and_MenGC_adj_CNV", ant.dropna(subset=["is_MenGC"]), "ALX3_All_Beta ~ Grade_High + is_MenGC + Loss1p + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta + Age + Sex_M", "Grade_High"),
    # Anterior NF2/22q n=30
    ("AntNF2_30_Grade_adj_CNV_only", ant[ant["NF2_22q"] == 1], "ALX3_All_Beta ~ Grade_High + Loss1p + CNV_1p + CNV_ALX3_1p13", "Grade_High"),
    ("AntNF2_30_Grade_adj_CNV_Pur_Glob_AgeSex", ant[ant["NF2_22q"] == 1], "ALX3_All_Beta ~ Grade_High + Loss1p + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta + Age + Sex_M", "Grade_High"),
    ("AntNF2_30_MenGC_adj_CNV_Pur_Glob", ant[(ant["NF2_22q"] == 1) & (ant["is_MenGC"].notna())], "ALX3_All_Beta ~ is_MenGC + Loss1p + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta", "is_MenGC"),
    ("AntNF2_30_CellCycle_adj_CNV_Pur_Glob", ant[ant["NF2_22q"] == 1], "ALX3_All_Beta ~ CellCycle_Z + Loss1p + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta", "CellCycle_Z"),
    # Strictly 1p-intact anterior (n=42) — zero 1p loss!
    ("Intact42_Grade_adj_CNV_Pur_Glob", ant[ant["Loss1p"] == 0], "ALX3_All_Beta ~ Grade_High + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta + Age + Sex_M", "Grade_High"),
    ("Intact42_CellCycle_adj_CNV_Pur_Glob", ant[ant["Loss1p"] == 0], "ALX3_All_Beta ~ CellCycle_Z + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta + Age + Sex_M", "CellCycle_Z"),
    ("Intact42_MenGC_adj_CNV_Pur_Glob", ant[(ant["Loss1p"] == 0) & (ant["is_MenGC"].notna())], "ALX3_All_Beta ~ is_MenGC + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta", "is_MenGC"),
    # Strictly 1p-loss anterior (n=16)
    ("Loss16_Grade_adj_CNV_Pur_Glob", ant[ant["Loss1p"] == 1], "ALX3_All_Beta ~ Grade_High + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta", "Grade_High"),
    ("Loss16_CellCycle_adj_CNV_Pur_Glob", ant[ant["Loss1p"] == 1], "ALX3_All_Beta ~ CellCycle_Z + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta", "CellCycle_Z"),
    # Sub-contexts: TSS, non-TSS/Body, Island, Shore
    ("Ant58_ALX3_TSS_Grade_adj_CNV", ant, "ALX3_TSS_Beta ~ Grade_High + Loss1p + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta + Age + Sex_M", "Grade_High"),
    ("Ant58_ALX3_nonTSS_Grade_adj_CNV", ant, "ALX3_Body_operational_Beta ~ Grade_High + Loss1p + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta + Age + Sex_M", "Grade_High"),
    ("Ant58_ALX3_Island_Grade_adj_CNV", ant, "ALX3_Island_Beta ~ Grade_High + Loss1p + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta + Age + Sex_M", "Grade_High"),
    ("Ant58_ALX3_Shore_Grade_adj_CNV", ant, "ALX3_Shore_Beta ~ Grade_High + Loss1p + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta + Age + Sex_M", "Grade_High"),
    ("Ant58_ALX3_TSS_MenGC_adj_CNV", ant.dropna(subset=["is_MenGC"]), "ALX3_TSS_Beta ~ is_MenGC + Loss1p + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta + Age + Sex_M", "is_MenGC"),
    ("Ant58_ALX3_Island_MenGC_adj_CNV", ant.dropna(subset=["is_MenGC"]), "ALX3_Island_Beta ~ is_MenGC + Loss1p + CNV_1p + CNV_ALX3_1p13 + Meth_NonImmune_Purity + Global_Median_Beta + Age + Sex_M", "is_MenGC"),
]
for label, df_sub, form, key_term in meth_specs:
    m = smf.ols(form, data=df_sub).fit(cov_type="HC3", use_t=True)
    ci = m.conf_int().loc[key_term]
    row = {
        "Model": label, "n": int(m.nobs), "df_resid": int(m.df_resid), "Key_Term": key_term,
        "Beta": float(m.params[key_term]), "SE_HC3": float(m.bse[key_term]),
        "t_stat": float(m.tvalues[key_term]), "P_HC3_t": float(m.pvalues[key_term]),
        "CI95_lo": float(ci[0]), "CI95_hi": float(ci[1]),
        "CNV_ALX3_1p13_Beta": float(m.params.get("CNV_ALX3_1p13", np.nan)),
        "CNV_ALX3_1p13_P": float(m.pvalues.get("CNV_ALX3_1p13", np.nan)),
        "Loss1p_Beta": float(m.params.get("Loss1p", np.nan)),
        "Loss1p_P": float(m.pvalues.get("Loss1p", np.nan)),
    }
    meth_rows.append(row)
    print(f"  {label:42s} (n={row['n']:2d}, df={row['df_resid']:2d}): {key_term}={row['Beta']:+.4f} "
          f"[{row['CI95_lo']:+.4f}, {row['CI95_hi']:+.4f}] P={row['P_HC3_t']:.4g} | "
          f"Loss1p P={row['Loss1p_P']:.3g}, CNV_ALX3 P={row['CNV_ALX3_1p13_P']:.3g}")

pd.DataFrame(meth_rows).to_csv(OUT / "Baylor58_CNV_adjusted_ALX3_methylation_HC3t.csv", index=False)

# Also nonparametric checks within 1p-intact (n=42) and within 1p-loss (n=16)!
print("\n=== 2B-2. NONPARAMETRIC ALX3 METHYLATION CHECKS WITHIN 1p-INTACT (n=42) & 1p-LOSS (n=16) ===")
for grp_name, sub in [("1p-intact (n=42)", ant[ant["Loss1p"] == 0]), ("1p-loss (n=16)", ant[ant["Loss1p"] == 1])]:
    g1 = sub[sub["Grade_High"] == 0]["ALX3_All_Beta"]
    g2 = sub[sub["Grade_High"] == 1]["ALX3_All_Beta"]
    p_gr = stats.mannwhitneyu(g2, g1).pvalue if len(g2) >= 2 else np.nan
    r_cc, p_cc = stats.spearmanr(sub["CellCycle_Z"], sub["ALX3_All_Beta"])
    r_cnv, p_cnv = stats.spearmanr(sub["CNV_ALX3_1p13"], sub["ALX3_All_Beta"])
    r_rna, p_rna = stats.spearmanr(sub["ALX3_All_Beta"], sub["RNA_ALX3"])
    print(f"  [{grp_name}] WHO II (n={len(g2)}, med={g2.median():.3f}) vs WHO I (n={len(g1)}, med={g1.median():.3f}): MW P={p_gr:.4g} | "
          f"CellCycle rho={r_cc:+.3f} (P={p_cc:.4g}) | CNV_ALX3 rho={r_cnv:+.3f} (P={p_cnv:.4g}) | Beta-RNA rho={r_rna:+.3f} (P={p_rna:.4g})")

# Save enriched anterior table for R chr1p CpG integration
ant.to_csv(OUT / "Baylor58_anterior_dosage_enriched.csv", index=False)

# ==============================================================================
# PART 2C: CHECK YALE GSE91375 FOR 1p STATUS & CNV-ADJUSTED ALX3 METHYLATION!
# ==============================================================================
print("\n=== 2C. YALE GSE91375 FOREBRAIN DNA METHYLATION: 1p LOSS CHECK ===")
y_flags_p = ROOT / "results/reaudit_20261118/external_rescue/corrected_metadata/GSE91375_corrected_sample_flags_full_source.csv"
y_sc_p = ROOT / "results/reaudit_20261118/external_rescue/corrected_metadata/GSE91375_corrected_sample_scores.csv"
yf = pd.read_csv(y_flags_p)
ys = pd.read_csv(y_sc_p)
print("Yale flags cols:", list(yf.columns))
print("Yale scores cols:", list(ys.columns))
# Check Harmanci2017 clinical Excel/table for 1p loss in Yale
harm_files = list(ROOT.rglob("*Harmanci*")) + list(ROOT.rglob("*41467*")) + list(ROOT.rglob("*14433*"))
print("Harmanci files:", [str(p.relative_to(ROOT)) for p in harm_files[:10]])

# Check if 1p is in yf or ys
for col in yf.columns:
    if any(k in col.lower() for k in ["1p", "chr", "mut", "loss", "grade", "who", "cnv"]):
        print(f"  yf[{col}] sample:", yf[col].dropna().unique()[:8])

# Check forebrain Yale n=37 by Mutation string / 1p mentions
y_fb = ys[ys["Location"].isin(["ASB", "ST_ant", "ST_mid_ant", "ST_mid_post", "ST_post"])].copy() if "Location" in ys.columns else pd.DataFrame()
if len(y_fb) > 0:
    print(f"Yale forebrain n={len(y_fb)}")
    for c in [c for c in y_fb.columns if any(k in c.lower() for k in ["1p", "chr", "mut", "grade", "who", "alx3", "loss"])]:
        print(f"  y_fb[{c}]: non-null={y_fb[c].notna().sum()}, vals={y_fb[c].dropna().unique()[:6]}")
print("\nDONE 01_baylor_yale_1p_dosage_and_meth_CNV.py")
