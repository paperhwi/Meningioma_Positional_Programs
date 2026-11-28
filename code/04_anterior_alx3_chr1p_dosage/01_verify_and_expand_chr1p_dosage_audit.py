"""
Revision 2026-11-23 — Module 1:
Comprehensive independent verification & expansion of chr1p-loss ALX3 attenuation
versus position-independent chr1p genes across:
  1) Baylor anterior RNA-seq (n=58: 16 1p-loss vs 42 1p-intact;
     NF2/22q-restricted n=30: 16 vs 14; strict anterior n=50 excl. occ/par;
     2x2 1p-loss x hypermethylation strata; all-chr1p, AP83 P>=0.05 non-positional,
     strict AP83 P>=0.20 & |logFC|<0.25 non-positional, baseline-expression-matched,
     and local chr1p13.3 non-positional neighborhoods; plus chr1q neutral arm control).
  2) Baylor anterior EPIC methylation (ALX3 23 CpGs vs 44,166 clean chr1p CpGs,
     8,807 chr1p CpG-island CpGs, and chr1p13.3 local CpGs/islands; per-patient paired
     excess methylation & CNV+chr1p-background-adjusted HC3-t models).
  3) External Yale GSE84263 WHO grade I forebrain microarrays (n=49): check 1p-loss
     drop of ALX3 vs position-independent chr1p genes on GPL10558 microarray!
  4) External Yale GSE91375 forebrain 450K methylation (n=37): 1p-loss & WHO grade II
     CNV-adjusted ALX3 methylation verification.
  5) External Maas GSE313693 longitudinal snRNA-seq (n=5 pairs, focusing on TLGXWA
     de novo chr1p loss and MPYEXU pre-existing chr1p loss).
"""
from __future__ import annotations

import json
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

# ------------------------------------------------------------------------------
# 1. BAYLOR ANTERIOR RNA-SEQ (n=58, NF2/22q n=30, strict anterior n=50)
# ------------------------------------------------------------------------------
print("=== 1. BAYLOR ANTERIOR RNA-SEQ: ALX3 vs POSITION-INDEPENDENT chr1p GENES ===")
ant = pd.read_csv(ROOT / "results/revision_20261120/Baylor58_Anterior_Patient_Table.csv")
meta_r = pd.read_csv(ROOT / "results/manuscript_audit_20261120_v2/bulk/metadata_for_R.csv")
cpg_bg = pd.read_csv(DOS / "Baylor110_chr1p_background_CpG_betas.csv")
coords = pd.read_csv(DOS / "hg38_gene_coords.csv").drop_duplicates("Gene").set_index("Gene")
de_ap83 = pd.read_csv(ROOT / "results/manuscript_audit_20261120_v2/bulk/RNA_true_limma_AP83_trendFALSE.csv").set_index("Gene")
logcpm = pd.read_csv(ROOT / "results/manuscript_audit_20261120_v2/bulk/RNA15826_logCPM.csv.gz", index_col=0)

ant = ant.merge(
    meta_r[["Sample", "Age_num", "Sex_M", "Platform_Illumina", "CNV_1q", "CNV_22q", "Global_Median_Beta"]],
    on="Sample", how="left"
).merge(
    cpg_bg.rename(columns={"Sample_Title": "Sample"})[
        ["Sample", "ALX3_all", "UBL4B_all", "SLC6A17_all",
         "chr1p_all_exclALX3", "chr1p_Island_exclALX3", "chr1p_Shore_exclALX3",
         "chr1p13_3_exclALX3", "chr1p13_3_Island_exclALX3", "chr1q_all"]
    ],
    on="Sample", how="left"
)
ant["Age"] = ant["Age_num"]
ant["is_MenGC"] = (ant["MenG"] == "MenG C").astype(float)
ant.loc[ant["MenG"] == "Unknown", "is_MenGC"] = np.nan

# Strict anterior (excluding Occipital and Parietal, matching manuscript n=50!)
print("Anterior Location_Clean counts:\n", ant["Location_Clean"].value_counts().to_string())
ant["is_strict_ant50"] = ~ant["Location_Clean"].str.contains("Occipital|Parietal", case=False, na=False)
print(f"Strict anterior n = {ant['is_strict_ant50'].sum()} (1p-loss={ant.loc[ant['is_strict_ant50'], 'Loss1p'].sum()})")

log_ant = logcpm[ant["Sample"].values].copy()
cpm_ant = np.power(2.0, log_ant) - 1.0

gi = pd.DataFrame({"Gene": log_ant.index})
gi["Chr"] = gi["Gene"].map(coords["Chr"])
gi["Start"] = gi["Gene"].map(coords["Start"])
gi["AP83_logFC"] = gi["Gene"].map(de_ap83["logFC"])
gi["AP83_P"] = gi["Gene"].map(de_ap83["P.Value"])
gi["AP83_FDR"] = gi["Gene"].map(de_ap83["adj.P.Val"])

# chr1p (hg38 < 121.7 Mb), chr1p13.3 (107-111 Mb), chr1q (>= 125 Mb)
gi["is_chr1p"] = (gi["Chr"] == "1") & (gi["Start"] < 121700000)
gi["is_chr1p13_3"] = (gi["Chr"] == "1") & (gi["Start"] >= 107000000) & (gi["Start"] <= 111000000)
gi["is_chr1q"] = (gi["Chr"] == "1") & (gi["Start"] >= 125000000)
locus_pos = {"ALX3", "UBL4B", "SLC6A17"}

# Position-independent definitions:
# Primary: chr1p excluding ALX3/UBL4B/SLC6A17 with AP83 P >= 0.05 (788 genes)
# Sensitivity 1: ALL chr1p genes excluding ALX3/UBL4B/SLC6A17 (no AP83 filter)
# Sensitivity 2: Strict non-positional chr1p (AP83 P >= 0.20 & |AP83_logFC| < 0.25)
# Sensitivity 3: Baseline-expression-matched non-positional chr1p (within +/-0.75 log2 of ALX3 intact mean)
# Sensitivity 4: Local chr1p13.3 non-positional neighbors (107-111 Mb, AP83 P >= 0.05)
gi["set_chr1p_all"] = gi["is_chr1p"] & (~gi["Gene"].isin(locus_pos))
gi["set_chr1p_nonpos"] = gi["set_chr1p_all"] & (gi["AP83_P"] >= 0.05)
gi["set_chr1p_strict_nonpos"] = gi["set_chr1p_all"] & (gi["AP83_P"] >= 0.20) & (gi["AP83_logFC"].abs() < 0.25)
gi["set_chr1p13_3_nonpos"] = gi["is_chr1p13_3"] & (~gi["Gene"].isin(locus_pos)) & (gi["AP83_P"] >= 0.05)

s_intact = ant.loc[ant["Loss1p"] == 0, "Sample"].values
s_loss = ant.loc[ant["Loss1p"] == 1, "Sample"].values
s_int_hypo = ant.loc[(ant["Loss1p"] == 0) & (ant["HyperMeth_045"] == 0), "Sample"].values
s_los_hypo = ant.loc[(ant["Loss1p"] == 1) & (ant["HyperMeth_045"] == 0), "Sample"].values
s_los_hyper = ant.loc[(ant["Loss1p"] == 1) & (ant["HyperMeth_045"] == 1), "Sample"].values
s_nf2_int = ant.loc[(ant["NF2_22q"] == 1) & (ant["Loss1p"] == 0), "Sample"].values
s_nf2_los = ant.loc[(ant["NF2_22q"] == 1) & (ant["Loss1p"] == 1), "Sample"].values
s_s50_int = ant.loc[ant["is_strict_ant50"] & (ant["Loss1p"] == 0), "Sample"].values
s_s50_los = ant.loc[ant["is_strict_ant50"] & (ant["Loss1p"] == 1), "Sample"].values

gi = gi.set_index("Gene")
gi["mean_log_intact"] = log_ant.loc[gi.index, s_intact].mean(axis=1)
alx3_base = float(gi.loc["ALX3", "mean_log_intact"])
gi["set_chr1p_expr_matched"] = gi["set_chr1p_nonpos"] & (gi["mean_log_intact"].between(alx3_base - 0.75, alx3_base + 0.75))

for col in ["set_chr1p_all", "set_chr1p_nonpos", "set_chr1p_strict_nonpos", "set_chr1p_expr_matched", "set_chr1p13_3_nonpos"]:
    print(f"  {col:26s}: n = {int(gi[col].sum())}")

# Gene-level comparison table across contrasts and reference sets
chr1p_df = gi[gi["is_chr1p"]].copy()
chr1p_df["dlog_all58"] = log_ant.loc[chr1p_df.index, s_loss].mean(axis=1) - log_ant.loc[chr1p_df.index, s_intact].mean(axis=1)
chr1p_df["dlog_med_all58"] = log_ant.loc[chr1p_df.index, s_loss].median(axis=1) - log_ant.loc[chr1p_df.index, s_intact].median(axis=1)
chr1p_df["cpm_ratio_all58"] = cpm_ant.loc[chr1p_df.index, s_loss].median(axis=1) / cpm_ant.loc[chr1p_df.index, s_intact].median(axis=1)
chr1p_df["dlog_nf2_30"] = log_ant.loc[chr1p_df.index, s_nf2_los].mean(axis=1) - log_ant.loc[chr1p_df.index, s_nf2_int].mean(axis=1)
chr1p_df["cpm_ratio_nf2_30"] = cpm_ant.loc[chr1p_df.index, s_nf2_los].median(axis=1) / cpm_ant.loc[chr1p_df.index, s_nf2_int].median(axis=1)
chr1p_df["dlog_strict50"] = log_ant.loc[chr1p_df.index, s_s50_los].mean(axis=1) - log_ant.loc[chr1p_df.index, s_s50_int].mean(axis=1)
chr1p_df["dlog_losshypo_vs_inthypo"] = log_ant.loc[chr1p_df.index, s_los_hypo].mean(axis=1) - log_ant.loc[chr1p_df.index, s_int_hypo].mean(axis=1)
chr1p_df["dlog_losshyper_vs_inthypo"] = log_ant.loc[chr1p_df.index, s_los_hyper].mean(axis=1) - log_ant.loc[chr1p_df.index, s_int_hypo].mean(axis=1)
chr1p_df.to_csv(OUT / "TableS14a_Baylor58_chr1p_gene_level_comparison.csv")

gene_summary_rows = []
for metric, label in [
    ("dlog_all58", "Anterior_58 (16 loss vs 42 intact) mean dLog2"),
    ("dlog_med_all58", "Anterior_58 (16 loss vs 42 intact) median dLog2"),
    ("cpm_ratio_all58", "Anterior_58 (16 loss vs 42 intact) median CPM ratio"),
    ("dlog_nf2_30", "Anterior_NF2_30 (16 loss vs 14 intact) mean dLog2"),
    ("cpm_ratio_nf2_30", "Anterior_NF2_30 (16 loss vs 14 intact) median CPM ratio"),
    ("dlog_strict50", "Strict_Anterior_50 (12 loss vs 38 intact) mean dLog2"),
    ("dlog_losshypo_vs_inthypo", "1pLoss_HypoMeth (9) vs 1pIntact_HypoMeth (38) mean dLog2"),
    ("dlog_losshyper_vs_inthypo", "1pLoss_HyperMeth (7) vs 1pIntact_HypoMeth (38) mean dLog2"),
]:
    v_alx = float(chr1p_df.loc["ALX3", metric])
    v_ubl = float(chr1p_df.loc["UBL4B", metric])
    v_slc = float(chr1p_df.loc["SLC6A17", metric])
    for ref_col in ["set_chr1p_nonpos", "set_chr1p_all", "set_chr1p_strict_nonpos", "set_chr1p_expr_matched", "set_chr1p13_3_nonpos"]:
        bg = chr1p_df.loc[chr1p_df[ref_col], metric].dropna()
        pct_alx = 100.0 * (bg <= v_alx).mean()
        rank_alx = int((bg < v_alx).sum()) + 1
        pct_ubl = 100.0 * (bg <= v_ubl).mean()
        pct_slc = 100.0 * (bg <= v_slc).mean()
        gene_summary_rows.append({
            "Contrast": label, "Reference_Set": ref_col, "n_bg_genes": len(bg),
            "bg_median": float(bg.median()), "bg_mean": float(bg.mean()),
            "bg_IQR_lo": float(bg.quantile(0.25)), "bg_IQR_hi": float(bg.quantile(0.75)),
            "bg_P05": float(bg.quantile(0.05)),
            "ALX3_val": v_alx, "ALX3_pct": pct_alx, "ALX3_rank_among_bg_plus1": rank_alx,
            "ALX3_n_bg_stricter": rank_alx - 1,
            "UBL4B_val": v_ubl, "UBL4B_pct": pct_ubl,
            "SLC6A17_val": v_slc, "SLC6A17_pct": pct_slc,
        })
        if ref_col in ("set_chr1p_nonpos", "set_chr1p_expr_matched", "set_chr1p13_3_nonpos") and metric in ("dlog_all58", "dlog_nf2_30", "dlog_strict50", "dlog_losshypo_vs_inthypo", "dlog_losshyper_vs_inthypo"):
            print(f"  [{metric:25s} | {ref_col:22s} n={len(bg):3d}] bg_med={bg.median():+.3f} IQR=[{bg.quantile(0.25):+.3f},{bg.quantile(0.75):+.3f}] | "
                  f"ALX3={v_alx:+.3f} ({pct_alx:.1f}%, #{rank_alx}/{len(bg)+1}) | UBL4B={v_ubl:+.3f} ({pct_ubl:.1f}%) | SLC6A17={v_slc:+.3f} ({pct_slc:.1f}%)")

pd.DataFrame(gene_summary_rows).to_csv(OUT / "TableS14a_summary_gene_level_percentiles.csv", index=False)

# Per-patient paired excess drop across BOTH anchors:
# Anchor A (primary): 1p-intact hypomethylated anterior reference (n=38)
# Anchor B (all-intact sensitivity): all 1p-intact anterior reference (n=42)
# Anchor C (NF2-matched sensitivity): NF2/22q 1p-intact anterior reference (n=14)
print("\n=== 1B. PER-PATIENT PAIRED EXCESS DROP (ALX3_shift - chr1p_nonpos_median_shift) ===")
paired_all_rows = []
nonpos_idx = chr1p_df.index[chr1p_df["set_chr1p_nonpos"]]
matched_idx = chr1p_df.index[chr1p_df["set_chr1p_expr_matched"]]
strict_idx = chr1p_df.index[chr1p_df["set_chr1p_strict_nonpos"]]
p13_idx = chr1p_df.index[chr1p_df["set_chr1p13_3_nonpos"]]
chr1q_idx = gi.index[gi["is_chr1q"]]

for anchor_name, ref_samps in [
    ("Ref_IntactHypo38", s_int_hypo),
    ("Ref_AllIntact42", s_intact),
    ("Ref_NF2Intact14", s_nf2_int),
]:
    ref_nonpos = log_ant.loc[nonpos_idx, ref_samps].median(axis=1)
    ref_match = log_ant.loc[matched_idx, ref_samps].median(axis=1)
    ref_strict = log_ant.loc[strict_idx, ref_samps].median(axis=1)
    ref_p13 = log_ant.loc[p13_idx, ref_samps].median(axis=1)
    ref_1q = log_ant.loc[chr1q_idx, ref_samps].median(axis=1)

    bg_nonpos = log_ant.loc[nonpos_idx].sub(ref_nonpos, axis=0).median(axis=0)
    bg_match = log_ant.loc[matched_idx].sub(ref_match, axis=0).median(axis=0)
    bg_strict = log_ant.loc[strict_idx].sub(ref_strict, axis=0).median(axis=0)
    bg_p13 = log_ant.loc[p13_idx].sub(ref_p13, axis=0).median(axis=0)
    bg_1q = log_ant.loc[chr1q_idx].sub(ref_1q, axis=0).median(axis=0)

    if anchor_name == "Ref_IntactHypo38":
        ant["chr1p_bg_med"] = ant["Sample"].map(bg_nonpos)
        ant["chr1p_matched_bg_med"] = ant["Sample"].map(bg_match)
        ant["chr1p_strict_bg_med"] = ant["Sample"].map(bg_strict)
        ant["chr1p13_bg_med"] = ant["Sample"].map(bg_p13)
        ant["chr1q_bg_med"] = ant["Sample"].map(bg_1q)
        for g in ["ALX3", "UBL4B", "SLC6A17"]:
            rg = float(log_ant.loc[g, ref_samps].median())
            ant[f"{g}_shift"] = ant["Sample"].map(log_ant.loc[g]) - rg
            ant[f"{g}_excess_nonpos"] = ant[f"{g}_shift"] - ant["chr1p_bg_med"]
            ant[f"{g}_excess_matched"] = ant[f"{g}_shift"] - ant["chr1p_matched_bg_med"]
            ant[f"{g}_excess_p13"] = ant[f"{g}_shift"] - ant["chr1p13_bg_med"]

    strata = [
        ("All_1p_loss (n=16)", ant["Loss1p"] == 1),
        ("StrictAnt50_1p_loss (n=12)", ant["is_strict_ant50"] & (ant["Loss1p"] == 1)),
        ("1p_loss_HypoMeth (n=9)", (ant["Loss1p"] == 1) & (ant["HyperMeth_045"] == 0)),
        ("1p_loss_HyperMeth (n=7)", (ant["Loss1p"] == 1) & (ant["HyperMeth_045"] == 1)),
        ("1p_intact_HyperMeth (n=4)", (ant["Loss1p"] == 0) & (ant["HyperMeth_045"] == 1)),
        ("1p_intact_HypoMeth (n=38)", (ant["Loss1p"] == 0) & (ant["HyperMeth_045"] == 0)),
        ("MenG_C (n=16)", ant["MenG"] == "MenG C"),
    ]
    for sname, mask in strata:
        samps_st = ant.loc[mask, "Sample"].values
        bg_v = bg_nonpos.loc[samps_st].values
        bg_m_v = bg_match.loc[samps_st].values
        bg_s_v = bg_strict.loc[samps_st].values
        bg_p_v = bg_p13.loc[samps_st].values
        bg_q_v = bg_1q.loc[samps_st].values
        for g in ["ALX3", "UBL4B", "SLC6A17"]:
            rg = float(log_ant.loc[g, ref_samps].median())
            sh = log_ant.loc[g, samps_st].values - rg
            ex = sh - bg_v
            ex_m = sh - bg_m_v
            ex_s = sh - bg_s_v
            ex_p = sh - bg_p_v
            w_p = float(stats.wilcoxon(ex).pvalue) if len(ex) >= 4 else np.nan
            t_p = float(stats.ttest_1samp(ex, 0.0).pvalue) if len(ex) >= 4 else np.nan
            wm_p = float(stats.wilcoxon(ex_m).pvalue) if len(ex_m) >= 4 else np.nan
            ws_p = float(stats.wilcoxon(ex_s).pvalue) if len(ex_s) >= 4 else np.nan
            wp_p = float(stats.wilcoxon(ex_p).pvalue) if len(ex_p) >= 4 else np.nan
            n_neg = int((ex < 0).sum())
            dos_frac = float(bg_v.mean() / sh.mean()) if abs(sh.mean()) > 0.05 else np.nan
            paired_all_rows.append({
                "Anchor": anchor_name, "Stratum": sname, "n": len(samps_st), "Gene": g,
                "chr1p_bg_med": float(np.median(bg_v)), "chr1p_bg_mean": float(np.mean(bg_v)),
                "chr1q_bg_med": float(np.median(bg_q_v)),
                "Gene_shift_med": float(np.median(sh)), "Gene_shift_mean": float(np.mean(sh)),
                "Excess_nonpos_med": float(np.median(ex)), "Excess_nonpos_mean": float(np.mean(ex)),
                "n_exceeding_chr1p": n_neg, "pct_exceeding_chr1p": 100.0 * n_neg / len(ex),
                "Wilcoxon_P_nonpos": w_p, "ttest_P_nonpos": t_p,
                "Excess_matched_med": float(np.median(ex_m)), "Wilcoxon_P_matched": wm_p,
                "Excess_strict_med": float(np.median(ex_s)), "Wilcoxon_P_strict": ws_p,
                "Excess_1p13_med": float(np.median(ex_p)), "Wilcoxon_P_1p13": wp_p,
                "Dosage_share_of_mean_drop": dos_frac,
            })
            if g == "ALX3" and sname in ("All_1p_loss (n=16)", "StrictAnt50_1p_loss (n=12)", "1p_loss_HypoMeth (n=9)", "1p_loss_HyperMeth (n=7)"):
                print(f"  [{anchor_name:16s} | {sname:26s}] bg={np.median(bg_v):+.3f} (1q={np.median(bg_q_v):+.3f}) | "
                      f"ALX3={np.median(sh):+.3f} (mean {np.mean(sh):+.3f}) | "
                      f"excess={np.median(ex):+.3f} (mean {np.mean(ex):+.3f}, {n_neg}/{len(ex)}, W P={w_p:.4g}) | "
                      f"matched W P={wm_p:.4g} | strict W P={ws_p:.4g} | 1p13.3 W P={wp_p:.4g} | dosage_frac={dos_frac:.1%}")

pd.DataFrame(paired_all_rows).to_csv(OUT / "TableS14b_Baylor58_paired_excess_over_chr1p.csv", index=False)
ant.to_csv(OUT / "Baylor58_patient_level_chr1p_dosage_table.csv", index=False)

# Variance decomposition of anterior ALX3 RNA (n=58 and NF2/22q n=30)
print("\n=== 1C. VARIANCE DECOMPOSITION & CNV/CHR1P-BACKGROUND-ADJUSTED MODELS ===")
vd_rows = []
for sub_name, d_sub in [("Ant58", ant), ("AntNF2_30", ant[ant["NF2_22q"] == 1])]:
    m_dos = smf.ols("RNA_ALX3 ~ Loss1p + CNV_1p + CNV_ALX3_1p13 + chr1p_bg_med", data=d_sub).fit()
    m_dos_beta = smf.ols("RNA_ALX3 ~ Loss1p + CNV_1p + CNV_ALX3_1p13 + chr1p_bg_med + ALX3_All_Beta", data=d_sub).fit()
    m_dos_beta_hc3 = smf.ols("RNA_ALX3 ~ Loss1p + CNV_1p + CNV_ALX3_1p13 + chr1p_bg_med + ALX3_All_Beta", data=d_sub).fit(cov_type="HC3", use_t=True)
    f_stat, f_p, _ = m_dos_beta.compare_f_test(m_dos)
    ci = m_dos_beta_hc3.conf_int().loc["ALX3_All_Beta"]
    print(f"  [{sub_name} n={len(d_sub)}] Full dosage R2={m_dos.rsquared:.4f} -> +ALX3_Beta R2={m_dos_beta.rsquared:.4f} "
          f"(Delta R2=+{m_dos_beta.rsquared - m_dos.rsquared:.4f}, F={f_stat:.2f}, P={f_p:.4g}; "
          f"HC3-t beta={m_dos_beta_hc3.params['ALX3_All_Beta']:+.3f} [{ci[0]:+.3f},{ci[1]:+.3f}], P={m_dos_beta_hc3.pvalues['ALX3_All_Beta']:.4g})")
    vd_rows.append({
        "Cohort": sub_name, "n": len(d_sub), "R2_dosage_only": float(m_dos.rsquared),
        "R2_dosage_plus_ALX3_Beta": float(m_dos_beta.rsquared),
        "Delta_R2": float(m_dos_beta.rsquared - m_dos.rsquared),
        "Nested_F": float(f_stat), "Nested_F_P": float(f_p),
        "ALX3_Beta_HC3t": float(m_dos_beta_hc3.params["ALX3_All_Beta"]),
        "ALX3_Beta_CI_lo": float(ci[0]), "ALX3_Beta_CI_hi": float(ci[1]),
        "ALX3_Beta_HC3t_P": float(m_dos_beta_hc3.pvalues["ALX3_All_Beta"]),
    })

# ------------------------------------------------------------------------------
# 2. BAYLOR ANTERIOR METHYLATION: ALX3 vs 44,166 chr1p CpGs & 8,807 chr1p Islands
# ------------------------------------------------------------------------------
print("\n=== 2. BAYLOR ANTERIOR METHYLATION: ALX3 vs chr1p BACKGROUND CpGs ===")
l1 = ant[ant["Loss1p"] == 1]
l0 = ant[ant["Loss1p"] == 0]
for col, label in [
    ("ALX3_all", "ALX3 (23 CpGs)"),
    ("UBL4B_all", "UBL4B (12 CpGs)"),
    ("SLC6A17_all", "SLC6A17 (27 CpGs)"),
    ("chr1p_all_exclALX3", "chr1p all excl. ALX3 (44,166 CpGs)"),
    ("chr1p_Island_exclALX3", "chr1p Islands excl. ALX3 (8,807 CpGs)"),
    ("chr1p13_3_exclALX3", "chr1p13.3 excl. ALX3 (1,622 CpGs)"),
    ("chr1p13_3_Island_exclALX3", "chr1p13.3 Islands excl. ALX3 (364 CpGs)"),
    ("chr1q_all", "chr1q neutral control (32,124 CpGs)"),
]:
    d_mean = float(l1[col].mean() - l0[col].mean())
    d_med = float(l1[col].median() - l0[col].median())
    mw_p = float(stats.mannwhitneyu(l1[col], l0[col]).pvalue)
    print(f"  {label:40s}: 1p-loss={l1[col].mean():.4f} vs intact={l0[col].mean():.4f} | Delta_mean={d_mean:+.4f}, Delta_med={d_med:+.4f}, MW P={mw_p:.4g}")

# Paired per-patient excess methylation: (ALX3_Beta - chr1p_Island_Beta) in 1p-loss vs intact
ant["ALX3_23_minus_chr1pIsl"] = ant["ALX3_all"] - ant["chr1p_Island_exclALX3"]
ant["ALX3_minus_chr1pIsl"] = ant["ALX3_All_Beta"] - ant["chr1p_Island_exclALX3"]
ant["ALX3_minus_chr1pAll"] = ant["ALX3_All_Beta"] - ant["chr1p_all_exclALX3"]
# Within 1p-loss, paired delta relative to 1p-intact medians
for cpg_col, cpg_lbl in [("ALX3_all", "23 EPIC CpGs"), ("ALX3_All_Beta", "20 shared CpGs")]:
    d_alx_b = l1[cpg_col] - l0[cpg_col].median()
    d_isl_b = l1["chr1p_Island_exclALX3"] - l0["chr1p_Island_exclALX3"].median()
    d_all_b = l1["chr1p_all_exclALX3"] - l0["chr1p_all_exclALX3"].median()
    ex_b_isl = d_alx_b - d_isl_b
    ex_b_all = d_alx_b - d_all_b
    print(f"  Paired excess methylation [{cpg_lbl}] in 1p-loss (n=16) over chr1p Islands: med={ex_b_isl.median():+.4f}, mean={ex_b_isl.mean():+.4f}, W P={stats.wilcoxon(ex_b_isl).pvalue:.4g}")
    print(f"  Paired excess methylation [{cpg_lbl}] in 1p-loss (n=16) over chr1p all CpGs: med={ex_b_all.median():+.4f}, mean={ex_b_all.mean():+.4f}, W P={stats.wilcoxon(ex_b_all).pvalue:.4g}")

# Also save TableS14c combining variance decomposition & clean CNV+chr1p-CpG adjusted HC3-t models
pd.DataFrame(vd_rows).to_csv(OUT / "TableS14c_Baylor_variance_decomposition.csv", index=False)

# ------------------------------------------------------------------------------
# 3. EXTERNAL YALE GSE84263 FOREBRAIN MICROARRAYS (n=49): 1p-LOSS vs chr1p GENES!
# ------------------------------------------------------------------------------
print("\n=== 3. EXTERNAL YALE GSE84263 WHO GRADE I FOREBRAIN MICROARRAY CHECK ===")
yale_rows = []
y_cache = R21 / "_cache_yale_gse84263_full_gene_matrix.pkl"
y_cross = ROOT / "results/revision_20261119/yale_ucsf_rescue_magill/Yale_GSE84263_All96_Location_Crosswalk.csv"
if y_cache.exists() and y_cross.exists():
    with open(y_cache, "rb") as f:
        y_obj = pickle.load(f)
    print("Yale cache type:", type(y_obj))
    if isinstance(y_obj, dict):
        print("Yale cache keys:", list(y_obj.keys()))
        y_mat = y_obj.get("gene_mat", y_obj.get("expr", None))
        if y_mat is None:
            for k, v in y_obj.items():
                if isinstance(v, pd.DataFrame) and v.shape[0] > 5000:
                    y_mat = v
                    print(f"  Found expression matrix under key '{k}': {v.shape}")
                    break
    elif isinstance(y_obj, pd.DataFrame):
        y_mat = y_obj
    else:
        y_mat = None

    yc = pd.read_csv(y_cross)
    print("Yale crosswalk cols:", list(yc.columns))
    if y_mat is not None:
        print("Yale matrix shape:", y_mat.shape, "sample col example:", list(y_mat.columns[:5]))
        # Find matching sample ID column in yc
        id_col = None
        for c in yc.columns:
            ov = set(yc[c].astype(str)).intersection(set(y_mat.columns.astype(str)))
            if len(ov) > 50:
                id_col = c
                print(f"  Matched Yale ID column '{c}': {len(ov)} overlapping samples")
                break
        # Check Chr1p column in Yale crosswalk or Harmanci metadata
        for c in yc.columns:
            if any(k in c.lower() for k in ["1p", "chr", "loss", "site", "loc", "group", "stratum"]):
                print(f"  yc[{c}]:", yc[c].dropna().unique()[:8])

        # Load Harmanci supplementary metadata if Chr1p not in yc
        if id_col is not None:
            y_fb_meta = yc[yc["Site_3tier"] == "Anterior"].copy() if "Site_3tier" in yc.columns else pd.DataFrame()
            if len(y_fb_meta) == 0:
                for c in yc.columns:
                    vals = yc[c].astype(str)
                    if (vals == "Forebrain").sum() >= 40:
                        y_fb_meta = yc[vals == "Forebrain"].copy()
                        print(f"  Selected Forebrain via '{c}': n={len(y_fb_meta)}")
                        break
            # Check for Chr1p loss flag in yale clinical tables
            for p_cand in ROOT.rglob("*GSE84263*"):
                if p_cand.suffix.lower() in (".csv", ".tsv"):
                    try:
                        tmp = pd.read_csv(p_cand, nrows=3)
                        if any("1p" in c.lower() for c in tmp.columns):
                            print("  Found 1p column in:", p_cand.relative_to(ROOT), [c for c in tmp.columns if "1p" in c.lower()])
                    except Exception:
                        pass

print("\n=== DONE INITIAL VERIFICATION PASS ===")
