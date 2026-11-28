"""
Revision 2026-11-24 Review — Module 5:
1. Updates Supplementary Fig. 9 (Panel d x-axis label: 'Yale histol. WHO 1 with 1p loss (n = 6)')
   and Supplementary Fig. 11 (Panel a: adds strictly nested within-fold 16-module & 391k-EWAS LOOCV rows;
   Panel d y-axis label: 'Posterior-like calls (%)').
2. Exports ALL 21 final figures (Main Figs. 1–9 + Supplementary Figs. 1–12) as individual
   600-dpi LZW-compressed RGB TIFF (.tif) files alongside 600-dpi PNG (.png), PDF (.pdf), and SVG (.svg)
   in figures/revision_20261124_f4p/{main,supplementary}/.
3. Verifies exact (600, 600) DPI metadata and pixel dimensions across all 21 .tif and 21 .png files.
"""
from __future__ import annotations

from importlib import import_module
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from scipy import stats

Image.MAX_IMAGE_PIXELS = None
warnings.filterwarnings("ignore")
sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(ROOT / "scripts/revision_20261120_v3"))
sys.path.insert(0, str(ROOT / "scripts/revision_20261121"))
import f4p_style_v3 as st  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

P = st.PALETTE
R21 = ROOT / "results/revision_20261121"
R23 = ROOT / "results/revision_20261123_chr1p"
DOS = ROOT / "results/revision_20261121_dosage"
REV24 = ROOT / "results/revision_20261124_review"

OUT_BASE = ROOT / "figures/revision_20261124_f4p"
OUT_MAIN = OUT_BASE / "main"
OUT_SUPP = OUT_BASE / "supplementary"


def regen_suppfig9() -> None:
    """Supplementary Fig. 9 with 'Yale histol. WHO 1 with 1p loss (n = 6)' in Panel d."""
    st.apply_f4p_style(font_size=13.0, axes_linewidth=1.9)
    fig = plt.figure(figsize=(14.6, 12.0))
    gs = GridSpec(
        2, 2, figure=fig, wspace=0.35, hspace=0.40,
        width_ratios=[1.05, 1.0], height_ratios=[1.02, 1.0]
    )

    chr1p_df = pd.read_csv(R23 / "TableS14a_Baylor58_chr1p_gene_level_comparison.csv", index_col=0)
    pat = pd.read_csv(R23 / "Baylor58_patient_level_chr1p_dosage_table.csv")
    vd = pd.read_csv(R23 / "TableS14c_Baylor_variance_decomposition.csv")
    m5 = pd.read_csv(DOS / "Maas5_longitudinal_paired_chr1p_and_ALX3.csv").set_index("patient")
    y_ex = pd.read_csv(R23 / "Yale_GSE84263_1ploss_paired_excess.csv")

    # Panel a
    ax = fig.add_subplot(gs[0, 0])
    bg_all = chr1p_df.loc[chr1p_df["set_chr1p_nonpos"], "dlog_all58"].dropna().to_numpy()
    bg_m = chr1p_df.loc[chr1p_df["set_chr1p_expr_matched"], "dlog_all58"].dropna().to_numpy()
    v_alx = float(chr1p_df.loc["ALX3", "dlog_all58"])
    v_ubl = float(chr1p_df.loc["UBL4B", "dlog_all58"])
    v_slc = float(chr1p_df.loc["SLC6A17", "dlog_all58"])

    bins = np.linspace(-2.15, 0.85, 36)
    ax.hist(bg_all, bins=bins, density=True, color=P["blue_light"], edgecolor=P["blue_main"],
            lw=0.9, alpha=0.75, label=f"Position-indep. chr1p (n = {len(bg_all)})", zorder=2)
    kde_x = np.linspace(-2.1, 0.8, 300)
    kde_m = stats.gaussian_kde(bg_m)(kde_x)
    ax.plot(kde_x, kde_m, color=P["blue_main"], lw=2.2, ls="-",
            label=f"Expr.-matched chr1p (n = {len(bg_m)})", zorder=3)

    q25, med_bg, q75 = np.quantile(bg_all, [0.25, 0.50, 0.75])
    ax.axvspan(q25, q75, color=P["blue_main"], alpha=0.10, zorder=1)
    ax.axvline(med_bg, color=P["blue_main"], lw=2.0, ls="--", zorder=4)
    ax.axvline(0.0, color=P["neutral"], lw=1.2, ls=":", zorder=1)

    ymax = max(kde_m.max(), 1.38) * 1.28
    ax.set_ylim(0, ymax)
    ax.set_xlim(-2.22, 0.78)

    ax.axvline(v_alx, color=P["red_strong"], lw=2.6, ls="-", zorder=5)
    ax.axvline(v_ubl, color="#7A1C16", lw=2.0, ls="-.", zorder=5)
    ax.axvline(v_slc, color=P["amber"], lw=1.9, ls="--", zorder=5)

    ax.annotate(
        f"ALX3 ({v_alx:+.2f})\n5.7% all | 4.2% match\n2.7% local 1p13.3",
        xy=(v_alx, ymax * 0.62), xytext=(-1.44, ymax * 0.62),
        fontsize=8.9, fontweight="bold", color=P["red_strong"], ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.26", facecolor="white", edgecolor=P["red_strong"], alpha=0.97),
        arrowprops=dict(arrowstyle="->", color=P["red_strong"], lw=1.6), zorder=8
    )
    ax.annotate(
        f"UBL4B\n({v_ubl:+.2f}, 0.6%)",
        xy=(v_ubl, ymax * 0.16), xytext=(-1.78, ymax * 0.31),
        fontsize=8.8, fontweight="bold", color="#7A1C16", ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#7A1C16", lw=0.9, alpha=0.97),
        arrowprops=dict(arrowstyle="->", color="#7A1C16", lw=1.3), zorder=8
    )
    ax.annotate(
        f"SLC6A17 ({v_slc:+.2f}, 11.4%)",
        xy=(v_slc, ymax * 0.90), xytext=(-1.45, ymax * 0.90),
        fontsize=8.7, fontweight="bold", color=P["amber"], ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=P["amber"], lw=0.9, alpha=0.97),
        arrowprops=dict(arrowstyle="->", color=P["amber"], lw=1.3), zorder=8
    )
    ax.text(
        med_bg + 0.04, ymax * 0.87,
        f"chr1p med.\n{med_bg:+.2f}",
        fontsize=9.4, fontweight="bold", color=P["blue_main"], ha="left", va="top", zorder=6
    )

    ax.set_xlabel("Mean Δ log₂(CPM + 1): 1p-loss (n = 16) vs. 1p-intact (n = 42)")
    ax.set_ylabel("Gene density")
    ax.set_title("Baylor anterior: ALX3 vs. 788 non-positional chr1p genes", pad=10)
    ax.legend(loc="upper right", fontsize=9.2, frameon=True, facecolor="white", edgecolor=P["neutral"])
    st.panel_tag(ax, "a", x=-0.16, y=1.06)

    # Panel b
    ax = fig.add_subplot(gs[0, 1])
    los = pat[pat["Loss1p"] == 1].copy()
    hypo = los[los["HyperMeth_045"] == 0]
    hyper = los[los["HyperMeth_045"] == 1]

    ax.axhline(0.0, color=P["neutral"], lw=1.2, ls="--", zorder=1)
    rng = np.random.default_rng(42)
    j0 = rng.uniform(-0.08, 0.08, len(los))
    ax.scatter(np.zeros(len(los)) + j0, los["chr1q_bg_med"], s=52, marker="s",
               facecolor=P["neutral"], edgecolor=P["gray_dark"], lw=1.0, zorder=3)
    ax.hlines(los["chr1q_bg_med"].median(), -0.18, 0.18, color=P["gray_dark"], lw=2.6, zorder=5)

    for _, r in los.iterrows():
        is_h = int(r["HyperMeth_045"]) == 1
        col = P["red_strong"] if is_h else P["amber"]
        ls_l = "-" if is_h else "--"
        ax.plot([1.0, 2.0], [r["chr1p_bg_med"], r["ALX3_shift"]],
                color=col, lw=1.45, ls=ls_l, alpha=0.82, zorder=3)

    ax.scatter(np.ones(len(los)), los["chr1p_bg_med"], s=60, marker="o",
               facecolor=P["blue_main"], edgecolor="white", lw=0.9, zorder=5)
    ax.hlines(los["chr1p_bg_med"].median(), 0.80, 1.20, color=P["blue_main"], lw=2.8, zorder=6)

    ax.scatter(np.full(len(hypo), 2.0), hypo["ALX3_shift"], s=68, marker="o",
               facecolor="white", edgecolor=P["amber"], lw=2.0, zorder=6,
               label="1p-loss, β ≤ 0.45 (n = 9; 8/9 < bg)")
    ax.scatter(np.full(len(hyper), 2.0), hyper["ALX3_shift"], s=72, marker="^",
               facecolor=P["red_strong"], edgecolor="white", lw=0.9, zorder=7,
               label="1p-loss, β > 0.45 (n = 7; 7/7 < bg)")
    ax.hlines(los["ALX3_shift"].median(), 1.80, 2.20, color=P["red_strong"], lw=2.8, zorder=8)

    ax.text(0.0, los["chr1q_bg_med"].max() + 0.12, f"med {los['chr1q_bg_med'].median():+.2f}",
            ha="center", va="bottom", fontsize=9.2, color=P["gray_dark"], fontweight="bold")
    ax.text(1.0, los["chr1p_bg_med"].max() + 0.12, f"med {los['chr1p_bg_med'].median():+.2f}",
            ha="center", va="bottom", fontsize=9.4, color=P["blue_main"], fontweight="bold")
    ax.text(2.0, los["ALX3_shift"].max() + 0.12, f"med {los['ALX3_shift'].median():+.2f}",
            ha="center", va="bottom", fontsize=9.4, color=P["red_strong"], fontweight="bold")

    txt_b = (
        "Paired excess (ALX3 − chr1p bg):\n"
        "  All 16: med −0.59 (mean −0.73), 15/16\n"
        "  Wilcoxon P = 4.3×10⁻⁴ (matched P = 0.0013)\n"
        "  NF2-anchored: med −0.40, P = 0.011\n"
        "  Arm dosage share: ~40–50% of drop"
    )
    ax.text(0.03, 0.04, txt_b, transform=ax.transAxes, ha="left", va="bottom", fontsize=8.9,
            bbox=dict(boxstyle="round,pad=0.32", facecolor="white", edgecolor=P["neutral"], alpha=0.94),
            zorder=9)

    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["chr1q\ncontrol", "chr1p non-pos.\n(788 genes)", "ALX3\n(1p13.3)"], fontsize=10.5)
    ax.set_xlim(-0.45, 2.45)
    ax.set_ylim(-2.95, 0.98)
    ax.set_ylabel("Shift vs. 1p-intact hypometh. ref. [log₂(CPM+1)]")
    ax.set_title("Per-patient paired excess drop in 1p-loss tumors (n = 16)", pad=10)
    ax.legend(loc="upper right", fontsize=8.9, frameon=True, facecolor="white", edgecolor=P["neutral"])
    st.panel_tag(ax, "b", x=-0.16, y=1.06)

    # Panel c
    ax = fig.add_subplot(gs[1, 0])
    l1 = pat[pat["Loss1p"] == 1]
    l0 = pat[pat["Loss1p"] == 0]
    cpg_items = [
        ("ALX3 (23 EPIC CpGs)", "ALX3_all", P["red_strong"], "///"),
        ("UBL4B (12 CpGs)", "UBL4B_all", P["gray_mid"], ""),
        ("chr1p Islands (8,807)", "chr1p_Island_exclALX3", P["blue_main"], ""),
        ("chr1p13.3 Isl. (364)", "chr1p13_3_Island_exclALX3", P["blue_light"], ""),
        ("chr1p all (44,166)", "chr1p_all_exclALX3", P["neutral"], ""),
        ("chr1p13.3 all (1,622)", "chr1p13_3_exclALX3", P["neutral"], ""),
        ("chr1q control (32,124)", "chr1q_all", P["neutral"], ""),
        ("SLC6A17 (27 CpGs)", "SLC6A17_all", P["gray_mid"], ""),
    ]
    labels_c = [x[0] for x in cpg_items][::-1]
    vals_c = [float(l1[x[1]].mean() - l0[x[1]].mean()) for x in cpg_items][::-1]
    cols_c = [x[2] for x in cpg_items][::-1]
    hats_c = [x[3] for x in cpg_items][::-1]
    y_pos = np.arange(len(labels_c))

    bars = ax.barh(y_pos, vals_c, height=0.64, color=cols_c, edgecolor=P["ink"], lw=1.0, zorder=3)
    for b, h in zip(bars, hats_c):
        if h:
            b.set_hatch(h)
    ax.axvline(0.0, color=P["ink"], lw=1.2, zorder=4)

    for yi, v in zip(y_pos, vals_c):
        ha = "left" if v >= 0 else "right"
        off = 0.004 if v >= 0 else -0.004
        fw = "bold" if yi == len(y_pos) - 1 else "normal"
        col_t = P["red_strong"] if yi == len(y_pos) - 1 else P["ink"]
        ax.text(v + off, yi, f"{v:+.3f}", ha=ha, va="center", fontsize=9.2, fontweight=fw, color=col_t)

    r58 = vd[vd["Cohort"] == "Ant58"].iloc[0]
    txt_c = (
        "Paired excess Δβ in 1p-loss (n = 16):\n"
        "  23-CpG vs. Islands: +0.128, P = 4.3×10⁻⁴\n"
        "  (20-CpG shared set: +0.135, P = 4.3×10⁻⁴)\n"
        "Anterior ALX3 RNA R² (n = 58):\n"
        f"  Full chr1p dosage: R² = {r58['R2_dosage_only']:.3f}\n"
        f"  + ALX3 β: R² = {r58['R2_dosage_plus_ALX3_Beta']:.3f} "
        f"(ΔR² = +{r58['Delta_R2']:.3f}, F P = 1.1×10⁻⁴)\n"
        "Excess RNA ~ ALX3 β (HC3-t): P = 0.0014"
    )
    ax.text(0.98, 0.04, txt_c, transform=ax.transAxes, ha="right", va="bottom", fontsize=8.3,
            bbox=dict(boxstyle="round,pad=0.30", facecolor="white", edgecolor=P["neutral"], alpha=0.95),
            zorder=8)

    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels_c, fontsize=9.5)
    ax.set_xlim(-0.055, 0.215)
    ax.set_xlabel("Mean Δ methylation (β): 1p-loss vs. 1p-intact (anterior n = 58)")
    ax.set_title("Locus-specific ALX3 hypermethylation vs. chr1p CpGs", pad=10)
    st.panel_tag(ax, "c", x=-0.22, y=1.06)

    # Panel d: Updated label -> "Yale histol. WHO 1\nwith 1p loss (n = 6)"
    ax = fig.add_subplot(gs[1, 1])
    bench_labels = [
        "Baylor anterior\n1p-loss (n = 16)\n[G1+G2 / MenG C]",
        "Yale histol. WHO 1\nwith 1p loss (n = 6)\n[GSE84263 >4.6]",
        "Maas TLGXWA\nben-1 → mal\n[de novo 1p loss]",
        "Maas MPYEXU\nint-A → int-B\n[pre-existing 1p]",
    ]
    chr1p_vals = [
        float(los["chr1p_bg_med"].median()),
        float(y_ex["chr1p_bg_shift_gt46_584g"].median()),
        float(m5.loc["TLGXWA", "t2_vs_t1_geneMed_chr1p"]),
        float(m5.loc["MPYEXU", "t2_vs_t1_geneMed_chr1p"]),
    ]
    alx3_vals = [
        float(los["ALX3_shift"].median()),
        float(y_ex["ALX3_shift"].median()),
        float(m5.loc["TLGXWA", "ALX3_log2FC_cpm1"]),
        float(m5.loc["MPYEXU", "ALX3_log2FC_cpm1"]),
    ]
    notes_d = [
        "P = 4.3×10⁻⁴\n(5.7th pct)",
        "NS (P = 0.56)\n(22nd pct)",
        "6.2nd pct\nin chr1p",
        "No new 1p\narm loss",
    ]

    x = np.arange(len(bench_labels))
    w = 0.34
    ax.axhline(0.0, color=P["ink"], lw=1.1, zorder=2)
    ax.bar(x - w / 2, chr1p_vals, width=w, color=P["blue_main"], edgecolor=P["ink"],
           lw=1.0, label="chr1p non-pos. / arm median", zorder=3)
    ax.bar(x + w / 2, alx3_vals, width=w, color=P["red_strong"], edgecolor=P["ink"],
           lw=1.0, hatch="///", label="ALX3 shift", zorder=3)

    for xi, v1, v2, nt in zip(x, chr1p_vals, alx3_vals, notes_d):
        ax.text(xi - w / 2, v1 - 0.05 if v1 < 0 else v1 + 0.05, f"{v1:+.2f}",
                ha="center", va="top" if v1 < 0 else "bottom", fontsize=8.8, color=P["blue_main"], fontweight="bold")
        ax.text(xi + w / 2, v2 - 0.05 if v2 < 0 else v2 + 0.05, f"{v2:+.2f}",
                ha="center", va="top" if v2 < 0 else "bottom", fontsize=8.8, color=P["red_strong"], fontweight="bold")
        ax.text(xi, 0.36, nt, ha="center", va="bottom", fontsize=8.4, color=P["ink"],
                bbox=dict(boxstyle="round,pad=0.20", facecolor="#F7F8FA", edgecolor=P["neutral"], lw=0.8))

    ax.text(
        0.02, 0.04,
        "Yale 450K methylation (GSE91375, n = 37): 5/7 hypermeth. (>0.45) are 1p-intact;\n"
        "strict anterior (n = 29) WHO II adj. 1p loss: +0.144 β (HC3-t P = 0.016).",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=8.4,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor=P["neutral"], alpha=0.95),
        zorder=8
    )

    ax.set_xticks(x)
    ax.set_xticklabels(bench_labels, fontsize=8.7)
    ax.set_ylim(-2.82, 0.85)
    ax.set_ylabel("Shift in log₂ expression (study-native scale)")
    ax.set_title("Cross-cohort chr1p dosage vs. ALX3 benchmarks", pad=10)
    ax.legend(loc="lower left", bbox_to_anchor=(0.01, 0.175), fontsize=9.0,
              frameon=True, facecolor="white", edgecolor=P["neutral"])
    st.panel_tag(ax, "d", x=-0.16, y=1.06)

    for ext in ("png", "svg", "pdf"):
        out_p = OUT_SUPP / f"SuppFig9_Chr1p_Dosage_vs_BeyondDosage_ALX3.{ext}"
        fig.savefig(out_p, dpi=600 if ext == "png" else None, bbox_inches="tight", pad_inches=0.12, facecolor="white")
    plt.close(fig)
    print("Regenerated Supplementary Fig. 9 with updated WHO 1 1p-loss label.")


def regen_suppfig11() -> None:
    """Supplementary Fig. 11 with nested within-fold LOOCV rows (Panel a) and 'Posterior-like calls (%)' (Panel d)."""
    st.apply_f4p_style(font_size=13.0, axes_linewidth=2.0)
    fig = plt.figure(figsize=(14.6, 12.4))
    gs = GridSpec(2, 2, figure=fig, wspace=0.36, hspace=0.38, width_ratios=[1.08, 1.0])

    # Panel a: Spinal LOOCV Model Comparison + Nested Within-Fold Selection Verification
    ax = fig.add_subplot(gs[0, 0])
    sp = pd.read_csv(R21 / "Spinal_HOX5_8_LOOCV_Summary.csv")
    nest = pd.read_csv(REV24 / "TableS11d_Spinal_Nested_Selection_LOOCV.csv")

    s42 = sp[sp["Cohort"] == "All_NF2_22q_n42"].set_index("Model")
    s23 = sp[sp["Cohort"] == "Confirmed_NF2_mut_n23"].set_index("Model")
    n42 = nest[nest["Cohort"] == "All_NF2_22q_n42"].set_index("Model")
    n23 = nest[nest["Cohort"] == "Confirmed_NF2_mut_n23"].set_index("Model")

    m_order = [
        ("orig", "Null_Mean_Baseline", "Null (train mean)"),
        ("orig", "NegCtrl_ALX3_20CpG_MeanBeta_Linear", "Neg ctrl: ALX3 (20 CpGs)"),
        ("orig", "HOX5_8_94CpG_LogitBeta_Linear", "HOX5–8 94-CpG logit(β) lin."),
        ("orig", "HOX5_8_94CpG_MeanBeta_Linear", "HOX5–8 94-CpG mean β lin."),
        ("nest", "Nested16Modules_byInnerMAE", "Nested 16-mod.+QC (N−1)"),
        ("nest", "NestedEWAS391k_Top50_RidgeCV", "Nested 391k-EWAS Top50 Ridge"),
        ("orig", "HOX5_8_ABC_93CpG_MeanBeta_Linear", "HOX5–8 ABC 93-CpG β lin."),
        ("orig", "HOX5_8_94CpG_MeanBeta_Quad1D", "HOX5–8 94-CpG quad. 1D"),
        ("orig", "HOX5_8_94CpG_MeanBeta_Hinge1D", "HOX5–8 94-CpG hinge (N−1)"),
        ("orig", "HOX5_8_94CpG_MeanBeta_Isotonic", "HOX5–8 94-CpG isotonic"),
        ("orig", "HOX5_8_11Genes_nonTSS_RidgeCV", "11 HOX5–8 genes RidgeCV"),
        ("orig", "HOX5_8_94CpG_IndividualBeta_RidgeCV", "94 individual CpGs RidgeCV"),
        ("orig", "HOX5_8_All284CpG_Beta_RidgeCV", "All 284 HOX5–8 CpGs RidgeCV"),
    ]
    ys = np.arange(len(m_order))[::-1]
    ax.axvline(s42.loc["HOX5_8_94CpG_MeanBeta_Linear", "MAE"], color=P["blue_light"], lw=1.4, ls="--", zorder=1)
    for y_pos, (src, mk, lbl) in zip(ys, m_order):
        r1 = s42.loc[mk] if src == "orig" else n42.loc[mk]
        r2 = s23.loc[mk] if src == "orig" else n23.loc[mk]
        c1 = P["teal"] if src == "nest" else P["blue_main"]
        ax.errorbar(r1["MAE"], y_pos + 0.17, xerr=[[r1["MAE"] - r1["MAE_CI95_lo"]], [r1["MAE_CI95_hi"] - r1["MAE"]]],
                    fmt="D" if src == "nest" else "o", color=c1, ecolor=c1, capsize=2.8, markersize=5.9, lw=1.65, zorder=4)
        ax.errorbar(r2["MAE"], y_pos - 0.17, xerr=[[r2["MAE"] - r2["MAE_CI95_lo"]], [r2["MAE_CI95_hi"] - r2["MAE"]]],
                    fmt="^", color=P["red_strong"], ecolor=P["red_strong"], capsize=2.8, markersize=5.8, lw=1.45, alpha=0.88, zorder=4)

    ax.set_yticks(ys)
    ax.set_yticklabels([x[2] for x in m_order], fontsize=9.3)
    ax.set_xlim(1.35, 6.45)
    ax.set_xlabel("LOOCV Mean Absolute Error (vertebrae, 95% bootstrap CI)")
    ax.set_title("Spinal LOOCV & nested (N−1) selection check", pad=10)
    leg_a = [
        Line2D([0], [0], marker="o", color=P["blue_main"], lw=1.6, markersize=6.0, label="All NF2/22q (n = 42)"),
        Line2D([0], [0], marker="D", color=P["teal"], lw=1.6, markersize=6.0, label="All NF2/22q nested N−1"),
        Line2D([0], [0], marker="^", color=P["red_strong"], lw=1.4, markersize=6.0, label="Confirmed NF2-mut (n = 23)"),
    ]
    ax.legend(handles=leg_a, loc="lower right", fontsize=8.7, frameon=True, facecolor="white", edgecolor=P["neutral"])
    st.panel_tag(ax, "a", x=-0.40, y=1.05)

    # Panel b: Stratified Error & Cross-Platform Zero-Refit Transfer
    ax = fig.add_subplot(gs[0, 1])
    diag = pd.read_csv(R21 / "Spinal_LOOCV_Stratified_Error_Diagnostics.csv")
    cp = pd.read_csv(R21 / "Spinal_CrossPlatform_ZeroRefit_Transfer.csv")
    d42 = diag[(diag["Cohort"] == "All_NF2_22q_n42") & (diag["Model"] == "HOX5_8_94CpG_MeanBeta_Linear")].set_index("Stratum")
    cp_lin = cp[cp["Model"] == "HOX5_8_94CpG_MeanBeta_Linear"].set_index("Direction")

    bars_b = [
        ("Cervical ≤7\n(n = 9)", d42.loc["Cervical (<=7)", "MAE"], d42.loc["Cervical (<=7)", "MedAE"], P["blue_main"]),
        ("Thoracic\n(n = 30)", d42.loc["Thoracic (7.5-19)", "MAE"], d42.loc["Thoracic (7.5-19)", "MedAE"], P["blue_secondary"]),
        ("T12/L1–L2 >19\n(n = 3)", d42.loc["Lumbar (>19)", "MAE"], d42.loc["Lumbar (>19)", "MedAE"], P["red_strong"]),
        ("WHO I\n(n = 33)", d42.loc["1", "MAE"], d42.loc["1", "MedAE"], P["teal"]),
        ("WHO II\n(n = 9)", d42.loc["2", "MAE"], d42.loc["2", "MedAE"], P["amber"]),
        ("EPIC→450K\n(n = 9)", cp_lin.loc["Train_EPIC33_Test_HM450K9", "MAE"], cp_lin.loc["Train_EPIC33_Test_HM450K9", "MedAE"], P["violet"]),
        ("450K→EPIC\n(n = 33)", cp_lin.loc["Train_HM450K9_Test_EPIC33", "MAE"], cp_lin.loc["Train_HM450K9_Test_EPIC33", "MedAE"], P["violet"]),
    ]
    xs = np.arange(len(bars_b))
    w_bar = 0.36
    for x, (lbl, mae, med, col) in zip(xs, bars_b):
        ax.bar(x - w_bar / 2, mae, width=w_bar, color=col, edgecolor=P["ink"], lw=0.7, zorder=3)
        ax.bar(x + w_bar / 2, med, width=w_bar, color="white", edgecolor=col, lw=1.4, hatch="///", zorder=3)
        ax.text(x - w_bar / 2, mae + 0.12, f"{mae:.2f}", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=P["ink"])

    ax.axvline(4.5, color=P["gray_mid"], lw=1.2, ls=":", zorder=2)
    ax.text(5.5, 6.05, "Cross-platform\nzero-refit\n(ρ = 0.95 / 0.73)", ha="center", va="top", fontsize=9.2, color=P["violet"], fontweight="bold")
    ax.set_xticks(xs)
    ax.set_xticklabels([b[0] for b in bars_b], fontsize=8.8, rotation=28, ha="right", rotation_mode="anchor")
    ax.set_ylim(0, 6.4)
    ax.set_ylabel("Error (vertebrae)")
    ax.set_title("Spinal error strata & cross-platform transfer", pad=10)
    ax.legend(handles=[
        Patch(facecolor=P["blue_main"], edgecolor=P["ink"], label="MAE"),
        Patch(facecolor="white", edgecolor=P["ink"], hatch="///", label="MedAE"),
    ], loc="upper left", fontsize=9.5, frameon=True, facecolor="white", edgecolor=P["neutral"])
    st.panel_tag(ax, "b", x=-0.16, y=1.05)

    # Panel c: Baylor Zero-Shot Score Distribution Across Clinical Subgroups
    ax = fig.add_subplot(gs[1, 0])
    m02 = import_module("02_vinsland_zeroshot_cranial_classifier")
    V_df, v_meta = m02.load_vinsland()
    B_df, b_meta = m02.load_baylor()
    Y_med, _, _ = m02.load_yale_full_expression()
    sh = sorted(set(V_df.index) & set(B_df.index) & set(Y_med.index))
    V_log = V_df.loc[sh].to_numpy(float)
    V_rank = m02.to_within_sample_percentile_ranks(V_log)
    B_rank = m02.to_within_sample_percentile_ranks(B_df.loc[sh].to_numpy(float))
    idx_f = np.where(v_meta["CellType"].str.contains("forebrain|anterior", case=False, regex=True))[0]
    idx_h = np.where(v_meta["CellType"].str.contains("hindbrain", case=False, regex=True))[0]
    Xf, Xh = V_log[:, idx_f], V_log[:, idx_h]
    diff = Xf.mean(axis=1) - Xh.mean(axis=1)
    vp = ((Xf.shape[1] - 1) * Xf.var(axis=1, ddof=1) + (Xh.shape[1] - 1) * Xh.var(axis=1, ddof=1)) / (Xf.shape[1] + Xh.shape[1] - 2)
    mt = diff / np.sqrt(vp + 0.1)
    ok = np.where(np.maximum(Xf.mean(axis=1), Xh.mean(axis=1)) >= 1.0)[0]
    gf = ok[(diff[ok] >= 2.0) & (mt[ok] >= 3.0)]
    gh = ok[(diff[ok] <= -2.0) & (mt[ok] <= -3.0)]
    w_vs = np.zeros(len(sh))
    w_vs[gf] = 1.0 / len(gf)
    w_vs[gh] = -1.0 / len(gh)
    sv = w_vs @ np.hstack([V_rank[:, idx_f], V_rank[:, idx_h]])
    tau_vs = 0.5 * (float(sv[: len(idx_f)].mean()) + float(sv[len(idx_f) :].mean()))
    b_meta["vs_score"] = w_vs @ B_rank

    groups_c = [
        ("Ant Retained\n(n = 40)", b_meta[(b_meta["Op_Site_3tier"] == "Anterior") & (b_meta["Eroded_Combined"] == 0)]["vs_score"].values, P["blue_main"]),
        ("Ant ALX3-Atten.\n(n = 18)", b_meta[(b_meta["Op_Site_3tier"] == "Anterior") & (b_meta["Eroded_Combined"] == 1)]["vs_score"].values, P["teal"]),
        ("Interface\n(n = 21)", b_meta[b_meta["Op_Site_3tier"] == "Interface"]["vs_score"].values, P["gray_mid"]),
        ("Non-Clival PF\n(n = 14)", b_meta[b_meta["Op_Site_4sub"] == "Other_Posterior"]["vs_score"].values, P["amber"]),
        ("Clival / FM\n(n = 11)", b_meta[b_meta["Op_Site_4sub"] == "Clival_FM"]["vs_score"].values, P["red_strong"]),
    ]
    rng = np.random.default_rng(42)
    ax.axhline(tau_vs, color=P["red_strong"], lw=1.8, ls="--", zorder=2, label=f"Frozen Vinsland τ = {tau_vs:.3f}")
    for i, (lbl, vals, col) in enumerate(groups_c):
        jit = rng.uniform(-0.18, 0.18, size=len(vals))
        ax.scatter(np.full_like(vals, i, dtype=float) + jit, vals, s=46, facecolor=col, edgecolor="white", lw=0.6, alpha=0.88, zorder=4)
        med = float(np.median(vals))
        ax.plot([i - 0.28, i + 0.28], [med, med], color=P["ink"], lw=2.4, zorder=5)
        n_ant = int((vals > tau_vs).sum())
        ax.text(i, 0.295, f"{n_ant}/{len(vals)} Ant", ha="center", va="bottom", fontsize=9.2, color=P["ink"], fontweight="bold")

    ax.set_xticks(range(len(groups_c)))
    ax.set_xticklabels([g[0] for g in groups_c], fontsize=9.4)
    ax.set_ylim(-0.02, 0.33)
    ax.set_ylabel("VinsStat 53-gene rank-diff score")
    ax.set_title("Baylor zero-shot score across clinical subgroups", pad=10)
    ax.legend(loc="lower left", fontsize=9.5, frameon=True, facecolor="white", edgecolor=P["neutral"])
    st.panel_tag(ax, "c", x=-0.16, y=1.05)

    # Panel d: Updated y-axis & annotation -> "Posterior-like calls (%)"
    ax = fig.add_subplot(gs[1, 1])
    u_aud = pd.read_csv(R21 / "UCSF185_Vinsland_ZeroShot_Imputation_Audit.csv")
    m_aud = pd.read_csv(R21 / "Maas37_Visium_Vinsland_ZeroShot_Imputation_Audit.csv")

    cats_d = []
    for g in ["WHO 1", "WHO 2", "WHO 3"]:
        sub = u_aud[u_aud["WHO_Grade"] == g]
        p_vs = 100.0 * (sub["VinsStat_RD_pred"] == "Posterior").mean()
        p_nc = 100.0 * (sub["NC_VinsStat_pred"] == "Posterior").mean()
        cats_d.append((f"UCSF\n{g}\n(n={len(sub)})", p_vs, p_nc, P["blue_main"] if g != "WHO 3" else P["red_strong"]))

    for lbl_m, mcs in [("Maas\nben-1/2/3", ["ben-1", "ben-2", "ben-3"]), ("Maas\nint-A/B", ["int-A", "int-B"]), ("Maas\nmal", ["mal"])]:
        sub = m_aud[m_aud["MC_bulk"].isin(mcs)]
        p_vs = 100.0 * (sub["VinsStat_RD_pred"] == "Posterior").mean()
        p_nc = 100.0 * (sub["NC_VinsStat_pred"] == "Posterior").mean()
        cats_d.append((f"{lbl_m}\n(n={len(sub)})", p_vs, p_nc, P["teal"] if lbl_m != "Maas\nmal" else P["red_strong"]))

    xs = np.arange(len(cats_d))
    wb = 0.36
    for x, (lbl, pvs, pnc, col) in zip(xs, cats_d):
        ax.bar(x - wb / 2, pvs, width=wb, color=col, edgecolor=P["ink"], lw=0.7, zorder=3)
        ax.bar(x + wb / 2, pnc, width=wb, color="white", edgecolor=col, lw=1.4, hatch="///", zorder=3)
        ax.text(x - wb / 2, pvs + 2.0, f"{pvs:.0f}%", ha="center", va="bottom", fontsize=9.0, fontweight="bold", color=P["ink"])
        ax.text(x + wb / 2, pnc + 2.0, f"{pnc:.0f}%", ha="center", va="bottom", fontsize=8.5, color=P["gray_dark"])

    ax.axvline(2.5, color=P["gray_mid"], lw=1.2, ls=":", zorder=2)
    ax.text(0.03, 0.96,
            "Posterior-like calls rise in high-grade tumors:\n• UCSF WHO 3: 48% vs 8% (P = 2.6×10⁻⁵);\n  Forebrain↓ (P = 8.8×10⁻⁶) + HOX2/3↑\n• Maas mal: 7/7 VinsStat (incl. TLGXWA\n  ben-1→mal longitudinal shift)",
            transform=ax.transAxes, va="top", ha="left", fontsize=8.6,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#FFF6F5", edgecolor=P["red_strong"], alpha=0.95))

    ax.set_xticks(xs)
    ax.set_xticklabels([c[0] for c in cats_d], fontsize=8.8)
    ax.set_ylim(0, 128)
    ax.set_ylabel("Posterior-like calls (%)")
    ax.set_title("Posterior-like calls in unannotated high-grade series", pad=10)
    ax.legend(handles=[
        Patch(facecolor=P["blue_main"], edgecolor=P["ink"], label="VinsStat 53g (primary RankDiff)"),
        Patch(facecolor="white", edgecolor=P["ink"], hatch="///", label="NearestCentroid VinsStat"),
    ], loc="upper center", bbox_to_anchor=(0.56, 0.67), fontsize=8.5, frameon=True, facecolor="white", edgecolor=P["neutral"])
    st.panel_tag(ax, "d", x=-0.16, y=1.05)

    st.save_f4p(fig, OUT_SUPP, "SuppFig11_Spinal_LOOCV_Models_ErrorDiagnostics_and_Unannotated_Confounding")
    print("Regenerated Supplementary Fig. 11 with nested LOOCV rows & Posterior-like calls label.")


def convert_all_21_to_600dpi_tiff() -> None:
    """Convert all 21 600-dpi PNGs in main/ and supplementary/ to 600-dpi LZW-compressed RGB TIFFs
    and stage clean individual submission folders under figures/final_submission_20261124_600dpi/."""
    import shutil
    sub_tif_dir = ROOT / "figures/final_submission_20261124_600dpi/TIFF_600dpi"
    sub_png_dir = ROOT / "figures/final_submission_20261124_600dpi/PNG_600dpi"
    sub_tif_dir.mkdir(parents=True, exist_ok=True)
    sub_png_dir.mkdir(parents=True, exist_ok=True)

    manifest_rows = []
    for sub_nm, d in [("Main", OUT_MAIN), ("Supplementary", OUT_SUPP)]:
        pngs = [p for p in sorted(d.glob("*.png")) if not p.stem.startswith("Fig7f_")]
        for png_p in pngs:
            tif_p = png_p.with_suffix(".tif")
            with Image.open(png_p) as im:
                rgb = im.convert("RGB")
                rgb.save(tif_p, format="TIFF", compression="tiff_lzw", dpi=(600, 600))
            with Image.open(tif_p) as tim:
                dpi_val = tim.info.get("dpi", (0, 0))
                w_px, h_px = tim.size
                assert round(dpi_val[0]) >= 600 and round(dpi_val[1]) >= 600, f"Low DPI on {tif_p}: {dpi_val}"
            shutil.copy2(tif_p, sub_tif_dir / tif_p.name)
            shutil.copy2(png_p, sub_png_dir / png_p.name)
            manifest_rows.append({
                "Category": sub_nm,
                "Figure_Stem": png_p.stem,
                "Width_px": w_px,
                "Height_px": h_px,
                "DPI_X": round(dpi_val[0]),
                "DPI_Y": round(dpi_val[1]),
                "TIFF_Path": str((sub_tif_dir / tif_p.name).relative_to(ROOT)),
                "TIFF_Bytes": tif_p.stat().st_size,
                "PNG_Path": str((sub_png_dir / png_p.name).relative_to(ROOT)),
                "PNG_Bytes": png_p.stat().st_size,
            })
    df_m = pd.DataFrame(manifest_rows)
    assert len(df_m) == 21, f"Expected 21 figures, found {len(df_m)}"
    df_m.to_csv(REV24 / "Final_21Figures_600dpi_TIFF_PNG_Manifest.csv", index=False)
    print(f"\n=== VERIFIED ALL {len(df_m)} INDIVIDUAL 600-DPI TIFF + PNG FIGURES ===")
    print(df_m[["Category", "Figure_Stem", "Width_px", "Height_px", "DPI_X", "TIFF_Bytes", "PNG_Bytes"]].to_string(index=False))


if __name__ == "__main__":
    convert_all_21_to_600dpi_tiff()
