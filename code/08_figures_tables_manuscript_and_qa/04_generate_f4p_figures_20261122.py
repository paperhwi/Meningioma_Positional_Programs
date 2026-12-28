"""
Revision 2026-11-21 — Module 4:
Generate 3 NEW ChenLiu-1996 / figures4papers publication-grade 600-dpi figures
matching f4p_style_v3.py identically, and assemble complete figures/revision_20261121_f4p/
directory containing all 8 Main Figures + 11 Supplementary Figures:
  - Main Fig. 8: Spinal HOX5-8 LOOCV vertebral recovery & Vinsland zero-shot cranial transfer
  - Supplementary Fig. 10: Spinal LOOCV model comparisons, stratified/cross-platform errors,
    Vinsland score/sensitivity diagnostics, and UCSF/Maas high-grade imputation confounding
  - Supplementary Fig. 11: Exploratory Yale & Baylor subsite trajectory revealing the
    decoupled two-step boundary (ALX3 loss vs caudal HOXB1-4 activation)
"""
from __future__ import annotations

import shutil
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_curve

warnings.filterwarnings("ignore")
sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
sys.path.insert(0, str(ROOT / "scripts/revision_20261120_v3"))
import f4p_style_v3 as st  # noqa: E402

import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

P = st.PALETTE
R21 = ROOT / "results/revision_20261121"
SRC_FIGS = ROOT / "figures/revision_20261120_v3_f4p"
OUT_BASE = ROOT / "figures/revision_20261122_f4p"
OUT_MAIN = OUT_BASE / "main"
OUT_SUPP = OUT_BASE / "supplementary"
for d in (OUT_MAIN, OUT_SUPP):
    d.mkdir(parents=True, exist_ok=True)


def sync_existing_v3_figures() -> None:
    """Copy audited v3 Main Figs 1-7 and Supp Figs 1-9 intact into revision_20261121_f4p."""
    for sub_name, dst in (("main", OUT_MAIN), ("supplementary", OUT_SUPP)):
        src = SRC_FIGS / sub_name
        for fp in src.glob("*.*"):
            if fp.suffix.lower() in (".png", ".pdf", ".svg"):
                target = dst / fp.name
                if not target.exists():
                    shutil.copy2(fp, target)
    print(f"Synced existing v3 figures into {OUT_BASE}", flush=True)


def make_fig8() -> None:
    """Main Fig. 8: Forward molecular recovery of axial position (Spinal LOOCV + Vinsland Zero-Shot)."""
    st.apply_f4p_style(font_size=13.5, axes_linewidth=2.0)
    fig = plt.figure(figsize=(14.4, 12.2))
    gs = GridSpec(2, 2, figure=fig, wspace=0.34, hspace=0.38, width_ratios=[1.02, 1.0], height_ratios=[1.0, 1.08])

    # ------------------------------------------------------------------
    # Panel a: Spinal HOX5-8 LOOCV Observed vs Predicted Vertebral Level
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 0])
    p42 = pd.read_csv(R21 / "Spinal_LOOCV_Predictions_All_NF2_22q_n42.csv")
    sp_sum = pd.read_csv(R21 / "Spinal_HOX5_8_LOOCV_Summary.csv")
    r42 = sp_sum[(sp_sum["Cohort"] == "All_NF2_22q_n42") & (sp_sum["Model"] == "HOX5_8_94CpG_MeanBeta_Linear")].iloc[0]
    r23 = sp_sum[(sp_sum["Cohort"] == "Confirmed_NF2_mut_n23") & (sp_sum["Model"] == "HOX5_8_94CpG_MeanBeta_Linear")].iloc[0]

    y_true = p42["vertebra"].to_numpy()
    y_pred = p42["pred_HOX5_8_94CpG_MeanBeta_Linear"].to_numpy()
    is_nf2 = (p42["nf2_mut"].astype(str).str.lower() == "yes").to_numpy()

    xs = np.linspace(-0.5, 22.5, 100)
    ax.fill_between(xs, xs - 3.0, xs + 3.0, color=P["blue_light"], alpha=0.32, zorder=1, label="±3 vertebrae band")
    ax.plot(xs, xs, "--", color=P["gray_dark"], lw=1.8, zorder=2, label="Identity (y = x)")
    ax.axvline(7.25, color=P["neutral"], lw=1.2, ls=":", zorder=1)
    ax.axvline(19.25, color=P["neutral"], lw=1.2, ls=":", zorder=1)

    ax.scatter(y_true[~is_nf2], y_pred[~is_nf2], s=72, marker="^", facecolor=P["gray_mid"], edgecolor="white", lw=0.8, alpha=0.92, zorder=4, label="22q loss only (n = 19)")
    ax.scatter(y_true[is_nf2], y_pred[is_nf2], s=78, marker="o", facecolor=P["blue_main"], edgecolor="white", lw=0.9, alpha=0.95, zorder=5, label="Confirmed NF2-mut (n = 23)")

    # Highlight lumbar plateau (v > 19)
    lumb = y_true > 19.0
    ax.scatter(y_true[lumb], y_pred[lumb], s=140, facecolors="none", edgecolors=P["red_strong"], lw=1.8, zorder=6)
    ax.annotate("Lumbar plateau\n(n = 3; bias −4.9)", xy=(20.2, 14.5), xytext=(14.4, 5.0),
                fontsize=10.5, color=P["red_strong"], fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=P["red_strong"], lw=1.4))

    ax.text(3.6, 21.4, "Cervical", ha="center", va="top", fontsize=10.5, color=P["gray_dark"])
    ax.text(13.2, 21.4, "Thoracic", ha="center", va="top", fontsize=10.5, color=P["gray_dark"])
    ax.text(20.9, 21.4, "L", ha="center", va="top", fontsize=10.5, color=P["gray_dark"])

    txt_a = (
        f"NF2/22q (n = 42): MAE = {r42['MAE']:.2f} v (95% CI {r42['MAE_CI95_lo']:.2f}–{r42['MAE_CI95_hi']:.2f})\n"
        f"  MedAE = {r42['MedAE']:.2f}, R² = {r42['OOF_R2']:.3f}, perm P = 2.0×10⁻⁴\n"
        f"NF2-mut (n = 23): MAE = {r23['MAE']:.2f} v (95% CI {r23['MAE_CI95_lo']:.2f}–{r23['MAE_CI95_hi']:.2f})\n"
        f"Cerv vs TL: 92.9% acc (AUC = 0.987); Null MAE = 4.59"
    )
    ax.text(0.03, 0.96, txt_a, transform=ax.transAxes, va="top", ha="left", fontsize=9.8,
            bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=P["neutral"], alpha=0.92))

    ax.set_xlim(-0.5, 22.3)
    ax.set_ylim(-0.5, 22.3)
    ax.set_xlabel("Observed vertebral level from skull base")
    ax.set_ylabel("LOOCV predicted level (HOX5–8 β only)")
    ax.set_title("Spinal HOX5–8 methylation LOOCV recovery", pad=10)
    ax.legend(loc="lower right", fontsize=9.8, frameon=True, facecolor="white", edgecolor=P["neutral"])
    st.panel_tag(ax, "a", x=-0.16, y=1.05)

    # ------------------------------------------------------------------
    # Panel b: Zero-Shot Vinsland -> Baylor & Yale ROC Curves
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 1])
    # Recompute exact VinsStat_FC2_t3 scores directly from frozen Vinsland gene weights
    sys.path.insert(0, str(ROOT / "scripts/revision_20261121"))
    from importlib import import_module
    m02 = import_module("02_vinsland_zeroshot_cranial_classifier")
    V_df, v_meta = m02.load_vinsland()
    B_df, b_meta = m02.load_baylor()
    Y_med, _, y_meta = m02.load_yale_full_expression()
    sh = sorted(set(V_df.index) & set(B_df.index) & set(Y_med.index))
    V_log = V_df.loc[sh].to_numpy(float)
    V_rank = m02.to_within_sample_percentile_ranks(V_log)
    B_rank = m02.to_within_sample_percentile_ranks(B_df.loc[sh].to_numpy(float))
    Y_rank = m02.to_within_sample_percentile_ranks(Y_med.loc[sh].to_numpy(float))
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

    b_sc = w_vs @ B_rank
    y_sc = w_vs @ Y_rank

    b_ap = b_meta["Op_Site_3tier"].isin(["Anterior", "Posterior"]).to_numpy()
    by_ap = (b_meta.loc[b_ap, "Op_Site_3tier"] == "Anterior").astype(int).to_numpy()
    b_nf2 = b_ap & (b_meta["Has_NF2_Mut"].fillna(0).astype(int) == 1).to_numpy()
    by_nf2 = (b_meta.loc[b_nf2, "Op_Site_3tier"] == "Anterior").astype(int).to_numpy()
    y_st = y_meta["region"].isin(["forebrain", "posterior_fossa"]).to_numpy()
    yy_st = (y_meta.loc[y_st, "region"] == "forebrain").astype(int).to_numpy()

    ax.plot([0, 1], [0, 1], "--", color=P["neutral"], lw=1.6, zorder=1)
    curves = [
        ("Yale microarray (49 vs 7)", yy_st, y_sc[y_st], P["red_strong"], "-", 2.6, "0.997 (0.983–1.000)"),
        ("Baylor RNA-seq all (58 vs 25)", by_ap, b_sc[b_ap], P["blue_main"], "-", 2.6, "0.907 (0.823–0.969)"),
        ("Baylor NF2-mut (19 vs 8)", by_nf2, b_sc[b_nf2], P["teal"], "--", 2.2, "0.809 (0.572–0.987)"),
    ]
    for lbl, yt, sc, col, ls, lw, auc_txt in curves:
        fpr, tpr, _ = roc_curve(yt, sc)
        ax.plot(fpr, tpr, ls=ls, color=col, lw=lw, label=f"{lbl}\n  AUROC = {auc_txt}", zorder=3)
        # Mark frozen Vinsland threshold operating point
        yp = (sc > tau_vs).astype(int)
        op_tpr = float(np.mean(yp[yt == 1] == 1))
        op_fpr = float(np.mean(yp[yt == 0] == 1))
        ax.scatter([op_fpr], [op_tpr], s=140, marker="*", facecolor=col, edgecolor="white", lw=0.8, zorder=6)

    ax.scatter([], [], s=110, marker="*", facecolor=P["ink"], edgecolor="white", label="Frozen Vinsland τ = 0.094 (zero refit)")
    ax.set_xlim(-0.03, 1.03)
    ax.set_ylim(-0.03, 1.05)
    ax.set_xlabel("False positive rate (1 − Posterior specificity)")
    ax.set_ylabel("True positive rate (Anterior sensitivity)")
    ax.set_title("Zero-shot fetal atlas → tumor ROC (VinsStat 53g)", pad=10)
    ax.legend(loc="lower right", fontsize=9.6, frameon=True, facecolor="white", edgecolor=P["neutral"], handlelength=2.0)
    st.panel_tag(ax, "b", x=-0.16, y=1.05)

    # ------------------------------------------------------------------
    # Panel c: Zero-Shot Operating Accuracy/BalAcc/Spec with 95% CIs + Ablation AUROC
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[1, 0])
    cmp_df = pd.read_csv(R21 / "Vinsland_ZeroShot_AllFormulations_Comparison.csv")
    abl_df = pd.read_csv(R21 / "Vinsland_V2_Ablation_Study.csv")
    abl_vs = abl_df[abl_df["Model"] == "VinsStat_FC2_t3"].set_index(["Ablation", "Cohort"])
    vs = cmp_df[(cmp_df["GeneSet"] == "VinsStat_FC2_t3") & (cmp_df["Rule"] == "RankDiff_VinsMid")].set_index("Cohort")
    t20 = cmp_df[(cmp_df["GeneSet"] == "Top20x2") & (cmp_df["Rule"] == "RankDiff_VinsMid")].set_index("Cohort")

    ab_alx_b = abl_vs.loc[("Drop_ALX3_only", "Baylor_All_58v25")]
    ab_1p_b = abl_vs.loc[("Drop_1p13_ALX3_UBL4B_SLC6A17", "Baylor_All_58v25")]
    ab_1p_y = abl_vs.loc[("Drop_1p13_ALX3_UBL4B_SLC6A17", "Yale_Strict_49v7")]

    items = [
        ("Baylor all (58v25): Acc", vs.loc["Baylor_All_58v25", "Accuracy"], vs.loc["Baylor_All_58v25", "Acc_CP95_lo"], vs.loc["Baylor_All_58v25", "Acc_CP95_hi"], P["blue_main"], "o"),
        ("Baylor all: BalAcc", vs.loc["Baylor_All_58v25", "Balanced_Acc"], vs.loc["Baylor_All_58v25", "BalAcc_Boot95_lo"], vs.loc["Baylor_All_58v25", "BalAcc_Boot95_hi"], P["blue_secondary"], "s"),
        ("Baylor all: Post Spec (14/25)", vs.loc["Baylor_All_58v25", "Specificity_Post"], vs.loc["Baylor_All_58v25", "Spec_CP95_lo"], vs.loc["Baylor_All_58v25", "Spec_CP95_hi"], P["teal"], "^"),
        ("Baylor Top20x2: Acc (74/83)", t20.loc["Baylor_All_58v25", "Accuracy"], t20.loc["Baylor_All_58v25", "Acc_CP95_lo"], t20.loc["Baylor_All_58v25", "Acc_CP95_hi"], P["amber"], "D"),
        ("Baylor NF2-mut Top20: Acc", t20.loc["Baylor_NF2mut_19v8", "Accuracy"], t20.loc["Baylor_NF2mut_19v8", "Acc_CP95_lo"], t20.loc["Baylor_NF2mut_19v8", "Acc_CP95_hi"], P["amber"], "D"),
        ("Yale strict (49v7): Acc", vs.loc["Yale_Strict_49v7", "Accuracy"], vs.loc["Yale_Strict_49v7", "Acc_CP95_lo"], vs.loc["Yale_Strict_49v7", "Acc_CP95_hi"], P["red_strong"], "o"),
        ("Yale strict: BalAcc", vs.loc["Yale_Strict_49v7", "Balanced_Acc"], vs.loc["Yale_Strict_49v7", "BalAcc_Boot95_lo"], vs.loc["Yale_Strict_49v7", "BalAcc_Boot95_hi"], P["red_strong"], "s"),
        ("Yale strict: Post Spec (7/7)", vs.loc["Yale_Strict_49v7", "Specificity_Post"], vs.loc["Yale_Strict_49v7", "Spec_CP95_lo"], vs.loc["Yale_Strict_49v7", "Spec_CP95_hi"], P["violet"], "^"),
        ("Ablation −ALX3: Baylor AUC", float(ab_alx_b["AUROC"]), float(ab_alx_b["AUROC_lo"]), float(ab_alx_b["AUROC_hi"]), P["gray_dark"], "o"),
        ("Ablation −ALX3/−UBL4B: Baylor", float(ab_1p_b["AUROC"]), float(ab_1p_b["AUROC_lo"]), float(ab_1p_b["AUROC_hi"]), P["gray_dark"], "s"),
        ("Ablation −ALX3/−UBL4B: Yale", float(ab_1p_y["AUROC"]), float(ab_1p_y["AUROC_lo"]), float(ab_1p_y["AUROC_hi"]), P["gray_dark"], "^"),
    ]
    ys = np.arange(len(items))[::-1]
    ax.axvline(0.5, color=P["neutral"], lw=1.4, ls="--", zorder=1)
    ax.axhline(2.5, color=P["neutral"], lw=1.0, ls=":", zorder=1)
    for y_pos, (lbl, est, lo, hi, col, mk) in zip(ys, items):
        ax.errorbar(est, y_pos, xerr=[[est - lo], [hi - est]], fmt=mk, color=col, ecolor=col,
                    elinewidth=2.0, capsize=4.0, markersize=7.5, markeredgecolor="white", markeredgewidth=0.6, zorder=4)
        ax.text(min(1.015, hi + 0.015), y_pos, f"{est:.3f}" if "AUC" in lbl or "Ablation" in lbl else f"{100*est:.1f}%",
                va="center", ha="left", fontsize=9.8, color=P["ink"])

    ax.set_yticks(ys)
    ax.set_yticklabels([x[0] for x in items], fontsize=10.2)
    ax.set_xlim(0.25, 1.19)
    ax.set_xticks([0.4, 0.6, 0.8, 1.0])
    ax.set_xlabel("Proportion / AUROC (95% Clopper–Pearson or bootstrap CI)")
    ax.set_title("Zero-shot accuracy, posterior recall & ablation", pad=10)
    st.panel_tag(ax, "c", x=-0.38, y=1.05)

    # ------------------------------------------------------------------
    # Panel d: Top Fetal Gene Contributions to Tumor Separation
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[1, 1])
    gc = pd.read_csv(R21 / "Vinsland_V2_VinsStat_FC2_t3_Gene_Contributions.csv")
    # Pick top 8 Forebrain-UP and top 6 Hindbrain-UP by Mean_PctGap
    top_f = gc[gc["Dir"] == "Forebrain_UP"].sort_values("Mean_PctGap", ascending=False).head(8)
    top_h = gc[gc["Dir"] == "Hindbrain_UP"].sort_values("Mean_PctGap", ascending=False).head(6)
    gplot = pd.concat([top_f, top_h], ignore_index=True)

    y_idx = np.arange(len(gplot))[::-1]
    h = 0.36
    for yp, row in zip(y_idx, gplot.itertuples()):
        is_f = row.Dir == "Forebrain_UP"
        c_b = P["blue_main"] if is_f else P["red_strong"]
        c_y = P["blue_light"] if is_f else P["red_2"]
        ax.barh(yp + h / 2, row.Baylor_PctGap, height=h, color=c_b, edgecolor=P["ink"], lw=0.6, zorder=3)
        ax.barh(yp - h / 2, row.Yale_PctGap, height=h, color=c_y, edgecolor=c_b, lw=0.8, hatch="///", zorder=3)

    ax.axhline(len(top_h) - 0.5, color=P["gray_mid"], lw=1.2, ls=":", zorder=2)
    ax.text(21.5, len(top_h) + 3.2, "Forebrain-UP\nin fetus", ha="right", va="center", fontsize=10.2, fontweight="bold", color=P["blue_main"])
    ax.text(21.5, len(top_h) - 3.2, "Hindbrain-UP\nin fetus", ha="right", va="center", fontsize=10.2, fontweight="bold", color=P["red_strong"])

    ax.set_yticks(y_idx)
    ax.set_yticklabels([f"$\\it{{{g}}}$" for g in gplot["Gene"]], fontsize=11.0)
    ax.set_xlim(0, 23.0)
    ax.set_xlabel("Share of realized tumor score gap (%)")
    ax.set_title("Top Vinsland genes driving tumor separation", pad=10)
    leg_d = [
        Patch(facecolor=P["blue_main"], edgecolor=P["ink"], label="Baylor RNA-seq (Forebrain-UP)"),
        Patch(facecolor=P["blue_light"], edgecolor=P["blue_main"], hatch="///", label="Yale array (Forebrain-UP)"),
        Patch(facecolor=P["red_strong"], edgecolor=P["ink"], label="Baylor RNA-seq (Hindbrain-UP)"),
        Patch(facecolor=P["red_2"], edgecolor=P["red_strong"], hatch="///", label="Yale array (Hindbrain-UP)"),
    ]
    ax.legend(handles=leg_d, loc="lower right", fontsize=8.8, frameon=True, facecolor="white", edgecolor=P["neutral"])
    st.panel_tag(ax, "d", x=-0.22, y=1.05)

    st.save_f4p(fig, OUT_MAIN, "Fig8_Forward_Positional_Recovery_Spinal_LOOCV_and_Vinsland_ZeroShot")


def make_suppfig10() -> None:
    """Supplementary Fig. 10: Spinal LOOCV model comparison, error diagnostics, zero-shot distributions & UCSF/Maas confounding."""
    st.apply_f4p_style(font_size=13.0, axes_linewidth=2.0)
    fig = plt.figure(figsize=(14.4, 12.2))
    gs = GridSpec(2, 2, figure=fig, wspace=0.35, hspace=0.38, width_ratios=[1.05, 1.0])

    # ------------------------------------------------------------------
    # Panel a: Spinal LOOCV Model Comparison (All n=42 vs NF2-mut n=23)
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 0])
    sp = pd.read_csv(R21 / "Spinal_HOX5_8_LOOCV_Summary.csv")
    m_order = [
        ("Null_Mean_Baseline", "Null (train mean)"),
        ("NegCtrl_ALX3_20CpG_MeanBeta_Linear", "Neg ctrl: ALX3 (20 CpGs)"),
        ("HOX5_8_94CpG_LogitBeta_Linear", "HOX5–8 94-CpG logit(β) lin."),
        ("HOX5_8_94CpG_MeanBeta_Linear", "HOX5–8 94-CpG mean β lin."),
        ("HOX5_8_ABC_93CpG_MeanBeta_Linear", "HOX5–8 ABC 93-CpG β lin."),
        ("HOX5_8_94CpG_MeanBeta_Quad1D", "HOX5–8 94-CpG quad. 1D"),
        ("HOX5_8_94CpG_MeanBeta_Hinge1D", "HOX5–8 94-CpG hinge 1D"),
        ("HOX5_8_94CpG_MeanBeta_Isotonic", "HOX5–8 94-CpG isotonic"),
        ("HOX5_8_11Genes_nonTSS_RidgeCV", "11 HOX5–8 genes RidgeCV"),
        ("HOX5_8_94CpG_IndividualBeta_RidgeCV", "94 individual CpGs RidgeCV"),
        ("HOX5_8_94CpG_IndividualBeta_ElasticNetCV", "94 individual CpGs ENetCV"),
        ("HOX5_8_All284CpG_Beta_RidgeCV", "All 284 HOX5–8 CpGs RidgeCV"),
    ]
    s42 = sp[sp["Cohort"] == "All_NF2_22q_n42"].set_index("Model")
    s23 = sp[sp["Cohort"] == "Confirmed_NF2_mut_n23"].set_index("Model")
    ys = np.arange(len(m_order))[::-1]
    ax.axvline(s42.loc["HOX5_8_94CpG_MeanBeta_Linear", "MAE"], color=P["blue_light"], lw=1.4, ls="--", zorder=1)
    for y_pos, (mk, lbl) in zip(ys, m_order):
        r1 = s42.loc[mk]
        r2 = s23.loc[mk]
        ax.errorbar(r1["MAE"], y_pos + 0.16, xerr=[[r1["MAE"] - r1["MAE_CI95_lo"]], [r1["MAE_CI95_hi"] - r1["MAE"]]],
                    fmt="o", color=P["blue_main"], ecolor=P["blue_main"], capsize=3.0, markersize=6.2, lw=1.7, zorder=4)
        ax.errorbar(r2["MAE"], y_pos - 0.16, xerr=[[r2["MAE"] - r2["MAE_CI95_lo"]], [r2["MAE_CI95_hi"] - r2["MAE"]]],
                    fmt="^", color=P["red_strong"], ecolor=P["red_strong"], capsize=3.0, markersize=6.2, lw=1.5, alpha=0.88, zorder=4)

    ax.set_yticks(ys)
    ax.set_yticklabels([x[1] for x in m_order], fontsize=9.8)
    ax.set_xlim(1.5, 6.45)
    ax.set_xlabel("LOOCV Mean Absolute Error (vertebrae, 95% bootstrap CI)")
    ax.set_title("Spinal LOOCV model comparison (molecular only)", pad=10)
    leg_a = [
        Line2D([0], [0], marker="o", color=P["blue_main"], lw=1.7, markersize=6.5, label="All NF2/22q (n = 42)"),
        Line2D([0], [0], marker="^", color=P["red_strong"], lw=1.5, markersize=6.5, label="Confirmed NF2-mut (n = 23)"),
    ]
    ax.legend(handles=leg_a, loc="lower right", fontsize=9.2, frameon=True, facecolor="white", edgecolor=P["neutral"])
    st.panel_tag(ax, "a", x=-0.38, y=1.05)

    # ------------------------------------------------------------------
    # Panel b: Stratified Error & Cross-Platform Zero-Refit Transfer
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 1])
    diag = pd.read_csv(R21 / "Spinal_LOOCV_Stratified_Error_Diagnostics.csv")
    cp = pd.read_csv(R21 / "Spinal_CrossPlatform_ZeroRefit_Transfer.csv")
    d42 = diag[(diag["Cohort"] == "All_NF2_22q_n42") & (diag["Model"] == "HOX5_8_94CpG_MeanBeta_Linear")].set_index("Stratum")
    cp_lin = cp[cp["Model"] == "HOX5_8_94CpG_MeanBeta_Linear"].set_index("Direction")

    bars_b = [
        ("Cervical ≤7\n(n = 9)", d42.loc["Cervical (<=7)", "MAE"], d42.loc["Cervical (<=7)", "MedAE"], P["blue_main"]),
        ("Thoracic\n(n = 30)", d42.loc["Thoracic (7.5-19)", "MAE"], d42.loc["Thoracic (7.5-19)", "MedAE"], P["blue_secondary"]),
        ("Lumbar >19\n(n = 3)", d42.loc["Lumbar (>19)", "MAE"], d42.loc["Lumbar (>19)", "MedAE"], P["red_strong"]),
        ("WHO 1\n(n = 33)", d42.loc["1", "MAE"], d42.loc["1", "MedAE"], P["teal"]),
        ("WHO 2\n(n = 9)", d42.loc["2", "MAE"], d42.loc["2", "MedAE"], P["amber"]),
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
    ax.set_xticklabels([b[0] for b in bars_b], fontsize=9.0, rotation=28, ha="right", rotation_mode="anchor")
    ax.set_ylim(0, 6.4)
    ax.set_ylabel("Error (vertebrae)")
    ax.set_title("Spinal error strata & cross-platform transfer", pad=10)
    ax.legend(handles=[
        Patch(facecolor=P["blue_main"], edgecolor=P["ink"], label="MAE"),
        Patch(facecolor="white", edgecolor=P["ink"], hatch="///", label="MedAE"),
    ], loc="upper left", fontsize=9.5, frameon=True, facecolor="white", edgecolor=P["neutral"])
    st.panel_tag(ax, "b", x=-0.16, y=1.05)

    # ------------------------------------------------------------------
    # Panel c: Baylor Zero-Shot Score Distribution Across Clinical Subgroups
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[1, 0])
    # Compute VinsStat_FC2_t3 scores on Baylor 104
    sys.path.insert(0, str(ROOT / "scripts/revision_20261121"))
    from importlib import import_module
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
    w_vs = np.zeros(len(sh)); w_vs[gf] = 1.0 / len(gf); w_vs[gh] = -1.0 / len(gh)
    sv = w_vs @ np.hstack([V_rank[:, idx_f], V_rank[:, idx_h]])
    tau_vs = 0.5 * (float(sv[: len(idx_f)].mean()) + float(sv[len(idx_f) :].mean()))
    b_meta["vs_score"] = w_vs @ B_rank

    groups_c = [
        ("Ant Retained\n(n = 40)", b_meta[(b_meta["Op_Site_3tier"] == "Anterior") & (b_meta["Eroded_Combined"] == 0)]["vs_score"].values, P["blue_main"]),
        ("Ant ALX3-Eroded\n(n = 18)", b_meta[(b_meta["Op_Site_3tier"] == "Anterior") & (b_meta["Eroded_Combined"] == 1)]["vs_score"].values, P["teal"]),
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

    # ------------------------------------------------------------------
    # Panel d: Malignant-Progression Confounding in UCSF (n=185) & Maas Visium (n=37)
    # ------------------------------------------------------------------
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
            "High-grade bias precludes site imputation:\n• UCSF WHO 3: 48% vs 8% (P = 2.6×10⁻⁵);\n  Forebrain↓ (P = 8.8×10⁻⁶) + HOX2/3↑\n• Maas mal: 7/7 VinsStat (incl. TLGXWA\n  ben-1→mal anterior recurrence)",
            transform=ax.transAxes, va="top", ha="left", fontsize=8.7,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#FFF6F5", edgecolor=P["red_strong"], alpha=0.95))

    ax.set_xticks(xs)
    ax.set_xticklabels([c[0] for c in cats_d], fontsize=8.8)
    ax.set_ylim(0, 128)
    ax.set_ylabel("Tumors called 'Posterior' (%)")
    ax.set_title("Confounding in site-unannotated high-grade cohorts", pad=10)
    ax.legend(handles=[
        Patch(facecolor=P["blue_main"], edgecolor=P["ink"], label="VinsStat 53g (primary RankDiff)"),
        Patch(facecolor="white", edgecolor=P["ink"], hatch="///", label="NearestCentroid VinsStat"),
    ], loc="upper center", bbox_to_anchor=(0.56, 0.67), fontsize=8.5, frameon=True, facecolor="white", edgecolor=P["neutral"])
    st.panel_tag(ax, "d", x=-0.16, y=1.05)

    st.save_f4p(fig, OUT_SUPP, "SuppFig10_Spinal_LOOCV_Models_ErrorDiagnostics_and_Unannotated_Confounding")


def make_suppfig11() -> None:
    """Supplementary Fig. 11: Exploratory Yale & Baylor two-step anatomical boundary (ALX3 vs HOXB1-4)."""
    st.apply_f4p_style(font_size=13.0, axes_linewidth=2.0)
    fig = plt.figure(figsize=(14.4, 12.8))
    gs = GridSpec(2, 2, figure=fig, wspace=0.33, hspace=0.45, height_ratios=[1.02, 1.06])

    # ------------------------------------------------------------------
    # Panel a: Yale WHO Grade I RNA Microarray (n=92 sited) Subsite Trajectory
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 0])
    yr = pd.read_csv(R21 / "Yale_GSE84263_RNA_Subsite_ALX3_HOXB1_4.csv")
    order_yr = ["ASB", "ASB_STANT", "ST_ant", "ST_mid_ant", "MSB_lat", "MSB_mid", "MSB_med", "ST_mid_post", "ST_post", "ST_mid_tent", "Tentorial", "PF_antmed", "CPA", "PF*"]
    yr = yr[yr["Location"].isin(order_yr)].set_index("Location").loc[order_yr].reset_index()

    xs = np.arange(len(yr))
    ax.axvspan(7.5, 10.5, color="#FFF3DC", alpha=0.85, zorder=0, label="Boundary zone (ST_post–Tent.)")
    ax.axvspan(10.5, 13.5, color="#FDECEC", alpha=0.65, zorder=0, label="Posterior fossa")
    ax.plot(xs, yr["ALX3_med"], "-o", color=P["blue_main"], lw=2.3, markersize=7.2, markeredgecolor="white", zorder=4, label="$\\it{ALX3}$ (median $\\log_2$)")
    ax.plot(xs, yr["HOXB2_med"], "-s", color=P["red_strong"], lw=2.3, markersize=6.8, markeredgecolor="white", zorder=4, label="$\\it{HOXB2}$ (median $\\log_2$)")
    ax.plot(xs, yr["HOXB2_max"], ":s", color=P["red_2"], lw=1.4, markersize=4.5, alpha=0.9, zorder=3, label="$\\it{HOXB2}$ (subsite max)")
    ax.axhline(4.6, color=P["gray_mid"], lw=1.1, ls="--", zorder=2)
    ax.annotate("Floor ($\\log_2$ = 4.6)", xy=(1.8, 4.60), xytext=(0.22, 5.18),
                fontsize=8.5, fontweight="bold", color=P["gray_dark"], ha="left", va="bottom",
                arrowprops=dict(arrowstyle="->", color=P["gray_mid"], lw=1.0))
    ax.annotate("PF_antmed 2/4:\nMN-1200 (8.43),\nMN-26 (7.58)", xy=(11, 8.43), xytext=(7.2, 7.15),
                fontsize=8.6, color=P["red_strong"], fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=P["red_strong"], lw=1.2))

    ax.set_xticks(xs)
    x_lbls_yr = [f"{'PF-NOS' if r.Location == 'PF*' else r.Location} ({r.n})" for r in yr.itertuples()]
    ax.set_xticklabels(x_lbls_yr, rotation=42, ha="right", fontsize=8.8)
    ax.set_ylim(3.8, 10.7)
    ax.set_ylabel("Microarray intensity ($\\log_2$)")
    ax.set_title("Yale WHO 1 RNA ($n$ = 92 sited): $\\it{ALX3}$ vs $\\it{HOXB2}$", pad=10)
    ax.legend(loc="upper left", fontsize=8.1, ncol=2, frameon=True, facecolor="white", edgecolor=P["neutral"])
    st.panel_tag(ax, "a", x=-0.16, y=1.05)

    # ------------------------------------------------------------------
    # Panel b: Yale DNA Methylation (n=55 sited) — ALX3, TFAP2B, HOXB1-4
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 1])
    yd = pd.read_csv(R21 / "Yale_GSE91375_DNA_Subsite_ALX3_HOXB1_4.csv")
    order_yd = ["ASB", "ST_ant", "ST_mid_ant", "MSB_lat", "MSB_mid", "MSB_med", "ST_mid_post", "ST_post", "PF_antmed", "PF_postlat", "Spinal"]
    yd = yd[yd["Location"].isin(order_yd)].set_index("Location").loc[order_yd].reset_index()

    xs = np.arange(len(yd))
    ax.axvspan(6.5, 7.5, color="#FFF3DC", alpha=0.85, zorder=0)
    ax.axvspan(7.5, 10.5, color="#FDECEC", alpha=0.65, zorder=0)
    ax.plot(xs, yd["ALX3_beta_med"], "-o", color=P["blue_main"], lw=2.3, markersize=7.2, markeredgecolor="white", zorder=4, label="$\\it{ALX3}$ locus $\\beta$ (all)")
    ax.plot(xs, yd["ALX3_beta_G1_1pIntact_med"], "--o", color=P["blue_secondary"], lw=1.6, markersize=5.5, zorder=4, label="$\\it{ALX3}$ $\\beta$ (WHO 1, 1p-intact)")
    ax.plot(xs, yd["TFAP2B_beta_med"], "-D", color=P["teal"], lw=2.1, markersize=6.5, markeredgecolor="white", zorder=4, label="$\\it{TFAP2B}$ $\\beta$ (chr6p12)")
    ax.plot(xs, yd["HOXB1_4_All_med"], "-s", color=P["red_strong"], lw=2.0, markersize=6.2, markeredgecolor="white", zorder=3, label="HOXB1–4 $\\beta$ (38 CpGs, flat)")
    ax.axhline(0.45, color=P["gray_mid"], lw=1.1, ls=":", zorder=2)
    ax.text(10.38, 0.440, "HyperMeth\ncutoff ($\\beta$ = 0.45)", fontsize=8.3, fontweight="bold", color=P["gray_dark"], ha="right", va="top")

    ax.annotate("ST_post ($n$ = 8):\n2 WHO 1 1p-intact cases\nswitch BOTH $\\it{ALX3}$ (0.530–0.565)\n& $\\it{TFAP2B}$ (0.206–0.225)",
                xy=(7, 0.53), xytext=(0.3, 0.555), fontsize=8.2, color=P["ink"],
                bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=P["amber"]),
                arrowprops=dict(arrowstyle="->", color=P["amber"], lw=1.3))

    ax.set_xticks(xs)
    ax.set_xticklabels([f"{r.Location} ({r.n})" for r in yd.itertuples()], rotation=38, ha="right", fontsize=9.0)
    ax.set_ylim(0.06, 0.69)
    ax.set_ylabel("Locus methylation ($\\beta$)")
    ax.set_title("Yale 450K DNA methylation ($n$ = 55 sited)", pad=10)
    ax.legend(loc="lower left", ncol=2, fontsize=7.9, frameon=True, facecolor="white", edgecolor=P["neutral"])
    st.panel_tag(ax, "b", x=-0.16, y=1.05)

    # ------------------------------------------------------------------
    # Panel c: Baylor RNA-seq (n=104 cranial + 2 spinal) Three-Zone Trajectory
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[1, 0])
    bt = pd.read_csv(R21 / "Baylor104_Subsite_ALX3_HOXB1_4_CrossCheck.csv")
    short_map = {
        "Anterior Skull Base": "ASB", "Frontal Convexity": "Front. Conv.", "Frontal": "Frontal",
        "Parafalcine": "Parafalcine", "Sphenoid Wing": "Sphenoid W.", "Temporal": "Temporal",
        "Cavernous Sinus/Middle Fossa": "Cav. Sinus/MF", "Parietal": "Parietal", "Occipital": "Occipital",
        "Tentorial/Cerebellar": "Tent./Cereb.", "Cerebellar": "Cerebellar", "Petroclival": "Petroclival",
        "posterior fosa": "PF (NOS)", "Clival": "Clival", "Foramen magnum": "Foramen Mag.", "Thoracic Spine": "Thor. Spine",
    }
    bt["lbl"] = bt["Location"].map(short_map) + " (" + bt["n"].astype(str) + ")"
    xs = np.arange(len(bt))

    ax.axvspan(-0.5, 9.5, color="#EDF4FC", alpha=0.65, zorder=0)
    ax.axvspan(9.5, 12.5, color="#FFF3DC", alpha=0.85, zorder=0)
    ax.axvspan(12.5, 15.5, color="#FDECEC", alpha=0.75, zorder=0)

    ax.plot(xs, np.log2(bt["ALX3_CPM_med"] + 1.0), "-o", color=P["blue_main"], lw=2.3, markersize=7.0, markeredgecolor="white", zorder=4, label="$\\it{ALX3}$ $\\log_2$(CPM + 1)")
    ax.plot(xs, np.log2(bt["HOXB1_4_CPM_med"] + 1.0), "-s", color=P["red_strong"], lw=2.3, markersize=6.8, markeredgecolor="white", zorder=4, label="HOXB1–4 sum $\\log_2$(CPM + 1)")

    ax.text(4.5, 7.50, "Zone 1: Forebrain / NC\n($\\it{ALX3}$+ HOXB−)", ha="center", va="top", fontsize=9.2, fontweight="bold", color=P["blue_main"])
    ax.text(11.0, 7.50, "Zone 2:\nMidbrain–r1\n(−/− gap)", ha="center", va="top", fontsize=8.8, fontweight="bold", color=P["amber"])
    ax.text(14.0, 7.50, "Zone 3:\nHindbrain\n(−/+)", ha="center", va="top", fontsize=8.8, fontweight="bold", color=P["red_strong"])

    ax.set_xticks(xs)
    ax.set_xticklabels(bt["lbl"], rotation=44, ha="right", fontsize=8.5)
    ax.set_ylim(0.5, 7.75)
    ax.set_ylabel("Median expression, $\\log_2$(CPM + 1)")
    ax.set_title("Baylor RNA-seq ($n$ = 106): two-step boundary", pad=10)
    ax.legend(loc="center left", bbox_to_anchor=(0.02, 0.34), fontsize=8.8, frameon=True, facecolor="white", edgecolor=P["neutral"])
    st.panel_tag(ax, "c", x=-0.16, y=1.05)

    # ------------------------------------------------------------------
    # Panel d: Individual Baylor Tumor Quadrant Plot (ALX3 vs HOXB1-4)
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[1, 1])
    b104 = pd.read_csv(ROOT / "results/revision_20261119/cranial_deep/Baylor104_survival_input.csv")
    b110 = pd.read_csv(ROOT / "results/reaudit_20261118/bulk_logic/Baylor110_fresh_scores_metadata.csv")
    cpm = pd.read_pickle(ROOT / "results/reaudit_20261118/bulk_logic/Baylor110_fresh_CPM.pkl")
    if cpm.shape[0] == 110:
        cpm = cpm.T
    df_p = b104.merge(b110[["Sample", "Location_Clean"]], on="Sample", how="left")
    sp2 = b110[b110["Location_Clean"] == "Thoracic Spine"][["Sample", "Location_Clean"]].copy()
    sp2["Op_Site_4sub"] = "Spinal"
    df_all = pd.concat([df_p[["Sample", "Location_Clean", "Op_Site_4sub"]], sp2], ignore_index=True)
    df_all["alx3"] = np.log2(cpm.loc["ALX3", df_all["Sample"].values].values + 1.0)
    df_all["hoxb"] = np.log2(cpm.loc[["HOXB1", "HOXB2", "HOXB3", "HOXB4"], df_all["Sample"].values].sum(axis=0).values + 1.0)

    zone_styles = [
        ("Anterior / Interface ($n$ = 79)", df_all["Op_Site_4sub"].isin(["Anterior", "Interface"]), P["blue_main"], "o", 52),
        ("Non-clival PF (incl. Tent., $n$ = 14)", df_all["Op_Site_4sub"] == "Other_Posterior", P["amber"], "^", 76),
        ("Clival / Foramen Magnum ($n$ = 11)", df_all["Op_Site_4sub"] == "Clival_FM", P["red_strong"], "s", 76),
        ("Thoracic Spine ($n$ = 2)", df_all["Op_Site_4sub"] == "Spinal", P["violet"], "D", 88),
    ]
    ax.axvline(np.log2(7.0 + 1.0), color=P["gray_mid"], lw=1.2, ls="--", zorder=1)
    ax.axhline(np.log2(10.0 + 1.0), color=P["gray_mid"], lw=1.2, ls="--", zorder=1)
    ax.text(np.log2(7.0 + 1.0) - 0.06, 8.38, "7 CPM", fontsize=8.3, fontweight="bold", color=P["gray_dark"], ha="right", va="top")
    ax.text(5.18, np.log2(10.0 + 1.0) + 0.14, "10 CPM", fontsize=8.3, fontweight="bold", color=P["gray_dark"], ha="right", va="bottom")
    for lbl, msk, col, mk, sz in zone_styles:
        sub = df_all[msk]
        ax.scatter(sub["alx3"], sub["hoxb"], s=sz, marker=mk, facecolor=col, edgecolor="white", lw=0.7, alpha=0.92, zorder=4, label=lbl)

    ax.text(5.12, -0.22, "Zone 1: $\\it{ALX3}$+ / HOXB− ($n$ = 68)", ha="right", va="bottom", fontsize=9.0, fontweight="bold", color=P["blue_main"])
    ax.text(0.62, -0.22, "Zone 2 gap: $\\it{ALX3}$− / HOXB− ($n$ = 20)", ha="left", va="bottom", fontsize=8.8, fontweight="bold", color=P["amber"])
    ax.text(0.62, 8.28, "Zone 3 (hindbrain/spine)\n$\\it{ALX3}$− / HOXB+ ($n$ = 14)", ha="left", va="top", fontsize=9.2, fontweight="bold", color=P["red_strong"])
    ax.text(5.12, 5.15, "$\\it{ALX3}$+ / HOXB+: 4/106\n(all MenG B; 0 PF/spine)", ha="right", va="center", fontsize=8.4, color=P["gray_dark"])

    ax.set_xlim(0.5, 5.25)
    ax.set_ylim(-0.35, 8.55)
    ax.set_xlabel("$\\it{ALX3}$ expression, $\\log_2$(CPM + 1)")
    ax.set_ylabel("HOXB1–4 sum expression, $\\log_2$(CPM + 1)")
    ax.set_title("Per-tumor segregation across three positional zones", pad=10)
    ax.legend(loc="upper right", fontsize=8.0, frameon=True, facecolor="white", edgecolor=P["neutral"])
    st.panel_tag(ax, "d", x=-0.16, y=1.05)

    st.save_f4p(fig, OUT_SUPP, "SuppFig11_Exploratory_Yale_Baylor_TwoStep_Anatomical_Boundary")


if __name__ == "__main__":
    sync_existing_v3_figures()
    make_fig8()
    make_suppfig10()
    make_suppfig11()
    print("ALL 2026-11-21 FIGURES GENERATED SUCCESSFULLY!", flush=True)
