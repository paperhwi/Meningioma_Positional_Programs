"""
Revision 2026-11-20 v3 — Module 2A:
Regenerate ALL 7 Main Figures (Fig. 1 - Fig. 7) + standalone enlarged Fig. 7f
strictly in ChenLiu-1996/figures4papers style, incorporating EVERY audit correction
from results/manuscript_audit_20261120_v2 and results/revision_20261120_v3:
  - Fig. 1a: Exact unadjusted curve R^2 (0.634 / 0.749) & cubic B-spline (df=3) naming (SP02/SP03)
  - Fig. 1b: Unified gene-aligned raw-Noob non-TSS slopes incl. 49-CpG HOXC5-9 & 1-CpG HOXD8 (SP06/SP12)
  - Fig. 1c: Nominal probe-level Fisher OR=47.2 (38.6x) label (SP10)
  - Fig. 1d: Exact covariate labels per model + full 12-cov n=42 & WHO I NF2-mut n=17 sensitivities (SP04)
  - Fig. 2a: True robust limma RNA DE (3 FDR<0.05 genes: ALX3/UBL4B/SLC6A17) + verified 782,798-CpG TFAP2B 7.5e-6 (B01/B10)
  - Fig. 2b: Synchronized HC3 Student-t P=6.4e-12 (replacing z-value 1.6e-33) (B02)
  - Fig. 4b: Full-covariate HC3 use_t=True Clival models + n=104 29-partition wild maxT P=0.093 (B02/B11)
  - Fig. 4c: Remove unsupported '(bimodal)' label on LOESS (B12)
  - Fig. 5a: Normal atlas 55 FB clusters / n=44 finite rho clarification (R03)
  - Fig. 5b: Unified ordinal-grade HC3 use_t=True UCSF models & 'no-reported-alt' label (B14)
  - Fig. 5c: Calendar-date-verified Bayley Box RFS + unified known-STR complete-case (n=102 univ / 101 adj; 19 rec.) (B04/B17)
  - Fig. 5d-g: Title-prefix 241/287 labels (not proven technical batch) (B15/CE15)
  - Fig. 6b-c: Attenuated framing (BH7 q<0.024), co-occurrence (no synergy; logRNA int. P=0.30), HC3-t WHO II P=0.019 (B02/B06/B07/B08)
  - Fig. 7b: RNA chr22q UMI-fraction proxy framing (CE02)
  - Fig. 7c: STRICTLY index-specimen-only Maas ALX3 by index_MC + posterior-like FFV6GL + log2 r=0.997 (CE03/CE04/CE13)
  - Fig. 7d: Remove 'spot R^2 < 0.2%'; show >=10-spot gate & ALX3-SSTR2 mean rho^2 = 0.50% (CE06/CE14)
  - Fig. 7e-f: Descriptive RNA arm-ratio proxy incl. chr1q (no gene-level P overclaim), +0.1 CPM & SSTR2-0.6*CNS disclosed, KEEP Panel f ENLARGED! (CE01/CE16)
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from f4p_style_v3 import (
    F4P_W, OUT_MAIN, PALETTE, ROOT, apply_f4p_style,
    div_cmap, panel_tag, save_f4p, seq_cmap_blue, seq_cmap_red,
)

import matplotlib.gridspec as gridspec
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from matplotlib import colors as mcolors
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy import stats

AUDIT = ROOT / "results/manuscript_audit_20261120_v2"
V3 = ROOT / "results/revision_20261120_v3"
R19 = ROOT / "results/revision_20261119"
R20 = ROOT / "results/revision_20261120"
METH17 = ROOT / "results/revision_20261117/methylation"
BLK = ROOT / "results/reaudit_20261118/bulk_logic"
EXT = ROOT / "results/reaudit_20261118/external_rescue/corrected_metadata"
RESC = ROOT / "results/revision_20261117/rescue"

P = PALETTE
apply_f4p_style(font_size=14.5, axes_linewidth=2.2)


# ==============================================================================
# FIGURE 1: SPINAL NONLINEAR & CLUSTER-DIVERGENT HOX GRADIENT + EWAS + CONFOUNDERS
# ==============================================================================
def make_fig1():
    sp42 = pd.read_csv(R19 / "spinal_deep/Spinal42_merged_analysis_table.csv")
    cl_v3 = pd.read_csv(V3 / "Spinal42_Unified_GeneAligned_Fig1b_v3.csv")
    ext_sp = pd.read_csv(AUDIT / "spinal/independent_extended_models_and_diagnostics.csv").set_index("model")
    g1_sp = pd.read_csv(AUDIT / "spinal/GRADE_I_spinal_HC3_audit_sensitivity.csv").set_index("subset")
    ew_g = pd.read_csv(R19 / "idat_genomics/Spinal_EWAS_NF2_22q_top200_genes.csv")

    fig = plt.figure(figsize=(F4P_W, 13.8))
    gs_top = gridspec.GridSpec(1, 2, figure=fig, top=0.95, bottom=0.55, left=0.08, right=0.98, wspace=0.45)
    gs_bot = gridspec.GridSpec(1, 2, figure=fig, top=0.44, bottom=0.07, left=0.08, right=0.98, wspace=0.58, width_ratios=[1.02, 0.98])

    # Panel a: Scatter with Linear OLS & Cubic B-spline (df=3) + T3 Hinge (exact unadjusted R^2!)
    ax = fig.add_subplot(gs_top[0, 0])
    m_mut = sp42["is_nf2_mut"] == 1
    ax.scatter(sp42.loc[~m_mut, "vertebra"], sp42.loc[~m_mut, "HOX5_8_nonTSS"],
               marker="^", s=86, color=P["neutral"], edgecolors=P["ink"], linewidths=1.2,
               label=f"22q loss; $\\it{{NF2}}$ unconf. (n={(~m_mut).sum()})", zorder=3)
    ax.scatter(sp42.loc[m_mut, "vertebra"], sp42.loc[m_mut, "HOX5_8_nonTSS"],
               marker="o", s=94, color=P["blue_main"], edgecolors=P["ink"], linewidths=1.1,
               label=f"Confirmed $\\it{{NF2}}$ mut. (n={m_mut.sum()})", zorder=4)

    x_grid = np.linspace(sp42["vertebra"].min(), sp42["vertebra"].max(), 200)
    m_lin = smf.ols("HOX5_8_nonTSS ~ vertebra", data=sp42).fit()
    m_sp = smf.ols("HOX5_8_nonTSS ~ bs(vertebra, df=3)", data=sp42).fit()
    ax.plot(x_grid, m_lin.predict(pd.DataFrame({"vertebra": x_grid})),
            color=P["gray_mid"], ls="--", lw=2.2,
            label=f"Linear (unadj. $R^2_{{adj}}$={m_lin.rsquared_adj:.3f})", zorder=2)
    pred = m_sp.get_prediction(pd.DataFrame({"vertebra": x_grid})).summary_frame(alpha=0.05)
    ax.plot(x_grid, pred["mean"], color=P["blue_main"], lw=3.2,
            label=f"Cubic B-spline (unadj. {m_sp.rsquared_adj:.3f})", zorder=5)
    ax.fill_between(x_grid, pred["mean_ci_lower"], pred["mean_ci_upper"], color=P["blue_light"], alpha=0.45, zorder=1)
    ax.axvline(10.0, color=P["red_strong"], ls=":", lw=2.0, alpha=0.9)
    ax.text(10.4, 0.345, "T3 hinge\n(adj. $F$ $P$=$2.6\\times 10^{-4}$)", fontsize=11.5, color=P["red_strong"], fontweight="bold", va="top")

    rho, p_sp = stats.spearmanr(sp42["vertebra"], sp42["HOX5_8_nonTSS"])
    ax.text(0.03, 0.03, f"$n$=42; $\\rho$={rho:.3f}, $P$={p_sp:.1e}\nCov.-adj. $R^2_{{adj}}$: 0.625 vs 0.756",
            transform=ax.transAxes, fontsize=11.5, fontweight="bold", va="bottom", color=P["ink"])
    ax.set_xlabel("Vertebrae from skull base")
    ax.set_ylabel("HOX5–8 non-TSS methylation ($\\beta$)")
    ax.set_title("Spinal HOX5–8 nonlinear craniocaudal gradient")
    ax.set_ylim(0.06, 0.515)
    ax.legend(loc="upper right", fontsize=10.8, handlelength=1.7)
    panel_tag(ax, "a")

    # Panel b: Opposing HOXA/B/C vs HOXD Cluster Polarity (UNIFIED gene-aligned raw-Noob non-TSS!)
    ax = fig.add_subplot(gs_top[0, 1])
    y_pos = np.arange(len(cl_v3))[::-1]
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.8)
    for idx, row in enumerate(cl_v3.itertuples()):
        y = y_pos[idx]
        if row.BH10_q < 0.05 and row.beta < 0:
            col, mk = P["blue_main"], "o"
        elif row.BH10_q < 0.05 and row.beta > 0:
            col, mk = P["red_strong"], "^"
        else:
            col, mk = P["gray_mid"], "s"
        ax.errorbar(row.beta, y,
                    xerr=[[row.beta - row.ci_low], [row.ci_high - row.beta]],
                    fmt=mk, color=col, ecolor=col, elinewidth=2.3, capsize=4.5, capthick=1.8,
                    markersize=8.5, markeredgecolor=P["ink"], markeredgewidth=1.0)
    lbls_b = [
        r"$\it{HOXA9}$ (5 CpGs)",
        "HOXC5–9 (49 CpGs)",
        r"$\it{HOXC9}$ (5 CpGs)",
        "HOXA5–9 (21 CpGs)",
        "HOX5–8 A/B/C (93)",
        "HOXB6–8 (22 CpGs)",
        r"$\it{ALX3}$ ctrl (20 CpGs)",
        "HOX9–13 pooled* (105)",
        "HOXD1–10 (31 CpGs)",
        r"$\it{HOXD8}$ (1 CpG)",
    ]
    ax.set_yticks(y_pos)
    ax.set_yticklabels(lbls_b, fontsize=11.8)
    ax.set_ylim(-0.65, 9.65)
    ax.set_xlabel("Adjusted slope ($\\beta$ / vert.; gene-aligned non-TSS)")
    ax.set_title("Opposing HOXA/B/C vs HOXD cluster polarity")
    ax.text(0.02, 0.04, "*HOX9–13 cancels negative\n HOXA9/C9 vs positive\n HOXB9/C11/D9–10",
            transform=ax.transAxes, fontsize=10.8, color=P["gray_dark"], va="bottom")
    panel_tag(ax, "b", x=-0.38)

    # Panel c: Unbiased Spinal EWAS (391,574 CpGs)
    ax = fig.add_subplot(gs_bot[0, 0])
    top15 = ew_g.head(15).copy().iloc[::-1]
    y_g = np.arange(len(top15))
    is_hox = top15["Gene"].str.match(r"^HOX[ABCD]\d+$").values
    neg_log_fdr = -np.log10(top15["Best_FDR"].values)
    cols_bar = [
        (P["red_strong"] if row.Median_Beta_Slope > 0 else P["blue_main"]) if h else P["neutral"]
        for h, row in zip(is_hox, top15.itertuples())
    ]
    bars = ax.barh(y_g, neg_log_fdr, color=cols_bar, edgecolor=P["ink"], linewidth=1.6, height=0.70)
    for bar, h, row in zip(bars, is_hox, top15.itertuples()):
        if h and row.Median_Beta_Slope > 0:
            bar.set_hatch("//")
    ax.axvline(-np.log10(0.05), color=P["gray_mid"], ls="--", lw=1.8)
    ax.set_yticks(y_g)
    ylabels = [f"$\\it{{{g}}}$ (#{r})" if h else f"{g} (#{r})" for g, r, h in zip(top15["Gene"], top15["Gene_Rank"], is_hox)]
    ax.set_yticklabels(ylabels, fontsize=11.5)
    ax.set_xlim(0, 6.45)
    ax.set_xlabel("Best CpG $-\\log_{10}$(BH FDR)")
    ax.set_title("Unbiased spinal EWAS (391,574 CpGs; $n$=42)")
    ax.text(0.98, 0.03, "Nominal probe-level HOX:\nOR = 47.2 (38.6$\\times$)\n$P$ = $3.3\\times 10^{-120}$\n(9/20 top CpGs)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=10.5, fontweight="bold", color=P["ink"],
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.88, pad=1.8))
    handles = [
        Patch(facecolor=P["blue_main"], edgecolor=P["ink"], linewidth=1.4, label="HOX ($-$ slope)"),
        Patch(facecolor=P["red_strong"], edgecolor=P["ink"], linewidth=1.4, hatch="//", label="HOX (+ slope)"),
        Patch(facecolor=P["neutral"], edgecolor=P["ink"], linewidth=1.4, label="Non-HOX"),
    ]
    ax.legend(handles=handles, loc="lower right", bbox_to_anchor=(0.99, 0.36), fontsize=10.8,
              frameon=True, facecolor="white", edgecolor="none", framealpha=0.88)
    panel_tag(ax, "c", x=-0.24)

    # Panel d: Exact Confounder & Compartment Sensitivity (SP04 exact covariate labels + WHO I sensitivity!)
    ax = fig.add_subplot(gs_bot[0, 1])
    sp_th = sp42[(sp42["vertebra"] >= 7.5) & (sp42["vertebra"] <= 19)]
    m_th = smf.ols("HOX5_8_nonTSS ~ vertebra + Grade_High + Plat_EPIC + age + Sex_M", data=sp_th).fit(cov_type="HC3", use_t=True)
    ci_th = m_th.conf_int().loc["vertebra"]

    rows_d = [
        ("Base $\\it{NF2}$/22q (n=42)", ext_sp.loc["base", "beta"], ext_sp.loc["base", "ci_low"], ext_sp.loc["base", "ci_high"], P["blue_main"]),
        ("+ Histology (3 types)", ext_sp.loc["histology3", "beta"], ext_sp.loc["histology3", "ci_low"], ext_sp.loc["histology3", "ci_high"], P["blue_main"]),
        ("+ Non-imm. proxy & global $\\beta$", ext_sp.loc["purity_global", "beta"], ext_sp.loc["purity_global", "ci_low"], ext_sp.loc["purity_global", "ci_high"], P["blue_main"]),
        ("+ 4 HOX & 1p/22q CNVs", ext_sp.loc["six_CNVs", "beta"], ext_sp.loc["six_CNVs", "ci_low"], ext_sp.loc["six_CNVs", "ci_high"], P["blue_main"]),
        ("+ ben-1 meth. subclass", ext_sp.loc["ben1_indicator", "beta"], ext_sp.loc["ben1_indicator", "ci_low"], ext_sp.loc["ben1_indicator", "ci_high"], P["blue_main"]),
        ("+ Combined 6 cov. (n=42)", ext_sp.loc["claimedAll_reduced42", "beta"], ext_sp.loc["claimedAll_reduced42", "ci_low"], ext_sp.loc["claimedAll_reduced42", "ci_high"], P["blue_main"]),
        ("+ Full 12 cov. (n=42)", ext_sp.loc["literalAll_numeric42", "beta"], ext_sp.loc["literalAll_numeric42", "ci_low"], ext_sp.loc["literalAll_numeric42", "ci_high"], P["blue_secondary"]),
        ("$\\it{NF2}$-mut + 3 cov. (n=23)", ext_sp.loc["claimedAll_NF2_actual3extra", "beta"], ext_sp.loc["claimedAll_NF2_actual3extra", "ci_low"], ext_sp.loc["claimedAll_NF2_actual3extra", "ci_high"], P["blue_secondary"]),
        ("$\\it{NF2}$-mut WHO I* (n=17)", g1_sp.loc["NF2_sequence_mut_WHOI", "slope"], g1_sp.loc["NF2_sequence_mut_WHOI", "CI95_low"], g1_sp.loc["NF2_sequence_mut_WHOI", "CI95_high"], P["teal"]),
        ("Thoracic only (n=30)", float(m_th.params["vertebra"]), float(ci_th[0]), float(ci_th[1]), P["teal"]),
    ]

    yd = np.arange(len(rows_d))[::-1]
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.8)
    for i, (lbl, est, lo, hi, col) in enumerate(rows_d):
        ax.errorbar(est, yd[i], xerr=[[est - lo], [hi - est]],
                    fmt="o", color=col, ecolor=col, elinewidth=2.2, capsize=4.2, capthick=1.7,
                    markersize=8.2, markeredgecolor=P["ink"], markeredgewidth=1.0)
    ax.set_yticks(yd)
    ax.set_yticklabels([r[0] for r in rows_d], fontsize=11.3)
    ax.set_xlabel("Adjusted HOX5–8 slope ($\\beta$ / vertebra)")
    ax.set_title("Confounder, grade & thoracic sensitivity")
    ax.set_xlim(-0.0245, 0.0025)
    panel_tag(ax, "d", x=-0.46)

    save_f4p(fig, OUT_MAIN, "Fig1_Spinal_HOX_gradient_EWAS_confounders")


# ==============================================================================
# FIGURE 2: CRANIAL UNBIASED TRUE LIMMA DE/EWAS, 1p DOSAGE (HC3-t), & CHROMATIN
# ==============================================================================
def make_fig2():
    de_lim = pd.read_csv(AUDIT / "bulk/RNA_true_limma_NF2mut27_trendFALSE.csv").head(200)
    hc3_df = pd.read_csv(AUDIT / "bulk/HC3_new_models_z_vs_t.csv")
    b104 = pd.read_csv(R19 / "cranial_deep/Baylor104_survival_input.csv")
    isl_df = pd.read_csv(R19 / "cranial_deep/Baylor104_Island_Shore_Shelf_OpenSea_Coupling.csv")

    fig = plt.figure(figsize=(F4P_W, 13.8))
    gs_top = gridspec.GridSpec(1, 2, figure=fig, top=0.95, bottom=0.55, left=0.08, right=0.98, wspace=0.35)
    gs_bot = gridspec.GridSpec(1, 2, figure=fig, top=0.43, bottom=0.07, left=0.08, right=0.98, wspace=0.58, width_ratios=[0.96, 1.04])

    # Panel a: Unbiased TRUE robust limma RNA DE & 782,798-CpG EWAS in Confirmed NF2-Mutants (n=27)
    ax = fig.add_subplot(gs_top[0, 0])
    x_fc = de_lim["logFC"].values
    y_p = -np.log10(de_lim["P.Value"].values)
    sig_m = de_lim["adj.P.Val"].values < 0.05
    ax.scatter(x_fc[~sig_m], y_p[~sig_m], s=44, color=P["neutral"], alpha=0.85, edgecolors="none", zorder=2)
    ax.scatter(x_fc[sig_m], y_p[sig_m], s=132, color=P["blue_main"], edgecolors=P["ink"], linewidths=1.3, zorder=4)
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.6)
    for gname, xtxt, ytxt, col in [
        ("ALX3", 2.38, 6.72, P["blue_main"]),
        ("UBL4B", 2.45, 5.42, P["blue_main"]),
        ("SLC6A17", 2.15, 4.55, P["blue_main"]),
    ]:
        rr = de_lim[de_lim["Gene"] == gname].iloc[0]
        rk = int(rr["rank"])
        ax.annotate(f"$\\it{{{gname}}}$ (#{rk}, 1p13.3)",
                    xy=(rr["logFC"], -np.log10(rr["P.Value"])),
                    xytext=(xtxt, ytxt),
                    fontsize=11.5, fontweight="bold" if gname == "ALX3" else "normal", color=col,
                    arrowprops=dict(arrowstyle="-", color=col, lw=1.4))
    ax.text(0.025, 0.96,
            "Robust $\\it{limma}$ RNA DE (15,826 genes, $n$=27):\n"
            "  #1 $\\it{ALX3}$ (FDR=0.0032); #2 $\\it{UBL4B}$ (0.0076)\n"
            "  #3 $\\it{SLC6A17}$ (FDR=0.027; all 3 chr1p13.3)\n"
            "GW EWAS (782,798 CpGs; best-CpG rank):\n"
            "  #1 $\\it{TFAP2B}$ (+0.42 $\\beta$, $7.5\\times 10^{-6}$)\n"
            "  #2 $\\it{ALX3}$ ($-$0.21 $\\beta$, FDR=0.0029)",
            transform=ax.transAxes, fontsize=10.4, va="top", color=P["ink"],
            bbox=dict(boxstyle="square,pad=0.22", facecolor="white", edgecolor="none", alpha=0.92), zorder=6)
    ax.set_xlabel("Adjusted $\\log_2$FC (Anterior $-$ Posterior)")
    ax.set_ylabel("$-\\log_{10}$(moderated $P$ value)")
    ax.set_title("Unbiased $\\it{limma}$ DE & EWAS in $\\it{NF2}$-mutants")
    ax.set_xlim(-2.9, 4.85)
    ax.set_ylim(2.4, 7.5)
    panel_tag(ax, "a")

    # Panel b: ALX3 by Site & Chr 1p Status within NF2/22q Tumors (n=46) — EXACT HC3 Student-t P!
    ax = fig.add_subplot(gs_top[0, 1])
    n22 = b104[(b104["NF2_22q"] == 1) & (b104["Op_Site_3tier"].isin(["Anterior", "Posterior"]))].copy()
    groups = [
        ("Ant\n1p-intact", n22[(n22["Op_Site_3tier"] == "Anterior") & (n22["Loss1p"] == 0)], P["blue_main"], "o"),
        ("Ant\n1p-loss", n22[(n22["Op_Site_3tier"] == "Anterior") & (n22["Loss1p"] == 1)], P["blue_secondary"], "s"),
        ("Post\n1p-intact", n22[(n22["Op_Site_3tier"] == "Posterior") & (n22["Loss1p"] == 0)], P["red_strong"], "^"),
        ("Post\n1p-loss", n22[(n22["Op_Site_3tier"] == "Posterior") & (n22["Loss1p"] == 1)], P["red_2"], "D"),
    ]
    rng = np.random.default_rng(7)
    for xi, (glbl, gdf, col, mk) in enumerate(groups):
        ys = gdf["RNA_ALX3"].dropna().values
        xs = xi + rng.uniform(-0.15, 0.15, size=len(ys))
        ax.scatter(xs, ys, s=82, color=col, marker=mk, edgecolors=P["ink"], linewidths=1.0, alpha=0.92, zorder=3)
        mu = ys.mean()
        ax.plot([xi - 0.24, xi + 0.24], [mu, mu], color=P["ink"], lw=3.0, zorder=4)
        if len(ys) >= 5:
            se = ys.std(ddof=1) / np.sqrt(len(ys))
            ci = stats.t.ppf(0.975, len(ys) - 1) * se
            ax.errorbar(xi, mu, yerr=ci, fmt="none", ecolor=P["ink"], elinewidth=2.1, capsize=5.0, capthick=1.8, zorder=4)
    p_intact_t = hc3_df[(hc3_df["model"] == "NF2q_1pIntact") & (hc3_df["outcome"] == "RNA_ALX3")]["p_t"].iloc[0]
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels([f"{g[0]}\n(n={len(g[1])})" for g in groups], fontsize=12.0)
    ax.set_ylabel("$\\it{ALX3}$ RNA [$\\log_2$(CPM + 1)]")
    ax.set_title("$\\it{ALX3}$ regionality & chr 1p13.3 dosage ($\\it{NF2}$/22q)")
    ax.set_ylim(1.2, 5.88)
    ax.plot([0, 0, 1, 1], [4.74, 4.86, 4.86, 4.74], color=P["blue_secondary"], lw=1.8)
    ax.text(0.5, 4.91, "1p effect: MW $P$ = $9.5\\times 10^{-4}$", ha="center", va="bottom", fontsize=11.4, fontweight="bold", color=P["blue_secondary"])
    ax.plot([0, 0, 2, 2], [5.28, 5.42, 5.42, 5.28], color=P["ink"], lw=1.8)
    ax.text(1.0, 5.47, f"$\\it{{NF2}}$/22q 1p-intact: +1.99, HC3-$t$ $P$ = {p_intact_t:.1e}", ha="center", va="bottom", fontsize=11.4, fontweight="bold")
    panel_tag(ax, "b")

    # Panel c: Inverse ALX3 Coupling across n=104 Unique Cranial Patients
    ax = fig.add_subplot(gs_bot[0, 0])
    d104 = b104.dropna(subset=["ALX3_All_Beta", "RNA_ALX3"]).copy()
    for site, col, mk in [("Anterior", P["blue_main"], "o"), ("Interface", P["neutral"], "s"), ("Posterior", P["red_strong"], "^")]:
        sub = d104[d104["Op_Site_3tier"] == site]
        ax.scatter(sub["ALX3_All_Beta"], sub["RNA_ALX3"], s=74, color=col, marker=mk, alpha=0.90,
                   edgecolors=P["ink"], linewidths=0.9, label=f"{site} (n={len(sub)})", zorder=3)
    out_mc = d104[(d104["Op_Site_3tier"] == "Anterior") & (d104["MenG"] == "MenG C") & ((d104["RNA_ALX3"] < 3.0) | (d104["ALX3_All_Beta"] > 0.48))]
    ax.scatter(out_mc["ALX3_All_Beta"], out_mc["RNA_ALX3"], s=180, facecolors="none", edgecolors=P["highlight"], linewidths=2.6,
               label=f"Ant. MenG C outliers (n={len(out_mc)})", zorder=5)
    xg = np.linspace(d104["ALX3_All_Beta"].min(), d104["ALX3_All_Beta"].max(), 100)
    ml = smf.ols("RNA_ALX3 ~ ALX3_All_Beta", data=d104).fit()
    pr = ml.get_prediction(pd.DataFrame({"ALX3_All_Beta": xg})).summary_frame()
    ax.plot(xg, pr["mean"], color=P["blue_main"], lw=2.8, zorder=2)
    ax.fill_between(xg, pr["mean_ci_lower"], pr["mean_ci_upper"], color=P["blue_light"], alpha=0.40, zorder=1)
    rho_c, p_c = stats.spearmanr(d104["ALX3_All_Beta"], d104["RNA_ALX3"])
    ax.text(0.97, 0.96, f"$n$ = {len(d104)} unique pts\n$\\rho$ = {rho_c:.3f}\n$P$ = {p_c:.1e}",
            transform=ax.transAxes, ha="right", va="top", fontsize=12.0, fontweight="bold")
    ax.set_xlabel("$\\it{ALX3}$ locus-wide methylation ($\\beta$)")
    ax.set_ylabel("$\\it{ALX3}$ RNA [$\\log_2$(CPM + 1)]")
    ax.set_title("Inverse $\\it{ALX3}$ methylation–RNA coupling")
    ax.legend(loc="lower left", fontsize=11.0, handletextpad=0.35)
    panel_tag(ax, "c")

    # Panel d: CpG-context Coupling & Observational ChIP-seq Occupancy (R01 cautious title)
    ax = fig.add_subplot(gs_bot[0, 1])
    loci_order = ["ALX3", "TFAP2A", "TFAP2B", "HOX1_4", "HOX5_8"]
    loci_lbls = [
        "$\\it{ALX3}$\n(K27ac SE: 14/18 Ant+MSB,\n0/3 PF; Dura 2/2)",
        "$\\it{TFAP2A}$\n(K27ac SE: 0/24;\nK27me3: 6/6)",
        "$\\it{TFAP2B}$\n(K27ac SE: 0/24;\nK27me3: 5/6)",
        "HOX1–4\n(K27ac HOXB: 2/3 PF\nvs 0/21; K27me3: 6/6)",
        "HOX5–8\n(K27ac SE: 0/24;\nK27me3: 6/6)",
    ]
    bins = ["Island", "Shore", "Shelf", "OpenSea"]
    mat_rho = np.full((len(loci_order), len(bins)), np.nan)
    mat_p = np.full((len(loci_order), len(bins)), np.nan)
    for r in isl_df.itertuples():
        if r.Locus in loci_order and r.Island_Bin in bins:
            ri = loci_order.index(r.Locus); ci = bins.index(r.Island_Bin)
            mat_rho[ri, ci] = r.RNA_Meth_Spearman_rho
            mat_p[ri, ci] = r.RNA_Meth_BH_q

    im = ax.imshow(mat_rho, cmap=div_cmap(), vmin=-0.85, vmax=0.85, aspect="auto")
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_linewidth(1.8); sp.set_edgecolor(P["ink"])
    for ri in range(len(loci_order)):
        for ci in range(len(bins)):
            val = mat_rho[ri, ci]
            if np.isfinite(val):
                txt_col = "white" if abs(val) > 0.50 else P["ink"]
                star = "*" if mat_p[ri, ci] < 0.05 else ""
                ax.text(ci, ri, f"{val:+.2f}{star}", ha="center", va="center", fontsize=12.5,
                        fontweight="bold" if star else "normal", color=txt_col)
            else:
                ax.text(ci, ri, "—", ha="center", va="center", fontsize=13.0, color=P["gray_mid"])
    ax.set_xticks(range(len(bins)))
    ax.set_xticklabels(bins, fontsize=12.5)
    ax.set_yticks(range(len(loci_order)))
    ax.set_yticklabels(loci_lbls, fontsize=10.5)
    ax.set_title("CpG-context coupling & ChIP-seq occupancy")
    cbar = fig.colorbar(im, ax=ax, fraction=0.052, pad=0.03)
    cbar.set_label("RNA–methylation $\\rho$", fontsize=12.5)
    cbar.ax.tick_params(labelsize=11.5)
    panel_tag(ax, "d", x=-0.48)

    save_f4p(fig, OUT_MAIN, "Fig2_Cranial_GW_ALX3_1p_chromatin_polarity")


# ==============================================================================
# FIGURE 3: EXTERNAL YALE CONTINUUM (ALL 96 RNA & ALL 57 DNA) + FLOOR-AWARE
# ==============================================================================
def make_fig3():
    y_rna = pd.read_csv(EXT / "GSE84263_corrected_sample_scores.csv")
    y_dna = pd.read_csv(EXT / "GSE91375_corrected_sample_scores.csv")
    y_np = pd.read_csv(R19 / "yale_ucsf_rescue_magill/Yale_FloorAware_and_ExactNonparam_Stats.csv")
    y_dna_hc3 = pd.read_csv(EXT / "GSE91375_corrected_HC3_BH3.csv")

    fig = plt.figure(figsize=(F4P_W, 13.0))
    gs = gridspec.GridSpec(2, 2, figure=fig, hspace=0.46, wspace=0.38, left=0.08, right=0.98, top=0.95, bottom=0.08)
    rng = np.random.default_rng(19)

    # Panel a: ALL 96 linked WHO grade I RNA tumors
    ax = fig.add_subplot(gs[0, 0])
    y_rna_loc = y_rna[y_rna["Location"].notna()].copy()

    def bin_yale_rna(loc):
        s = str(loc)
        if s in ("ASB", "ASB_STANT", "ST_ant"): return "ASB /\nST_ant"
        if s == "ST_mid_ant": return "ST_mid\n_ant"
        if s.startswith("MSB"): return "Middle\nSB"
        if s in ("ST_mid_post", "ST_post"): return "ST_post /\nmid_post"
        if s in ("Tentorial", "ST_mid_tent"): return "Tentorial"
        if s in ("PF_antmed", "PF*", "CPA"): return "Post.\nfossa"
        return "Other\n(vent/m)"

    y_rna_loc["Site_Bin"] = y_rna_loc["Location"].map(bin_yale_rna)
    order_r = ["ASB /\nST_ant", "ST_mid\n_ant", "Middle\nSB", "ST_post /\nmid_post", "Tentorial", "Post.\nfossa", "Other\n(vent/m)"]
    assert sum((y_rna_loc["Site_Bin"] == o).sum() for o in order_r) == 96
    col_r = [P["blue_main"], P["blue_secondary"], P["neutral"], P["amber"], P["violet"], P["red_strong"], P["teal"]]
    mk_r = ["o", "o", "s", "D", "P", "^", "v"]

    ax.axhline(4.6, color=P["gray_mid"], ls=":", lw=1.8)
    for xi, (sb, col, mk) in enumerate(zip(order_r, col_r, mk_r)):
        sub = y_rna_loc[y_rna_loc["Site_Bin"] == sb]["ALX3_rawlogsignal"].dropna().values
        xs = xi + rng.uniform(-0.17, 0.17, size=len(sub))
        ax.scatter(xs, sub, s=66, color=col, marker=mk, alpha=0.90, edgecolors=P["ink"], linewidths=0.9, zorder=3)
        ax.plot([xi - 0.26, xi + 0.26], [np.median(sub), np.median(sub)], color=P["ink"], lw=2.8, zorder=4)
    ax.set_xticks(range(len(order_r)))
    ax.set_xticklabels([f"{o}\n({(y_rna_loc.Site_Bin==o).sum()})" for o in order_r], fontsize=10.6)
    ax.set_ylim(3.78, 7.05)
    ax.set_ylabel("$\\it{ALX3}$ microarray signal ($\\log_2$)")
    ax.set_title("GSE84263: $\\it{ALX3}$ across all 96 linked WHO I tumors")
    ax.text(0.03, 0.03, "Detection: 48/49 Forebrain vs 0/7 PF; Fisher $P$ = $3.45\\times 10^{-8}$",
            transform=ax.transAxes, fontsize=10.8, fontweight="bold", color=P["ink"])
    panel_tag(ax, "a")

    # Panel b: Floor-Aware Nonparametric Hodges–Lehmann Shifts
    ax = fig.add_subplot(gs[0, 1])
    sub_r56 = y_np[y_np["Cohort"] == "RNA_MN_join_49v7"].set_index("Outcome")
    sub_r52 = y_np[y_np["Cohort"] == "RNA_DualID_47v5"].set_index("Outcome")
    outs = [("ALX3", "$\\it{ALX3}$"), ("NC_Canonical29", "Canonical NC\n(27/29)"), ("HOX_Anterior_1_4", "HOX1–4")]
    yp = np.arange(len(outs))[::-1]
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.8)
    for i, (k, lbl) in enumerate(outs):
        r56 = sub_r56.loc[k]; r52 = sub_r52.loc[k]
        ax.scatter([r56.HodgesLehmann_Shift], [yp[i] + 0.15], color=P["blue_main"], edgecolors=P["ink"], linewidths=1.2,
                   marker="o", s=130, zorder=4, label="MN join (49 vs 7)" if i == 0 else None)
        ax.scatter([r52.HodgesLehmann_Shift], [yp[i] - 0.15], color=P["neutral"], edgecolors=P["ink"], linewidths=1.2,
                   marker="s", s=115, zorder=4, label="MN + chip (47 vs 5)" if i == 0 else None)
        ax.text(r56.HodgesLehmann_Shift + (0.14 if r56.HodgesLehmann_Shift >= 0 else -0.14), yp[i] + 0.15,
                f"MW $q$={r56.MW_BH3_q:.1e}" if r56.MW_BH3_q < 0.01 else f"MW $q$={r56.MW_BH3_q:.3f}",
                va="center", ha="left" if r56.HodgesLehmann_Shift >= 0 else "right", fontsize=11.5, fontweight="bold", color=P["blue_main"])
        ax.text(r52.HodgesLehmann_Shift + (0.14 if r52.HodgesLehmann_Shift >= 0 else -0.14), yp[i] - 0.15,
                f"$q$={r52.MW_BH3_q:.1e}" if r52.MW_BH3_q < 0.01 else f"$q$={r52.MW_BH3_q:.3f}",
                va="center", ha="left" if r52.HodgesLehmann_Shift >= 0 else "right", fontsize=11.0, color=P["gray_dark"])
    ax.set_yticks(yp)
    ax.set_yticklabels([l for _, l in outs], fontsize=12.5)
    ax.set_xlabel("Hodges–Lehmann shift (Forebrain $-$ Posterior, $Z$)")
    ax.set_title("Floor-aware nonparametric RNA contrasts")
    ax.set_xlim(-1.95, 4.45)
    ax.set_ylim(-0.60, 2.60)
    ax.legend(loc="lower right", fontsize=11.5)
    panel_tag(ax, "b", x=-0.24)

    # Panel c: ALL 57 linked DNA methylation tumors (GSE91375)
    ax = fig.add_subplot(gs[1, 0])
    y_dna_loc = y_dna[y_dna["Location"].notna()].copy()

    def bin_yale_dna(loc):
        s = str(loc)
        if s == "ASB": return "ASB"
        if s in ("ST_ant", "ST_mid_ant"): return "ST_ant /\nmid_ant"
        if s.startswith("MSB"): return "Middle\nSB"
        if s in ("ST_mid_post", "ST_post"): return "ST_post /\nmid_post"
        if s.startswith("PF"): return "Post.\nfossa"
        if s in ("Spinal", "Ventricular"): return "Spinal /\nVent."
        return "Other"

    y_dna_loc["Site_Bin"] = y_dna_loc["Location"].map(bin_yale_dna)
    order_d = ["ASB", "ST_ant /\nmid_ant", "Middle\nSB", "ST_post /\nmid_post", "Post.\nfossa", "Spinal /\nVent."]
    assert sum((y_dna_loc["Site_Bin"] == o).sum() for o in order_d) == 57
    col_d = [P["blue_main"], P["blue_secondary"], P["neutral"], P["amber"], P["red_strong"], P["teal"]]
    mk_d = ["o", "o", "s", "D", "^", "v"]
    dcol = "ALX3_All__source_plus_static"
    for xi, (sb, col, mk) in enumerate(zip(order_d, col_d, mk_d)):
        sub = y_dna_loc[y_dna_loc["Site_Bin"] == sb][dcol].dropna().values
        xs = xi + rng.uniform(-0.16, 0.16, size=len(sub))
        ax.scatter(xs, sub, s=74, color=col, marker=mk, alpha=0.90, edgecolors=P["ink"], linewidths=0.9, zorder=3)
        ax.plot([xi - 0.26, xi + 0.26], [np.median(sub), np.median(sub)], color=P["ink"], lw=2.8, zorder=4)
    ax.set_xticks(range(len(order_d)))
    ax.set_xticklabels([f"{o}\n({(y_dna_loc.Site_Bin==o).sum()})" for o in order_d], fontsize=11.0)
    ax.set_ylabel("$\\it{ALX3}$ locus-wide methylation ($\\beta$)")
    ax.set_title("GSE91375: $\\it{ALX3}$ methylation across all 57 sites")
    ax.set_ylim(0.18, 0.75)
    panel_tag(ax, "c")

    # Panel d: GSE91375 Methylation (Strict n>=5 CI rule)
    ax = fig.add_subplot(gs[1, 1])
    sub_d25 = y_np[y_np["Cohort"] == "DNA_NF2_22q_22v3"].set_index("Outcome")
    hc3_all = y_dna_hc3[(y_dna_hc3["scheme"] == "source_plus_static") & (y_dna_hc3["subset"] == "all_site_linked")].set_index("outcome")
    d_outs = [
        ("ALX3_All__source_plus_static", "ALX3_All", "$\\it{ALX3}$ locus"),
        ("ALX3_TSS__source_plus_static", "ALX3_TSS", "$\\it{ALX3}$ TSS"),
        ("HOX1_4_All__source_plus_static", "HOX1_4_All", "HOX1–4 locus"),
    ]
    yp = np.arange(len(d_outs))[::-1]
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.8)
    for i, (k_np, k_hc3, lbl) in enumerate(d_outs):
        r43 = hc3_all.loc[k_hc3]
        est, lo, hi = float(r43["beta"]), float(r43["CI95_low"]), float(r43["CI95_high"])
        ax.errorbar(est, yp[i] + 0.15, xerr=[[est - lo], [hi - est]],
                    fmt="o", color=P["blue_main"], ecolor=P["blue_main"], elinewidth=2.3, capsize=4.8, capthick=1.8,
                    markersize=9.0, markeredgecolor=P["ink"], markeredgewidth=1.0,
                    label="All MN adj. HC3-$t$ 95% CI (37 vs 6)" if i == 0 else None)
        r25 = sub_d25.loc[k_np]
        ax.scatter([r25.Mean_Diff], [yp[i] - 0.15], color=P["red_strong"], edgecolors=P["ink"], linewidths=1.1,
                   marker="^", s=120, zorder=5,
                   label="$\\it{NF2}$/22q exact perm., no CI (22 vs 3)" if i == 0 else None)
        ax.text(r25.Mean_Diff + (0.015 if r25.Mean_Diff >= 0 else -0.015), yp[i] - 0.15,
                f"exact $P$={r25.Perm_Mean_P:.3f}",
                va="center", ha="left" if r25.Mean_Diff >= 0 else "right", fontsize=11.5, fontweight="bold", color=P["red_strong"])
    ax.set_yticks(yp)
    ax.set_yticklabels([l for _, _, l in d_outs], fontsize=12.5)
    ax.set_xlabel("Forebrain $-$ posterior methylation ($\\beta$)")
    ax.set_title("Orthogonal methylation (strict $n \\geq 5$ CI rule)")
    ax.set_xlim(-0.34, 0.18)
    ax.set_ylim(-1.05, 2.55)
    ax.legend(loc="lower left", fontsize=10.8)
    panel_tag(ax, "d", x=-0.24)

    save_f4p(fig, OUT_MAIN, "Fig3_External_Yale_continuum_and_exact_inference")


# ==============================================================================
# FIGURE 4: EXPLORATORY CLIVAL HOX1-4 (HC3 use_t=True, n=104 maxT P=0.093)
# ==============================================================================
def make_fig4():
    b104 = pd.read_csv(R19 / "cranial_deep/Baylor104_survival_input.csv")
    cm_df = pd.read_csv(V3 / "Baylor104_Clival_HOX1_4_HC3t_v3.csv")
    m_sc = pd.read_csv(METH17 / "baylor_raw_IDAT_probe_context_sample_scores.csv")
    nonnf2 = pd.read_csv(BLK / "nonNF2_20_fresh_samples.csv")
    cpm_df = pd.read_pickle(BLK / "Baylor110_fresh_CPM.pkl")
    if cpm_df.shape[0] == 110 and cpm_df.shape[1] > 1000:
        cpm_df = cpm_df.T

    fig = plt.figure(figsize=(F4P_W, 13.4))
    gs_top = gridspec.GridSpec(1, 2, figure=fig, top=0.95, bottom=0.55, left=0.08, right=0.98, wspace=0.54, width_ratios=[1.04, 0.96])
    gs_bot = gridspec.GridSpec(1, 2, figure=fig, top=0.43, bottom=0.07, left=0.08, right=0.98, wspace=0.44, width_ratios=[1.04, 0.96])
    rng = np.random.default_rng(42)

    # Panel a: HOX1-4 across 4 subsites by Driver Class
    ax = fig.add_subplot(gs_top[0, 0])
    subs = [("Anterior", "Anterior"), ("Interface", "Interface"), ("Other_Posterior", "Other\npost."), ("Clival_FM", "Clival /\nFM")]
    for xi, (sk, slbl) in enumerate(subs):
        sub = b104[b104["Op_Site_4sub"] == sk]
        for drv, col, mk in [("NF2_22q", P["blue_main"], "o"), ("NonNF2", P["red_strong"], "^"), ("Unclassified", P["neutral"], "s")]:
            sd = sub[sub["Driver_Cat"] == drv]["HOX_Anterior_1_4_Z"].dropna().values
            if len(sd) == 0: continue
            xs = xi + rng.uniform(-0.16, 0.16, size=len(sd))
            ax.scatter(xs, sd, s=74, color=col, marker=mk, alpha=0.90, edgecolors=P["ink"], linewidths=0.9,
                       label=drv.replace("_", "/") if xi == 0 else None, zorder=3)
        ys_all = sub["HOX_Anterior_1_4_Z"].dropna().values
        mu = ys_all.mean(); se = ys_all.std(ddof=1) / np.sqrt(len(ys_all))
        ci = stats.t.ppf(0.975, len(ys_all) - 1) * se
        ax.plot([xi - 0.25, xi + 0.25], [mu, mu], color=P["ink"], lw=3.0, zorder=4)
        ax.errorbar(xi, mu, yerr=ci, fmt="none", ecolor=P["ink"], elinewidth=2.0, capsize=4.8, capthick=1.8, zorder=4)
    ax.set_xticks(range(len(subs)))
    ax.set_xticklabels([f"{l}\n(n={(b104.Op_Site_4sub==k).sum()})" for k, l in subs], fontsize=12.0)
    ax.set_xlim(-0.5, 3.55); ax.set_ylim(-0.85, 2.75)
    ax.set_ylabel("HOX1–4 score (mean gene $Z$)")
    ax.set_title("Cranial HOX1–4 by subsite & driver ($n$ = 104)")
    ax.text(3.0, 2.66, "5 $\\it{NF2}$/22q\n6 non-$\\it{NF2}$", ha="center", va="top", fontsize=11.2, fontweight="bold")
    ax.legend(loc="upper left", fontsize=11.2, handletextpad=0.35)
    panel_tag(ax, "a")

    # Panel b: Endothelial & Microenvironment Sensitivity Forest Plot (HC3 use_t=True, n=104!)
    ax = fig.add_subplot(gs_top[0, 1])
    lbl_map = {
        "Base_4subsite_n104": "Base 4-subsite",
        "Plus_Endothelial_Score": "+ Endothelial (10g)",
        "Plus_Endo_Peri_Dura_Mac": "+ Endo+Peri+Dura+Mac",
        "Plus_Endo_and_MethPurity": "+ Endo + Non-imm. proxy",
        "Plus_Individual_Drivers_and_Endo": "+ Indiv. drivers + Endo",
    }
    yp = np.arange(len(cm_df))[::-1]
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.8)
    for i, row in enumerate(cm_df.itertuples()):
        col = P["blue_main"] if "Endo" in row.Model else P["red_strong"]
        ax.errorbar(row.Clival_vs_Ant_Beta, yp[i],
                    xerr=[[row.Clival_vs_Ant_Beta - row.CI95_low], [row.CI95_high - row.Clival_vs_Ant_Beta]],
                    fmt="o" if "Endo" in row.Model else "D", color=col, ecolor=col,
                    elinewidth=2.3, capsize=4.8, capthick=1.8, markersize=8.5, markeredgecolor=P["ink"], markeredgewidth=1.0)
    endo_p = cm_df.loc[cm_df["Model"] == "Plus_Endothelial_Score", "Endo_P_HC3_t"].iloc[0]
    ax.set_yticks(yp)
    ax.set_yticklabels([lbl_map.get(m, m) for m in cm_df["Model"]], fontsize=11.8)
    ax.set_ylim(-1.45, 4.55); ax.set_xlim(-0.20, 2.35)
    ax.set_xlabel("Adjusted Clival/FM $-$ Anterior HOX1–4 ($Z$)")
    ax.set_title("Clival HOX1–4 survives endothelial adjustment")
    ax.text(0.97, 0.04, f"Endothelial term: HC3-$t$ $P$ = {endo_p:.1e}\nPost hoc 29-part. wild maxT: $P$ = 0.093 ($n$=104)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=10.8, color=P["gray_dark"])
    panel_tag(ax, "b", x=-0.46)

    # Panel c: HOX1-4 Operational TSS Methylation vs RNA (LOESS; no bimodality overclaim!)
    ax = fig.add_subplot(gs_bot[0, 0])
    HOX1_4 = ["HOXA1","HOXA2","HOXA3","HOXA4","HOXB1","HOXB2","HOXB3","HOXB4","HOXC4","HOXD1","HOXD3","HOXD4"]
    log_cpm = np.log2(cpm_df.loc[[g for g in HOX1_4 if g in cpm_df.index], b104["Sample"].values] + 1.0)
    d_c = b104[["Sample", "Op_Site_4sub"]].copy()
    d_c["HOX1_4_RNA"] = log_cpm.mean(axis=0).values
    d_c = d_c.merge(m_sc[["Sample", "HOX_Anterior_1_4_TSS_Beta"]], on="Sample", how="left").dropna()
    for sk, col, mk, lbl in [("Anterior", P["blue_main"], "o", "Anterior"), ("Interface", P["neutral"], "^", "Interface"),
                             ("Other_Posterior", P["teal"], "s", "Other post."), ("Clival_FM", P["red_strong"], "D", "Clival / FM")]:
        sub = d_c[d_c["Op_Site_4sub"] == sk]
        ax.scatter(sub["HOX_Anterior_1_4_TSS_Beta"], sub["HOX1_4_RNA"], s=76, color=col, marker=mk, alpha=0.90,
                   edgecolors=P["ink"], linewidths=0.9, label=lbl, zorder=4 if sk == "Clival_FM" else 3)
    lo = sm.nonparametric.lowess(d_c["HOX1_4_RNA"], d_c["HOX_Anterior_1_4_TSS_Beta"], frac=0.65)
    ax.plot(lo[:, 0], lo[:, 1], color=P["ink"], lw=3.0, ls="-", label="LOESS trend", zorder=5)
    rho_h, p_h = stats.spearmanr(d_c["HOX_Anterior_1_4_TSS_Beta"], d_c["HOX1_4_RNA"])
    ax.text(0.03, 0.96, f"$n$ = {len(d_c)}; $\\rho$ = {rho_h:.3f}\n$P$ = {p_h:.1e}",
            transform=ax.transAxes, ha="left", va="top", fontsize=11.8, fontweight="bold")
    ax.set_xlabel("HOX1–4 operational TSS methylation ($\\beta$)")
    ax.set_ylabel("HOX1–4 RNA [mean $\\log_2$(CPM + 1)]")
    ax.set_title("Positive TSS methylation–RNA association (LOESS)")
    ax.legend(loc="upper left", bbox_to_anchor=(0.01, 0.80), fontsize=11.0, handletextpad=0.3)
    panel_tag(ax, "c")

    # Panel d: Exact Co-Driver Segregation in Non-NF2 Tumors (n=20)
    ax = fig.add_subplot(gs_bot[0, 1])
    pats = ["TRAF7", "TRAF7+KLF4", "TRAF7+AKT1", "AKT1", "TRAF7+PIK3CA", "SMO", "POLR2A"]
    avail_p = [p for p in pats if p in set(nonnf2["Pattern"])]
    yp = np.arange(len(avail_p))[::-1]
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.6)
    for i, pat in enumerate(avail_p):
        if i % 2 == 1:
            ax.axhspan(yp[i] - 0.42, yp[i] + 0.42, color="#F3F5F8", zorder=0)
        sub = nonnf2[nonnf2["Pattern"] == pat]
        for _, r in sub.iterrows():
            is_a = (int(r["posterior"]) == 0)
            ax.scatter([r["HOX_Anterior_1_4_Z"]], [yp[i] + (0.10 if is_a else -0.10)],
                       color=P["blue_main"] if is_a else P["red_strong"],
                       marker="o" if is_a else "^", s=105, edgecolors=P["ink"], linewidths=1.0, zorder=3)
    n_ant_nn = int((nonnf2["posterior"] == 0).sum())
    n_post_nn = int((nonnf2["posterior"] == 1).sum())
    ax.set_yticks(yp)
    ax.set_yticklabels([f"$\\it{{{p}}}$" for p in avail_p], fontsize=12.0)
    ax.set_xlabel("HOX1–4 score (mean gene $Z$)")
    ax.set_title("Site–genotype segregation in non-$\\it{NF2}$ ($n$=20)")
    hnds = [
        Line2D([0],[0], marker="o", color="w", markerfacecolor=P["blue_main"], markeredgecolor=P["ink"], markeredgewidth=1.0, markersize=9.0, label=f"Anterior (n={n_ant_nn})"),
        Line2D([0],[0], marker="^", color="w", markerfacecolor=P["red_strong"], markeredgecolor=P["ink"], markeredgewidth=1.0, markersize=9.5, label=f"Posterior (n={n_post_nn})"),
    ]
    ax.legend(handles=hnds, loc="upper right", fontsize=11.2)
    ax.text(0.97, 0.04, "Informative overlap: 8 tumors\nExact cond. $P$ = 0.067", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=11.0, color=P["gray_dark"])
    panel_tag(ax, "d", x=-0.36)

    save_f4p(fig, OUT_MAIN, "Fig4_Exploratory_clival_HOX1_4_endothelial_and_codrivers")


# ==============================================================================
# FIGURE 5: NORMAL MENINGES REF, UCSF (HC3-t), BOX RFS (STR_known), PREFIX RESCUE
# ==============================================================================
def make_fig5():
    vins = pd.read_csv(R19 / "atlas_chip_sn_spatial/Vinsland2026_Fibroblasts_Forebrain_vs_MidHind_stats.csv")
    b17 = pd.read_csv(R19 / "cranial_deep/Baylor104_Deduplicated_All17_HC3_Models.csv").set_index("Metric")
    u_v3 = pd.read_csv(AUDIT / "bulk/UCSF_joint_exposure_z_vs_t_fresh.csv")
    cox_v3 = pd.read_csv(V3 / "Baylor_Cox_Unified_GEO_and_Box_v3.csv")
    resc_b = pd.read_csv(R19 / "yale_ucsf_rescue_magill/GSE224347_BatchAdjusted_and_MDE.csv").set_index("Outcome")
    ps = pd.read_csv(RESC / "program_scores_per_library.csv")
    tg = pd.read_csv(RESC / "target_gene_expression_per_library.csv")

    fig = plt.figure(figsize=(F4P_W, 13.8))
    gs_top = gridspec.GridSpec(1, 3, figure=fig, top=0.95, bottom=0.53, left=0.10, right=0.98, wspace=0.48)
    gs_bot = gridspec.GridSpec(1, 4, figure=fig, top=0.39, bottom=0.07, left=0.08, right=0.98, wspace=0.45)

    # Panel a: Normal Developing Human Meninges Reference (cluster-level, n=44 finite rho)
    ax = fig.add_subplot(gs_top[0, 0])
    feats_v = [
        ("CPM_ALX3", "$\\it{ALX3}$"), ("CPM_ALX1", "$\\it{ALX1}$"), ("CPM_TFAP2B", "$\\it{TFAP2B}$"),
        ("CPM_TFAP2A", "$\\it{TFAP2A}$"), ("CPM_HOX1_4", "HOX1–4"),
        ("CPM_Topic17", "Topic 17 (dura)"), ("CPM_Topic20", "Topic 20 (barrier)"), ("CPM_Topic30", "Topic 30 (in. dura)"),
    ]
    sub_v = vins.set_index("Feature").loc[[k for k, _ in feats_v]]
    yv = np.arange(len(feats_v))[::-1]
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.6)
    for i, ((k, lbl), row) in enumerate(zip(feats_v, sub_v.itertuples())):
        col = P["blue_main"] if (row.MW_BH_q < 0.05 and row.Spearman_ForebrainFrac_rho > 0) else (
              P["red_strong"] if (row.MW_BH_q < 0.05 and row.Spearman_ForebrainFrac_rho < 0) else P["neutral"])
        ax.barh(yv[i], row.Spearman_ForebrainFrac_rho, color=col, edgecolor=P["ink"], linewidth=1.6, height=0.66)
        if row.MW_BH_q < 0.05:
            off = 0.035 if row.Spearman_ForebrainFrac_rho >= 0 else -0.035
            ax.text(row.Spearman_ForebrainFrac_rho + off, yv[i], "*", va="center",
                    ha="left" if off > 0 else "right", fontsize=17.0, fontweight="bold", color=col)
    ax.axhline(2.5, color=P["gray_mid"], ls=":", lw=1.6)
    ax.set_yticks(yv)
    ax.set_yticklabels([l for _, l in feats_v], fontsize=11.5)
    ax.set_xlabel("Forebrain fraction $\\rho$ ($n$=44)")
    ax.set_title("Normal developing meninges\n(cluster ref.; 33 vs 8 MW)", fontsize=13.2)
    ax.set_xlim(-0.68, 0.80)
    panel_tag(ax, "a", x=-0.52)

    # Panel b: Sign-Harmonized Driver vs Exposure — UNIFIED ordinal-grade HC3 use_t=True!
    ax = fig.add_subplot(gs_top[0, 1])
    topics = [
        ("Vinsland_Topic17_OuterDura_Z", "Vinsland_Topic17_OuterDura", "Topic 17\n(dura)"),
        ("Vinsland_Topic20_ArachnoidBarrier_Z", "Vinsland_Topic20_ArachnoidBarrier", "Topic 20\n(barrier)"),
        ("Vinsland_Topic30_InnerDura_Z", "Vinsland_Topic30_InnerDura", "Topic 30\n(in. dura)"),
    ]
    yt = np.arange(len(topics))[::-1]
    t94 = float(stats.t.ppf(0.975, 94))
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.6)
    for i, (bk, uk, lbl) in enumerate(topics):
        rb = b17.loc[bk]
        b_est = -rb.Beta_NonNF2_vs_NF2
        b_ci = t94 * rb.SE_NonNF2_vs_NF2
        ax.errorbar(b_est, yt[i] + 0.21, xerr=b_ci, fmt="s", color=P["teal"], ecolor=P["teal"], elinewidth=2.1, capsize=4.0,
                    markersize=8.0, markeredgecolor=P["ink"], markeredgewidth=0.9, label="Baylor NF2$-$non (104)" if i == 0 else None)
        ug = u_v3[(u_v3["program"] == uk) & (u_v3["model"] == "Full185")].iloc[0]
        ax.errorbar(ug.beta, yt[i], xerr=[[ug.beta - ug.CI_t_low], [ug.CI_t_high - ug.beta]], fmt="o", color=P["blue_main"], ecolor=P["blue_main"],
                    elinewidth=2.1, capsize=4.0, markersize=8.0, markeredgecolor=P["ink"], markeredgewidth=0.9, label="UCSF IE/HM$-$MI (185)" if i == 0 else None)
        un = u_v3[(u_v3["program"] == uk) & (u_v3["model"] == "Sub64_NF2")].iloc[0]
        ax.errorbar(un.beta, yt[i] - 0.21, xerr=[[un.beta - un.CI_t_low], [un.CI_t_high - un.beta]], fmt="^", color=P["red_strong"], ecolor=P["red_strong"],
                    elinewidth=2.1, capsize=4.0, markersize=8.5, markeredgecolor=P["ink"], markeredgewidth=0.9, label="UCSF alt$-$no-alt (64)" if i == 0 else None)
    ax.set_yticks(yt)
    ax.set_yticklabels([l for _, _, l in topics], fontsize=11.8)
    ax.set_xlabel("Adjusted $\\Delta Z$ (NF2/aggr. $-$ ref.)")
    ax.set_title("Layer-proxy shifts (HC3-$t$)\n(2-grp MDE = 0.39–0.44)", fontsize=13.0)
    ax.set_xlim(-0.88, 0.56); ax.set_ylim(-1.30, 2.48)
    ax.legend(loc="lower left", fontsize=10.2, handletextpad=0.3)
    panel_tag(ax, "b", x=-0.40)

    # Panel c: All-Cranial Cox RFS (Box calendar-day RFS + unified STR_known complete-case!)
    ax = fig.add_subplot(gs_top[0, 2])
    c_feats = [
        ("RNA_ALX3", "$\\it{ALX3}$ RNA"),
        ("ALX3_All_Beta", "$\\it{ALX3}$ meth."),
        ("HOX_Anterior_1_4_Z", "HOX1–4"),
        ("HOX_Caudal_9_13_Z", "HOX9–13"),
        ("Vinsland_Topic17_OuterDura_Z", "Topic 17"),
        ("Vinsland_Topic30_InnerDura_Z", "Topic 30"),
    ]
    c_sub = cox_v3[(cox_v3["RFS_Source"] == "Box_2021_12_02") & (cox_v3["Cohort"] == "AllCranial")].set_index("Feature").loc[[k for k, _ in c_feats]]
    yc = np.arange(len(c_feats))[::-1]
    ax.axvline(1.0, color=P["gray_mid"], ls="--", lw=1.6)
    for i, ((k, lbl), r) in enumerate(zip(c_feats, c_sub.itertuples())):
        col_u = P["red_strong"] if (r.Uni_P < 0.05 and r.Uni_HR > 1) else (P["blue_main"] if (r.Uni_P < 0.05 and r.Uni_HR < 1) else P["gray_mid"])
        ax.errorbar(r.Uni_HR, yc[i] + 0.15, xerr=[[r.Uni_HR - r.Uni_CI_lo], [r.Uni_CI_hi - r.Uni_HR]],
                    fmt="o", color=col_u, ecolor=col_u, elinewidth=2.1, capsize=3.8, markersize=7.8, markeredgecolor=P["ink"], markeredgewidth=0.9,
                    label="Univ. (n=102)" if i == 0 else None)
        ax.errorbar(r.AdjKnown_HR, yc[i] - 0.15, xerr=[[r.AdjKnown_HR - r.AdjKnown_CI_lo], [r.AdjKnown_CI_hi - r.AdjKnown_HR]],
                    fmt="s", color=P["ink"], ecolor=P["ink"], elinewidth=1.7, capsize=3.8, markersize=6.8, alpha=0.80,
                    label="Adj. G+1p+STR (101)" if i == 0 else None)
    ax.set_xscale("log")
    ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_xticks([0.4, 0.7, 1.0, 1.5, 2.5]); ax.set_xticklabels(["0.4", "0.7", "1.0", "1.5", "2.5"])
    ax.set_xlim(0.30, 2.95); ax.set_ylim(-1.60, 5.55)
    ax.set_yticks(yc); ax.set_yticklabels([l for _, l in c_feats], fontsize=11.8)
    ax.set_xlabel("Recurrence HR / SD (log)")
    ax.set_title("Baylor all-cranial RFS (Box)\n(19 rec.; Topic 17 $q$=0.026)", fontsize=12.8)
    ax.legend(loc="lower right", fontsize=9.8, handletextpad=0.25,
              frameon=True, facecolor="white", edgecolor="none", framealpha=0.92)
    panel_tag(ax, "c", x=-0.40)

    # Panels d-g: Prefix-Encoded Inducible Merlin Rescue (GSE224347) — 'Prefix' not proven 'Batch'
    ps_p = ps[(ps["scheme"] == "primary99") & (ps["score_type"] == "mean_log2CPM1")].copy()
    tg_p = tg[(tg["scheme"] == "primary99") & (tg["gene"] == "NF2")].copy()
    tg_p["score"] = np.log2(tg_p["CPM"] + 1.0)
    pref_map = dict(zip(ps_p["GSM"], ps_p["title_prefix"].astype(str)))
    tg_p["title_prefix"] = tg_p["GSM"].map(pref_map)

    panels_r = [
        ("d", "NF2_log2CPM1", "$\\it{NF2}$ ctrl (FDR=0.64)", tg_p, "$\\it{NF2}$ [$\\log_2$(CPM+1)]"),
        ("e", "Vinsland_Topic17_OuterDura", "Topic 17 · dura", ps_p[ps_p["program"] == "Vinsland_Topic17_OuterDura"], "Mean $\\log_2$(CPM+1)"),
        ("f", "Vinsland_Topic20_ArachnoidBarrier", "Topic 20 · barrier", ps_p[ps_p["program"] == "Vinsland_Topic20_ArachnoidBarrier"], "Mean $\\log_2$(CPM+1)"),
        ("g", "Vinsland_Topic30_InnerDura", "Topic 30 · in. dura", ps_p[ps_p["program"] == "Vinsland_Topic30_InnerDura"], "Mean $\\log_2$(CPM+1)"),
    ]
    rng_r = np.random.default_rng(5)
    for idx_p, (let, key, ttl, dfp, ylbl) in enumerate(panels_r):
        ax = fig.add_subplot(gs_bot[0, idx_p])
        rr = resc_b.loc[key]
        for arm_i, cond in enumerate(["deficient", "rescue"]):
            sub_a = dfp[dfp["condition"] == cond]
            for pref, filled in [("241", True), ("287", False)]:
                sp_b = sub_a[sub_a["title_prefix"].astype(str) == pref]["score"].values
                xs = arm_i + rng_r.uniform(-0.14, 0.14, size=len(sp_b))
                col = P["gray_dark"] if cond == "deficient" else P["blue_main"]
                mk = "o" if cond == "deficient" else "s"
                ax.scatter(xs, sp_b, s=86, marker=mk,
                           facecolors=col if filled else "white",
                           edgecolors=col, linewidths=2.2, zorder=3,
                           label=(f"Prefix {pref}" if idx_p == 0 and cond == "rescue" else None))
            mu = sub_a["score"].mean()
            ax.plot([arm_i - 0.26, arm_i + 0.26], [mu, mu], color=P["ink"], lw=3.0, zorder=4)
        ax.set_xticks([0, 1]); ax.set_xticklabels(["$-$Dox\n(n=5)", "+Dox\n(n=7)"], fontsize=12.0)
        ax.set_ylabel(ylbl, fontsize=12.5)
        ax.set_title(ttl, fontsize=13.0)
        ax.text(0.5, 0.96, f"Strat $P$={rr.StratExact350_P:.3f}\nMDE={rr.MDE_80pct_log2CPM1:.2f}",
                transform=ax.transAxes, ha="center", va="top", fontsize=11.0, fontweight="bold")
        y_lo, y_hi = ax.get_ylim()
        ax.set_ylim(y_lo - 0.10 * (y_hi - y_lo), y_hi + 0.26 * (y_hi - y_lo))
        if idx_p == 0:
            ax.legend(loc="lower right", fontsize=10.5, handletextpad=0.25)
        panel_tag(ax, let, x=-0.36)

    save_f4p(fig, OUT_MAIN, "Fig5_Normal_meninges_layers_RFS_and_batch_rescue")


# ==============================================================================
# FIGURE 6: ANTERIOR ALX3 ATTENUATION, 1p/HYPERMETHYLATION CO-OCCURRENCE, EXTERNAL
# ==============================================================================
def make_fig6():
    ant = pd.read_csv(R20 / "Baylor58_Anterior_Patient_Table.csv")
    yd = pd.read_csv(EXT / "GSE91375_corrected_sample_scores.csv")
    v37 = pd.read_csv(R20 / "Maas37_Visium_UniqueTumors_ALX3.csv")
    hc3_df = pd.read_csv(AUDIT / "bulk/HC3_new_models_z_vs_t.csv")

    fig = plt.figure(figsize=(F4P_W, 14.4))
    gs_top = gridspec.GridSpec(1, 2, figure=fig, top=0.95, bottom=0.55, left=0.08, right=0.98, wspace=0.42, width_ratios=[1.05, 1.0])
    gs_bot = gridspec.GridSpec(1, 2, figure=fig, top=0.43, bottom=0.07, left=0.08, right=0.98, wspace=0.35, width_ratios=[0.98, 1.08])

    # Panel a: Baylor Anterior (n=58) ALX3 RNA & Methylation across MenG A, B, C
    gs_a = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_top[0, 0], wspace=0.46)
    mg_order = [("MenG A", "MenG A\nNon-$\\it{NF2}$\n(28)", P["green_3"]),
                ("MenG B", "MenG B\n$\\it{NF2}$/22q\n(10)", P["blue_main"]),
                ("MenG C", "MenG C\nAggr.\n(16)", P["red_strong"])]
    rng_a = np.random.default_rng(20)
    for sub_i, (col, ylbl, ylims, ref_lo, ref_hi, p_ab, p_bc, ttl) in enumerate([
        ("RNA_ALX3", "$\\it{ALX3}$ RNA [$\\log_2$(CPM+1)]", (1.2, 5.65), 1.42, 2.95, "0.70", "2.8e-5", "$\\it{ALX3}$ RNA"),
        ("ALX3_All_Beta", "$\\it{ALX3}$ locus meth. ($\\beta$)", (0.14, 0.78), 0.442, 0.678, "0.25", "2.0e-4", "$\\it{ALX3}$ meth."),
    ]):
        ax = fig.add_subplot(gs_a[0, sub_i])
        ax.axhspan(ref_lo, ref_hi, color=P["neutral"], alpha=0.35, zorder=0)
        for xi, (mk_name, _, col_c) in enumerate(mg_order):
            vals = ant[ant["MenG"] == mk_name][col].dropna().values
            xs = xi + rng_a.uniform(-0.17, 0.17, size=len(vals))
            ax.scatter(xs, vals, s=64, color=col_c, alpha=0.92, edgecolors=P["ink"], linewidths=0.9, zorder=3)
            mu = vals.mean(); se = vals.std(ddof=1) / np.sqrt(len(vals))
            ci = stats.t.ppf(0.975, len(vals) - 1) * se
            ax.plot([xi - 0.25, xi + 0.25], [mu, mu], color=P["ink"], lw=2.8, zorder=4)
            ax.errorbar(xi, mu, yerr=ci, fmt="none", ecolor=P["ink"], elinewidth=2.0, capsize=4.2, capthick=1.6, zorder=4)
        span = ylims[1] - ylims[0]
        y_hi = ylims[1] - 0.08 * span
        y_lo_b = ylims[1] - 0.18 * span
        ax.plot([0, 0, 1, 1], [y_lo_b - 0.02 * span, y_lo_b, y_lo_b, y_lo_b - 0.02 * span], color=P["gray_mid"], lw=1.6)
        ax.text(0.5, y_lo_b + 0.01 * span, f"MW $P$={p_ab}", ha="center", va="bottom", fontsize=10.5, color=P["gray_dark"])
        ax.plot([1, 1, 2, 2], [y_hi - 0.02 * span, y_hi, y_hi, y_hi - 0.02 * span], color=P["red_strong"], lw=1.9)
        ax.text(1.5, y_hi + 0.01 * span, f"$P$={p_bc}", ha="center", va="bottom", fontsize=11.0, fontweight="bold", color=P["red_strong"])
        ax.set_xticks([0, 1, 2]); ax.set_xticklabels([l for _, l, _ in mg_order], fontsize=10.5)
        ax.set_ylim(ylims); ax.set_ylabel(ylbl, fontsize=12.5); ax.set_title(ttl, fontsize=13.8)
        if sub_i == 0:
            ax.text(0.03, 0.03, "Shaded: PF range", transform=ax.transAxes, fontsize=10.2, color=P["gray_dark"])
            panel_tag(ax, "a", x=-0.38)

    # Panel b: Baylor Anterior Enrichment (with BH7 q < 0.024 across all 7 features!)
    ax = fig.add_subplot(gs_top[0, 1])
    feats_b = [
        ("MenG C\n(known)", 82.4, 5.4, "OR=81.7\n$q$=1.5e-7"),
        ("Chr 1p loss", 72.2, 7.5, "OR=32.1\n$q$=3.8e-6"),
        ("$\\it{NF2}$/22q alt.", 83.3, 37.5, "OR=8.3\n$q$=0.0028"),
        ("WHO grade II", 50.0, 17.5, "OR=4.7\n$q$=0.024"),
        ("Recurrence\n(FU n=56)", 35.3, 7.7, "OR=6.5\n$q$=0.020"),
    ]
    yb = np.arange(len(feats_b))[::-1]
    h = 0.35
    for i, (lbl, p_er, p_ret, ann) in enumerate(feats_b):
        ax.barh(yb[i] + h / 2, p_er, height=h, color=P["red_strong"], edgecolor=P["ink"], linewidth=1.6, hatch="//",
                label="Attenuated (n=18, 31%)" if i == 0 else None)
        ax.barh(yb[i] - h / 2, p_ret, height=h, color=P["blue_secondary"], edgecolor=P["ink"], linewidth=1.6,
                label="Retained (n=40, 69%)" if i == 0 else None)
        ax.text(max(p_er, p_ret) + 2.5, yb[i], ann, va="center", ha="left", fontsize=10.8, fontweight="bold", color=P["ink"])
    ax.set_yticks(yb); ax.set_yticklabels([f[0] for f in feats_b], fontsize=12.0)
    ax.set_xlim(0, 124); ax.set_ylim(-1.90, 4.65)
    ax.set_xlabel("Proportion of anterior tumors (%)")
    ax.set_title("Anterior $\\it{ALX3}$ attenuation tracks aggressive state ($n$=58)", fontsize=13.4)
    ax.legend(loc="lower left", bbox_to_anchor=(0.0, 0.0), fontsize=10.8)
    ax.text(0.99, 0.02, "Proliferation (BH7 $q$):\nCell cycle Z: +0.38 vs $-$0.23 ($q$=0.0014)\nMIB-1: 8.6% vs 3.7% ($q$=0.0058)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=10.2, color=P["ink"])
    panel_tag(ax, "b", x=-0.28)

    # Panel c: Observational 2x2 Dissection (1p Loss x Hypermethylation; NO synergy claim; HC3-t P!)
    ax = fig.add_subplot(gs_bot[0, 0])
    th_order = [
        ("1p-intact / HypoMeth", "1p intact\n$\\beta\\leq$0.45\n(n=38)"),
        ("1p-intact / HyperMeth", "1p intact\n$\\beta>$0.45\n(n=4)"),
        ("1p-loss / HypoMeth", "1p loss\n$\\beta\\leq$0.45\n(n=9)"),
        ("1p-loss / HyperMeth", "1p loss\n$\\beta>$0.45\n(n=7)"),
    ]
    ax.axhspan(1.42, 2.95, color=P["neutral"], alpha=0.32, zorder=0)
    rng_c = np.random.default_rng(31)
    for xi, (cat_k, _) in enumerate(th_order):
        sub = ant[ant["TwoHit_Cat"] == cat_k]
        for gh, col_g, mk_g, lbl_g in [(0, P["blue_main"], "o", "WHO grade I"), (1, P["red_strong"], "^", "WHO grade II")]:
            vals = sub[sub["Grade_High"] == gh]["RNA_ALX3"].values
            if len(vals) == 0: continue
            xs = xi + rng_c.uniform(-0.17, 0.17, size=len(vals))
            ax.scatter(xs, vals, s=78, color=col_g, marker=mk_g, alpha=0.92, edgecolors=P["ink"], linewidths=0.9,
                       label=lbl_g if xi == 0 else None, zorder=3)
        all_v = sub["RNA_ALX3"].values
        mu = all_v.mean()
        ax.plot([xi - 0.25, xi + 0.25], [mu, mu], color=P["ink"], lw=3.0, zorder=4)
        if len(all_v) >= 5:
            se = all_v.std(ddof=1) / np.sqrt(len(all_v))
            ci = stats.t.ppf(0.975, len(all_v) - 1) * se
            ax.errorbar(xi, mu, yerr=ci, fmt="none", ecolor=P["ink"], elinewidth=2.0, capsize=4.5, capthick=1.6, zorder=4)
        g2_pct = 100 * sub["Grade_High"].mean()
        sub_fu = sub[sub["MonthsFU"] > 0]
        rec_pct = 100 * sub_fu["Event_Rec"].mean()
        ax.text(xi, 5.45, f"G2:{g2_pct:.0f}%\nRec:{rec_pct:.0f}%", ha="center", va="top", fontsize=10.5, fontweight="bold",
                color=P["red_strong"] if g2_pct >= 50 else P["gray_dark"])
    p_int_log = hc3_df[(hc3_df["model"] == "Formal_twohit_interaction_RNA_ALX3") & (hc3_df["term"] == "Interaction")]["p_t"].iloc[0]
    p_g2_beta = hc3_df[(hc3_df["model"] == "AnteriorNF2q_beta") & (hc3_df["term"] == "Grade_High")]["p_t"].iloc[0]
    ax.set_xticks(range(len(th_order))); ax.set_xticklabels([l for _, l in th_order], fontsize=11.5)
    ax.set_ylim(0.85, 5.68)
    ax.set_ylabel("$\\it{ALX3}$ RNA [$\\log_2$(CPM+1)]")
    ax.set_title("Chr 1p13.3 loss & hypermethylation co-occurrence", fontsize=13.5)
    ax.legend(loc="lower left", fontsize=10.8, handletextpad=0.3)
    ax.text(0.98, 0.03, f"1p$\\times$hyper logRNA int.: $P$={p_int_log:.2f} (NS)\nWHO II on $\\beta$ adj. 1p: +0.140 ($P$={p_g2_beta:.3f})",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=10.2, fontweight="bold", color=P["ink"])
    panel_tag(ax, "c", x=-0.18)

    # Panel d: External Cross-Sectional Corroboration — Yale DNA/ChIP & Maas Visium
    gs_d = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_bot[0, 1], wspace=0.46, width_ratios=[0.92, 1.18])

    ax1 = fig.add_subplot(gs_d[0, 0])
    yd_f = yd[yd["region"] == "forebrain"].copy()
    yd_f["Grade_High"] = (pd.to_numeric(yd_f["WHO.Grade"], errors="coerce") >= 2).astype(int)
    yd_f["is_stpost"] = (yd_f["Location"] == "ST_post").astype(int)
    ax1.axhline(0.45, color=P["red_strong"], ls="--", lw=1.8)
    rng_d = np.random.default_rng(41)
    for gi, (glbl, gval) in enumerate([("WHO I\n(n=28)", 0), ("WHO II\n(n=9)", 1)]):
        sub = yd_f[yd_f["Grade_High"] == gval]
        for sp_v, col_s, mk_s, lbl_s in [(0, P["blue_main"], "o", "Strict ant."), (1, P["amber"], "s", "ST_post")]:
            vals = sub[sub["is_stpost"] == sp_v]["ALX3_All__source_processed"].values
            if len(vals) == 0: continue
            xs = gi + rng_d.uniform(-0.18, 0.18, size=len(vals))
            ax1.scatter(xs, vals, s=68, color=col_s, marker=mk_s, alpha=0.92, edgecolors=P["ink"], linewidths=0.9,
                        label=lbl_s if gi == 0 else None, zorder=3)
        all_v = sub["ALX3_All__source_processed"].values
        ax1.plot([gi - 0.26, gi + 0.26], [np.median(all_v), np.median(all_v)], color=P["ink"], lw=2.8, zorder=4)
    ax1.set_xticks([0, 1]); ax1.set_xticklabels(["WHO I\n(28)", "WHO II\n(9)"], fontsize=11.5)
    ax1.set_ylim(0.16, 0.79)
    ax1.set_ylabel("Yale $\\it{ALX3}$ meth. ($\\beta$)", fontsize=12.5)
    ax1.set_title("Yale ($n$=37)\n$\\rho$=+0.52, $P$=9.9e-4", fontsize=12.8)
    ax1.legend(loc="upper left", fontsize=10.2, handletextpad=0.2)
    ax1.text(0.98, 0.03, "ChIP SE loss (4/15):\n4/4 $\\it{NF2}$ ($P$=0.004)\n3/4 1p ($P$=0.009)", transform=ax1.transAxes,
             ha="right", va="bottom", fontsize=9.8, fontweight="bold")
    panel_tag(ax1, "d", x=-0.40)

    ax2 = fig.add_subplot(gs_d[0, 1])
    mc_groups = [
        ("ben-2", ["ben-2"], P["green_3"]),
        ("ben-1", ["ben-1"], P["blue_main"]),
        ("ben-3", ["ben-3"], P["blue_secondary"]),
        ("int", ["int-A", "int-B"], P["amber"]),
        ("mal", ["mal"], P["red_strong"]),
    ]
    ax2.axhline(np.log2(3.0), color=P["gray_mid"], ls=":", lw=1.7)
    for xi, (mlbl, mlist, col_m) in enumerate(mc_groups):
        vals = v37[v37["MC_bulk"].isin(mlist)]["ALX3_log2"].dropna().values
        xs = xi + rng_d.uniform(-0.17, 0.17, size=len(vals))
        ax2.scatter(xs, vals, s=66, color=col_m, alpha=0.92, edgecolors=P["ink"], linewidths=0.9, zorder=3)
        mu = vals.mean()
        ax2.plot([xi - 0.25, xi + 0.25], [mu, mu], color=P["ink"], lw=2.8, zorder=4)
        if len(vals) >= 5:
            se = vals.std(ddof=1) / np.sqrt(len(vals)); ci = stats.t.ppf(0.975, len(vals) - 1) * se
            ax2.errorbar(xi, mu, yerr=ci, fmt="none", ecolor=P["ink"], elinewidth=1.9, capsize=4.0, capthick=1.6, zorder=4)
    ax2.set_xticks(range(len(mc_groups)))
    ax2.set_xticklabels([f"{m}\n({v37['MC_bulk'].isin(ml).sum()})" for m, ml, _ in mc_groups], fontsize=10.5)
    ax2.set_ylim(-0.15, 6.85)
    ax2.set_ylabel("Visium $\\it{ALX3}$ [$\\log_2$(CPM+1)]", fontsize=12.5)
    ax2.set_title("GSE313694 ($n$=36; site unannot.)\n3/3 <2 CPM: WHO III mal", fontsize=12.2)
    ax2.text(0.05, np.log2(3.0) - 0.42, "2 CPM", fontsize=10.2, color=P["gray_dark"])

    save_f4p(fig, OUT_MAIN, "Fig6_Anterior_ALX3_Retention_vs_TwoHit_Erosion")


# ==============================================================================
# FIGURE 7: snRNA PARALOGS, 22q PROXY, INDEX-SPECIMEN ALX3, VISIUM & ENLARGED 7f
# ==============================================================================
def make_fig7():
    sn_maas = pd.read_csv(R19 / "atlas_chip_sn_spatial/SingleNucleus_All_HOX1_4_and_ALX3_BH_stats.csv")
    sn_lee68 = pd.read_csv(AUDIT / "cell_external/GSE278452_independent_68_tests.csv")
    cnv_sn = pd.read_csv(R19 / "atlas_chip_sn_spatial/GSE278452_patient_compartment_chr22q_chr1p_CNV.csv")
    mc_idx = pd.read_csv(V3 / "Maas21_IndexSpecimenOnly_ALX3_v3.csv")
    vis_bh = pd.read_csv(R19 / "atlas_chip_sn_spatial/Visium_UniqueTumor_Colocalization_BH12.csv")
    spots = pd.read_csv(R20 / "GSE299374_Spot_Maps_ALX3_MKI67.csv.gz")
    cnv29 = pd.read_csv(AUDIT / "cell_external/GSE299374_raw_recomputed_arm_expression.csv")
    gene29 = pd.read_csv(R20 / "GSE299374_NP104_vs_N202_Gene_Profile.csv")

    fig = plt.figure(figsize=(F4P_W, 21.8))
    gs_top = gridspec.GridSpec(1, 3, figure=fig, top=0.965, bottom=0.725, left=0.09, right=0.98, wspace=0.42, width_ratios=[1.28, 1.02, 0.98])
    gs_mid = gridspec.GridSpec(1, 2, figure=fig, top=0.655, bottom=0.445, left=0.09, right=0.98, wspace=0.44, width_ratios=[1.06, 0.98])
    gs_bot = gridspec.GridSpec(1, 1, figure=fig, top=0.382, bottom=0.056, left=0.145, right=0.985)

    # Panel a: Intra-Module HOX1-4 Paralog Dissociation + ALX3 (clean 51-test Maas & 68-test Lee)
    ax = fig.add_subplot(gs_top[0, 0])
    genes_a = ["ALX3", "HOXC4", "HOXB2", "HOXB3", "HOXA3", "HOXD3", "PECAM1"]
    m_sub = sn_maas[(sn_maas["Cohort"] == "GSE313693") & (sn_maas["Contrast"] == "neoplastic_vs_endothelial")].set_index("Gene")
    l_sub = sn_lee68[sn_lee68["Contrast"] == "Cancer_vs_Endothelial cells"].set_index("Gene")
    ya = np.arange(len(genes_a))[::-1]
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.6)
    for i, g in enumerate(genes_a):
        rm = m_sub.loc[g]; rl = l_sub.loc[g]
        cm = P["blue_main"] if rm.Mean_Diff_log2CPM1 >= 0 else P["red_strong"]
        ax.errorbar(rm.Mean_Diff_log2CPM1, ya[i] + 0.16,
                    xerr=[[rm.Mean_Diff_log2CPM1 - rm.CI95_low], [rm.CI95_high - rm.Mean_Diff_log2CPM1]],
                    fmt="o", color=cm, ecolor=cm, elinewidth=2.1, capsize=4.0, capthick=1.6,
                    markersize=8.0, markeredgecolor=P["ink"], markeredgewidth=0.9,
                    label="GSE313693 (n=20, BH51)" if i == 0 else None)
        q_m = rm.BH_q_cohort_all
        if q_m < 0.05:
            ax.text(rm.CI95_high + 0.22 if rm.Mean_Diff_log2CPM1 >= 0 else rm.CI95_low - 0.22, ya[i] + 0.16,
                    f"$q$={q_m:.3f}" if q_m >= 0.001 else f"$q$={q_m:.1e}",
                    va="center", ha="left" if rm.Mean_Diff_log2CPM1 >= 0 else "right", fontsize=10.2, fontweight="bold", color=cm)
        ax.scatter([rl.mean_diff], [ya[i] - 0.16], color=P["ink"], marker="^", s=72, alpha=0.88,
                   label="GSE278452 (n=7, BH68)" if i == 0 else None, zorder=4)
    ax.set_yticks(ya); ax.set_yticklabels([f"$\\it{{{g}}}$" for g in genes_a], fontsize=12.0)
    ax.set_xlabel("Neoplastic $-$ Endothelial [$\\log_2$(CPM+1)]", fontsize=12.5)
    ax.set_title("snRNA: neoplastic $\\it{ALX3}$/HOXB2–C4\nvs endothelial $\\it{HOXD3}$", fontsize=13.0)
    ax.set_xlim(-9.8, 7.0); ax.legend(loc="upper left", fontsize=10.2, handletextpad=0.25)
    panel_tag(ax, "a", x=-0.28)

    # Panel b: GSE278452 RNA chr22q Expression Ratio Proxy (CE02: not DNA CNV/clone proof!)
    ax = fig.add_subplot(gs_top[0, 1])
    cts_b = [("Cancer cells", "Cancer\n(37.5k)", P["blue_main"], "o"),
             ("Fibroblasts", "Fibro.\n(279)", P["amber"], "s"),
             ("Endothelial cells", "Endo.\n(714)", P["red_strong"], "^"),
             ("Macrophage", "Macro.\n(21.8k)", P["neutral"], "D")]
    piv22 = cnv_sn.pivot(index="Patient", columns="Cell_Type", values="chr22q_exp_log2Ratio")
    ax.axhline(0, color=P["gray_mid"], ls="--", lw=1.6)
    for pat in piv22.index:
        xs_l, ys_l = [], []
        for xi, (ck, _, _, _) in enumerate(cts_b):
            if np.isfinite(piv22.loc[pat, ck]):
                xs_l.append(xi); ys_l.append(piv22.loc[pat, ck])
        ax.plot(xs_l, ys_l, color=P["neutral"], lw=1.4, alpha=0.85, zorder=1)
    for xi, (ck, lbl, col, mk) in enumerate(cts_b):
        vals = piv22[ck].dropna().values
        ax.scatter(np.full(len(vals), xi), vals, s=78, color=col, marker=mk, edgecolors=P["ink"], linewidths=1.0, zorder=3)
        ax.plot([xi - 0.24, xi + 0.24], [np.median(vals), np.median(vals)], color=P["ink"], lw=2.8, zorder=4)
    ax.annotate("MEN02\n(low 22q ratio)", xy=(1.0, piv22.loc["MEN02", "Fibroblasts"]),
                xytext=(1.42, -1.08), fontsize=10.4, fontweight="bold", color=P["amber"],
                arrowprops=dict(arrowstyle="->", color=P["amber"], lw=1.4))
    ax.set_xticks(range(len(cts_b))); ax.set_xticklabels([l for _, l, _, _ in cts_b], fontsize=11.0)
    ax.set_ylabel("RNA chr22q UMI-frac. $\\log_2$ ratio", fontsize=12.0)
    ax.set_title("GSE278452 chr22q RNA proxy\n(Cancer vs Fibro $P$=0.047)", fontsize=12.8)
    ax.set_ylim(-1.28, 0.36)
    panel_tag(ax, "b", x=-0.34)

    # Panel c: STRICTLY Index-Specimen-Only GSE313693 Neoplastic ALX3 by index_MC (CE03/CE04/CE13!)
    ax = fig.add_subplot(gs_top[0, 2])
    order_mc = ["ben-1", "ben-2", "int-A", "int-B", "mal"]
    rng_c = np.random.default_rng(12)
    ax.axhline(np.log2(6.0), color=P["gray_mid"], ls=":", lw=1.6)
    for xi, mcl in enumerate(order_mc):
        sub_m = mc_idx[mc_idx["index_MC"] == mcl]
        for row in sub_m.itertuples():
            xj = xi + rng_c.uniform(-0.15, 0.15)
            if row.patient == "FFV6GL":
                ax.scatter([xj], [row.log2_cpm1_index], s=110, color=P["red_strong"], marker="D", edgecolors=P["ink"], linewidths=1.2, zorder=5)
                ax.annotate("FFV6GL\nHOXB2/B3+\n(post.-like)", xy=(xj, row.log2_cpm1_index), xytext=(xi + 0.45, 0.65),
                            fontsize=9.8, color=P["red_strong"], fontweight="bold",
                            arrowprops=dict(arrowstyle="->", color=P["red_strong"], lw=1.4))
            else:
                ax.scatter([xj], [row.log2_cpm1_index], s=70, color=P["blue_main"], alpha=0.92, edgecolors=P["ink"], linewidths=0.9, zorder=3)
        ys = sub_m["log2_cpm1_index"].values
        if len(ys) >= 2:
            ax.plot([xi - 0.24, xi + 0.24], [ys.mean(), ys.mean()], color=P["ink"], lw=2.8, zorder=4)
        if len(ys) >= 5:
            se = ys.std(ddof=1) / np.sqrt(len(ys)); ci = stats.t.ppf(0.975, len(ys) - 1) * se
            ax.errorbar(xi, ys.mean(), yerr=ci, fmt="none", ecolor=P["ink"], elinewidth=1.9, capsize=4.0, capthick=1.6, zorder=4)
    ax.set_xticks(range(len(order_mc)))
    ax.set_xticklabels([f"{m}\n({(mc_idx['index_MC']==m).sum()})" for m in order_mc], fontsize=10.5)
    ax.set_ylim(-0.18, 5.55)
    ax.set_ylabel("Index neoplastic $\\it{ALX3}$ [$\\log_2$(CPM+1)]", fontsize=12.0)
    ax.set_title("GSE313693 index spec. ($n$=21)\nVisium $n$=4 $\\log_2$ $r$=0.997", fontsize=12.6)
    ax.text(0.05, np.log2(6.0) - 0.34, "5 CPM", fontsize=10.2, color=P["gray_dark"])
    panel_tag(ax, "c", x=-0.36)

    # Panel d: Visium Spatial BH12 Colocalization (NO 'spot R^2 < 0.2%'; disclose >=10 spot gate & mean rho^2!)
    ax = fig.add_subplot(gs_mid[0, 0])
    niches = [("SSTR2", "$\\it{SSTR2}$\n(Tumor)"), ("Vascular_Endothelial", "Vascular\n(6-gene)"),
              ("Macrophage_Myeloid", "Macrophage\n(6-gene)"), ("CNS_Parenchyma", "CNS cortex\n(6-gene)")]
    feats_v = [("ALX3", "$\\it{ALX3}$ (n=36)", P["blue_main"], "o", 0.20),
               ("HOXD3", "$\\it{HOXD3}$ (n=29)", P["red_strong"], "^", 0.0),
               ("SET_HOX1_4", "HOX1–4 (n=39)", P["teal"], "s", -0.20)]
    yn = np.arange(len(niches))[::-1]
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.6)
    for fk, flbl, col, mk, dy in feats_v:
        sub_f = vis_bh[vis_bh["Feature"] == fk].set_index("Niche")
        for i, (nk, _) in enumerate(niches):
            r = sub_f.loc[nk]
            ax.errorbar(r.Mean_Partial_Rho, yn[i] + dy,
                        xerr=[[r.Mean_Partial_Rho - r.CI95_low], [r.CI95_high - r.Mean_Partial_Rho]],
                        fmt=mk, color=col, ecolor=col, elinewidth=2.1, capsize=4.0, capthick=1.6,
                        markersize=8.0, markeredgecolor=P["ink"], markeredgewidth=0.9,
                        label=flbl if i == 0 else None)
            if r.BH12_q < 0.05:
                xpos = r.CI95_high + 0.0045 if r.Mean_Partial_Rho >= 0 else r.CI95_low - 0.0045
                ax.text(xpos, yn[i] + dy, f"$q$={r.BH12_q:.1e}" if r.BH12_q < 0.001 else f"$q$={r.BH12_q:.3f}",
                        va="center", ha="left" if r.Mean_Partial_Rho >= 0 else "right", fontsize=10.5, fontweight="bold", color=col)
    ax.set_yticks(yn); ax.set_yticklabels([l for _, l in niches], fontsize=12.0)
    ax.set_xlabel("Within-section partial Spearman $\\rho$ (UMI-adj.)", fontsize=12.4)
    ax.set_title("Visium colocalization: 44 sections / 39 tumors (BH12)", fontsize=13.0)
    ax.set_xlim(-0.138, 0.138)
    ax.set_ylim(-1.05, 3.60)
    ax.legend(loc="upper left", fontsize=10.6, handletextpad=0.25,
              frameon=True, facecolor="white", edgecolor="none", framealpha=0.90)
    ax.text(0.98, 0.02, "42 (GSE313694) + 2 (GSE299374); $\\geq$10+ spot gate\n244,805 spots; $\\it{ALX3}$–$\\it{SSTR2}$ mean $\\rho^2$=0.50%",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=9.6, color=P["gray_dark"],
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.90, pad=1.5))
    panel_tag(ax, "d", x=-0.26)

    # Panel e: Descriptive Tumor-Spot Contrast NP21-104 vs N21-202 (RNA arm-ratio proxy INCL. chr1q; +0.1 CPM disclosed!)
    gs_e_top = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_mid[0, 1], wspace=0.50, width_ratios=[1.02, 1.05])
    ax_cnv = fig.add_subplot(gs_e_top[0, 0])
    d_cnv = cnv29[cnv29["Comparison"] == "Direct_NP21-104_vs_N21-202"].set_index("Arm")
    arms_show = ["chr1p13", "chr1p", "chr1q", "chr14q", "chr22q", "chr6q", "chr10q"]
    yc = np.arange(len(arms_show))[::-1]
    ax_cnv.axvline(0, color=P["gray_mid"], ls="--", lw=1.6)
    for i, a in enumerate(arms_show):
        val = float(d_cnv.loc[a, "Median_log2Ratio"])
        col_a = P["red_strong"] if val < -0.3 else P["neutral"]
        ax_cnv.barh(yc[i], val, height=0.64, color=col_a, edgecolor=P["ink"], linewidth=1.5, hatch="//" if val < -0.3 else None)
        ax_cnv.text(val - 0.05 if val < 0 else val + 0.05, yc[i], f"{val:+.2f}",
                    va="center", ha="right" if val < 0 else "left", fontsize=10.3,
                    color=P["red_strong"] if val < -0.3 else P["gray_dark"], fontweight="bold" if val < -0.3 else "normal")
    ax_cnv.set_yticks(yc); ax_cnv.set_yticklabels(arms_show, fontsize=11.2)
    ax_cnv.set_xlim(-1.45, 0.56)
    ax_cnv.set_xlabel("$\\log_2$(NP21-104 / N21-202)", fontsize=11.6)
    ax_cnv.set_title("RNA arm-ratio proxy\n($n$=1 tumor / state)", fontsize=12.4)
    panel_tag(ax_cnv, "e", x=-0.48)

    ax_fc = fig.add_subplot(gs_e_top[0, 1])
    gp = gene29.pivot(index="Gene", columns="Tumor", values="Tumor_CPM")
    genes_fc = ["ALX3", "UBL4B", "ALX4", "TFAP2B", "HOXB2", "NF2", "MKI67", "TOP2A", "FOXM1", "BIRC5"]
    fcs = [np.log2((gp.loc[g, "Meningioma1_NP21-104"] + 0.1) / (gp.loc[g, "Meningioma2_N21-202"] + 0.1)) for g in genes_fc]
    yf = np.arange(len(genes_fc))[::-1]
    ax_fc.axvline(0, color=P["gray_mid"], ls="--", lw=1.6)
    for i, (g, fc) in enumerate(zip(genes_fc, fcs)):
        col_f = P["red_strong"] if fc > 2.0 else (P["blue_main"] if fc < -2.0 else P["neutral"])
        ax_fc.barh(yf[i], fc, height=0.66, color=col_f, edgecolor=P["ink"], linewidth=1.4, hatch="//" if fc > 2.0 else None)
    ax_fc.set_yticks(yf); ax_fc.set_yticklabels([f"$\\it{{{g}}}$" for g in genes_fc], fontsize=11.0)
    ax_fc.set_xlim(-7.6, 5.8)
    ax_fc.set_xlabel("$\\log_2$FC (+0.1 CPM)", fontsize=11.6)
    ax_fc.set_title("Marker-selected spots:\n1p13 vs cell cycle", fontsize=12.4)

    # Panel f (KEEP ENLARGED full-width bottom row! Honest labels + exact 0.6 weight disclosed!)
    gs_f = gridspec.GridSpecFromSubplotSpec(2, 3, subplot_spec=gs_bot[0, 0], hspace=0.18, wspace=0.04)
    cm_tb = div_cmap(P["blue_main"], P["red_strong"])
    cm_al = seq_cmap_blue()
    cm_mk = seq_cmap_red()

    samples_f = [
        ("Meningioma2_N21-202", "N21-202\n($\\it{ALX3}$+,\nlow-$\\it{MKI67}$)"),
        ("Meningioma1_NP21-104", "NP21-104\n($\\it{ALX3}-$,\nhigh-$\\it{MKI67}$)"),
    ]
    for ri, (sk, slbl) in enumerate(samples_f):
        sub_s = spots[spots["unique_tumor"] == sk]
        tb_score = sub_s["SSTR2"].values - 0.6 * sub_s["MOD_CNS_Parenchyma"].values
        ax1 = fig.add_subplot(gs_f[ri, 0])
        sc1 = ax1.scatter(sub_s["pxl_col"], -sub_s["pxl_row"], c=tb_score, cmap=cm_tb, vmin=-6, vmax=6, s=11.0, rasterized=True)
        ax1.set_title(f"{slbl.splitlines()[0]}: tumor vs brain", fontsize=13.8, pad=6)
        ax1.axis("off"); ax1.set_aspect("equal")
        ax1.text(-0.05, 0.5, slbl, transform=ax1.transAxes, ha="right", va="center", fontsize=12.8, fontweight="bold",
                 color=P["blue_main"] if ri == 0 else P["red_strong"])
        if ri == 0:
            panel_tag(ax1, "f", x=-0.42, y=1.05)

        ax2 = fig.add_subplot(gs_f[ri, 1])
        pct_a = 100.0 * (sub_s["ALX3"].values > 0).mean()
        sc2 = ax2.scatter(sub_s["pxl_col"], -sub_s["pxl_row"], c=sub_s["ALX3"].values, cmap=cm_al, vmin=0, vmax=8, s=11.0, rasterized=True)
        ax2.set_title(f"$\\it{{ALX3}}$ ({pct_a:.1f}%+ spots)", fontsize=13.8, pad=6)
        ax2.axis("off"); ax2.set_aspect("equal")

        ax3 = fig.add_subplot(gs_f[ri, 2])
        mk_tum_pct = gene29[(gene29["Tumor"] == sk) & (gene29["Gene"] == "MKI67")]["Tumor_pct_pos"].iloc[0]
        sc3 = ax3.scatter(sub_s["pxl_col"], -sub_s["pxl_row"], c=sub_s["MKI67"].values, cmap=cm_mk, vmin=0, vmax=8, s=11.0, rasterized=True)
        ax3.set_title(f"$\\it{{MKI67}}$ ({mk_tum_pct:.1f}% $\\it{{SSTR2}}$+)", fontsize=13.8, pad=6)
        ax3.axis("off"); ax3.set_aspect("equal")

    for c_x, sc, clbl in [
        (0.185, sc1, "$\\it{SSTR2} - 0.6\\times$CNS"),
        (0.470, sc2, "$\\it{ALX3}$ [$\\log_2$(CPM+1)]"),
        (0.755, sc3, "$\\it{MKI67}$ [$\\log_2$(CPM+1)]"),
    ]:
        cax = fig.add_axes([c_x, 0.022, 0.20, 0.011])
        cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
        cb.set_label(clbl, fontsize=12.0)
        cb.ax.tick_params(labelsize=11.0)

    save_f4p(fig, OUT_MAIN, "Fig7_SingleNucleus_CNV_HOX_dissociation_and_Spatial")


def make_fig7f_standalone():
    """Generate the updated standalone enlarged 600-dpi PNG/PDF/SVG of Figure 7 Panel f."""
    spots = pd.read_csv(R20 / "GSE299374_Spot_Maps_ALX3_MKI67.csv.gz")
    gene29 = pd.read_csv(R20 / "GSE299374_NP104_vs_N202_Gene_Profile.csv")

    fig = plt.figure(figsize=(F4P_W, 9.6))
    gs = gridspec.GridSpec(2, 3, figure=fig, top=0.92, bottom=0.14, left=0.15, right=0.98, hspace=0.20, wspace=0.05)
    cm_tb = div_cmap(P["blue_main"], P["red_strong"])
    cm_al = seq_cmap_blue()
    cm_mk = seq_cmap_red()

    samples_f = [
        ("Meningioma2_N21-202", "N21-202\n($\\it{ALX3}$+,\nlow-$\\it{MKI67}$)"),
        ("Meningioma1_NP21-104", "NP21-104\n($\\it{ALX3}-$,\nhigh-$\\it{MKI67}$)"),
    ]
    for ri, (sk, slbl) in enumerate(samples_f):
        sub_s = spots[spots["unique_tumor"] == sk]
        tb_score = sub_s["SSTR2"].values - 0.6 * sub_s["MOD_CNS_Parenchyma"].values

        ax1 = fig.add_subplot(gs[ri, 0])
        sc1 = ax1.scatter(sub_s["pxl_col"], -sub_s["pxl_row"], c=tb_score, cmap=cm_tb, vmin=-6, vmax=6, s=18.0, rasterized=True)
        ax1.set_title(f"{slbl.splitlines()[0]}: tumor vs brain", fontsize=15.0, fontweight="bold", pad=8)
        ax1.axis("off"); ax1.set_aspect("equal")
        ax1.text(-0.06, 0.5, slbl, transform=ax1.transAxes, ha="right", va="center", fontsize=14.0, fontweight="bold",
                 color=P["blue_main"] if ri == 0 else P["red_strong"])
        if ri == 0:
            panel_tag(ax1, "f", x=-0.42, y=1.06)

        ax2 = fig.add_subplot(gs[ri, 1])
        pct_a = 100.0 * (sub_s["ALX3"].values > 0).mean()
        sc2 = ax2.scatter(sub_s["pxl_col"], -sub_s["pxl_row"], c=sub_s["ALX3"].values, cmap=cm_al, vmin=0, vmax=8, s=18.0, rasterized=True)
        ax2.set_title(f"$\\it{{ALX3}}$ ({pct_a:.1f}%+ spots)", fontsize=15.0, fontweight="bold", pad=8)
        ax2.axis("off"); ax2.set_aspect("equal")

        ax3 = fig.add_subplot(gs[ri, 2])
        mk_tum_pct = gene29[(gene29["Tumor"] == sk) & (gene29["Gene"] == "MKI67")]["Tumor_pct_pos"].iloc[0]
        sc3 = ax3.scatter(sub_s["pxl_col"], -sub_s["pxl_row"], c=sub_s["MKI67"].values, cmap=cm_mk, vmin=0, vmax=8, s=18.0, rasterized=True)
        ax3.set_title(f"$\\it{{MKI67}}$ ({mk_tum_pct:.1f}% $\\it{{SSTR2}}$+)", fontsize=15.0, fontweight="bold", pad=8)
        ax3.axis("off"); ax3.set_aspect("equal")

    for c_x, sc, clbl in [
        (0.185, sc1, "$\\it{SSTR2} - 0.6\\times$CNS"),
        (0.468, sc2, "$\\it{ALX3}$ [$\\log_2$(CPM+1)]"),
        (0.752, sc3, "$\\it{MKI67}$ [$\\log_2$(CPM+1)]"),
    ]:
        cax = fig.add_axes([c_x, 0.055, 0.20, 0.024])
        cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
        cb.set_label(clbl, fontsize=13.5)
        cb.ax.tick_params(labelsize=12.0)

    save_f4p(fig, OUT_MAIN, "Fig7f_GSE299374_Spatial_Maps_Enlarged")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    make_fig7()
    make_fig7f_standalone()
    print("=== ALL 7 MAIN FIGURES + ENLARGED FIG 7f (v3) COMPLETE ===", flush=True)
