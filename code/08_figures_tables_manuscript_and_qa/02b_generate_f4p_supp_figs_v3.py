"""
Revision 2026-11-20 v3 — Module 2B:
Regenerate ALL 9 Supplementary Figures (SuppFig. 1 - SuppFig. 9) strictly in
ChenLiu-1996/figures4papers style, incorporating EVERY audit correction from
results/manuscript_audit_20261120_v2 and results/revision_20261120_v3:
  - SuppFig. 1a: Accurate 1 SNP-concordant pair + SMH05 pair discordance disclosure (SP08)
  - SuppFig. 1b: Add Confirmed NF2-mut WHO I (n=17) exploratory sensitivity row (SP04)
  - SuppFig. 1c: Beta vs per-CpG mean M-value from independent_functional_forms.csv, exact B-spline df=3 (SP02/SP11)
  - SuppFig. 1d: Exact t36 HC3 CIs (replacing 1.96*SE) + All-annotated 284 CpGs disclosure (SP12)
  - SuppFig. 3b: Reported arm-call concordance (n=110) & mean-beta non-immune proxy (B16/B20)
  - SuppFig. 3c: Unified raw-Noob gene-aligned 71-CpG HOX1-4 control (replacing processed-beta) (SP13)
  - SuppFig. 4a: True robust limma All-Cranial n=83 RNA DE (B01)
  - SuppFig. 4b: Verified 782,798-CpG EWAS labeled best-CpG descriptive rank (B10)
  - SuppFig. 5c-d: Window-overlap observational occupancy labels (R01/R02)
  - SuppFig. 6a-c: HC3 use_t=True for LOTO & LOGO; n=104 29-partition scan & wild maxT P=0.093 (B02/B11)
  - SuppFig. 7a-c: Joint conditional MDE note, title-prefix shift labels (balanced arms), clean deduplicated primary-9 BH table (B14/B15/CE15)
  - SuppFig. 8a/c/d: Beta-bimodal / attenuated framing; Box calendar-day RFS + unified STR_known complete-case (n=55) same-exposure anterior Cox; posterior-like FFV6GL (B03/B04/B05/CE04)
  - SuppFig. 9b-c: Density-matched paired P=0.94 (not 1.00); ALX3 keep-last 0.945 (keep-first 0.933) & 300-boot purity CI disclosure (CE07/CE12/R07)
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from f4p_style_v3 import (
    F4P_W, OUT_SUPP, PALETTE, ROOT, apply_f4p_style,
    div_cmap, panel_tag, save_f4p, seq_cmap_blue, seq_cmap_red,
)

import matplotlib.gridspec as gridspec
import numpy as np
import pandas as pd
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
METH18 = ROOT / "results/reaudit_20261118/methylation"
BLK = ROOT / "results/reaudit_20261118/bulk_logic"
EXT = ROOT / "results/reaudit_20261118/external_rescue/corrected_metadata"
EXT18 = ROOT / "results/reaudit_20261118/external_rescue"
ROOT18 = ROOT / "results/reaudit_20261118/root"
SUPP17 = ROOT / "results/revision_20261117/support"

P = PALETTE
apply_f4p_style(font_size=14.5, axes_linewidth=2.2)


# ==============================================================================
# SUPP FIG 1: SPINAL QC, PLATFORM/COMPARTMENT/GRADE SENSITIVITY, NONLINEARITY, ISLANDS
# ==============================================================================
def make_sfig1():
    qc = pd.read_csv(METH17 / "GSE212449_all_sample_QC.csv")
    ff = pd.read_csv(AUDIT / "spinal/independent_functional_forms.csv")
    isl_v3 = pd.read_csv(V3 / "Spinal42_Island_Context_t36_v3.csv")
    g1_sp = pd.read_csv(AUDIT / "spinal/GRADE_I_spinal_HC3_audit_sensitivity.csv").set_index("subset")
    sp42 = pd.read_csv(R19 / "spinal_deep/Spinal42_merged_analysis_table.csv")

    fig = plt.figure(figsize=(F4P_W, 13.8))
    gs_top = gridspec.GridSpec(1, 2, figure=fig, top=0.95, bottom=0.55, left=0.08, right=0.98, wspace=0.54)
    gs_bot = gridspec.GridSpec(1, 2, figure=fig, top=0.43, bottom=0.07, left=0.08, right=0.98, wspace=0.40)

    # Panel a: Raw-IDAT Sample QC (n=65 arrays) — SP08 exact SNP pair disclosure
    ax = fig.add_subplot(gs_top[0, 0])
    is_fail = qc["sample_fail"].astype(str).str.lower() == "true"
    ax.scatter(qc.loc[~is_fail, "mean_detectionP"] * 1000, qc.loc[~is_fail, "fraction_detP_gt_0.01"] * 100,
               s=76, color=P["blue_main"], alpha=0.88, edgecolors=P["ink"], linewidths=0.9, label=f"Pass QC (n={(~is_fail).sum()})", zorder=3)
    ax.scatter(qc.loc[is_fail, "mean_detectionP"] * 1000, qc.loc[is_fail, "fraction_detP_gt_0.01"] * 100,
               s=140, color=P["red_strong"], marker="D", edgecolors=P["ink"], linewidths=1.3, label="Fail QC: SMH13rec (n=1)", zorder=4)
    ax.axhline(5.0, color=P["red_strong"], ls="--", lw=1.8)
    ax.axvline(10.0, color=P["red_strong"], ls="--", lw=1.8)
    fr = qc.loc[is_fail].iloc[0]
    ax.annotate("SMH13rec\n(detP=0.0135, 6.3% fail)",
                xy=(fr["mean_detectionP"] * 1000, fr["fraction_detP_gt_0.01"] * 100),
                xytext=(6.1, 4.0), fontsize=11.0, fontweight="bold", color=P["red_strong"],
                arrowprops=dict(arrowstyle="->", color=P["red_strong"], lw=1.5))
    ax.text(0.68, 0.22, "59-SNP check (2 title pairs):\nSMH06 pair concordant ($r$=0.982)\nSMH05 pair discordant ($r$=0.049)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=10.4, color=P["gray_dark"],
            bbox=dict(boxstyle="square,pad=0.22", facecolor="white", edgecolor="none", alpha=0.92), zorder=5)
    ax.set_xlabel("Mean detection $P$ ($\\times 10^{-3}$)")
    ax.set_ylabel("Failed probes (detP > 0.01, %)")
    ax.set_title("GSE212449 raw-IDAT sample QC ($n$ = 65)")
    ax.legend(loc="upper left", fontsize=11.2)
    panel_tag(ax, "a")

    # Panel b: Platform, WHO Grade I, & Within-Compartment Sensitivity (HC3 use_t=True!)
    ax = fig.add_subplot(gs_top[0, 1])

    def fit_slope_94(df_s, use_plat=True):
        terms = ["vertebra", "age", "Sex_M"]
        if df_s["Grade_High"].nunique() > 1:
            terms.append("Grade_High")
        if use_plat and df_s["Plat_EPIC"].nunique() > 1:
            terms.append("Plat_EPIC")
        m = smf.ols("HOX5_8_nonTSS ~ " + " + ".join(terms), data=df_s).fit(cov_type="HC3", use_t=True)
        ci = m.conf_int().loc["vertebra"]
        return float(m.params["vertebra"]), float(ci[0]), float(ci[1])

    rows_b = [
        (f"Primary $\\it{{NF2}}$/22q (n={len(sp42)})", *fit_slope_94(sp42), P["blue_main"]),
        (f"Confirmed $\\it{{NF2}}$-mut (n={(sp42.is_nf2_mut==1).sum()})", *fit_slope_94(sp42[sp42["is_nf2_mut"] == 1]), P["blue_secondary"]),
        ("$\\it{NF2}$/22q WHO I* (n=33)", float(g1_sp.loc["NF2_or22q_WHOI", "slope"]), float(g1_sp.loc["NF2_or22q_WHOI", "CI95_low"]), float(g1_sp.loc["NF2_or22q_WHOI", "CI95_high"]), P["blue_secondary"]),
        ("$\\it{NF2}$-mut WHO I* (n=17)", float(g1_sp.loc["NF2_sequence_mut_WHOI", "slope"]), float(g1_sp.loc["NF2_sequence_mut_WHOI", "CI95_low"]), float(g1_sp.loc["NF2_sequence_mut_WHOI", "CI95_high"]), P["teal"]),
        (f"450K only (n={(sp42.Plat_EPIC==0).sum()})", *fit_slope_94(sp42[sp42["Plat_EPIC"] == 0], False), P["teal"]),
        (f"EPIC only (n={(sp42.Plat_EPIC==1).sum()})", *fit_slope_94(sp42[sp42["Plat_EPIC"] == 1], False), P["teal"]),
        (f"Thoracic only, v 7.5–19 (n={((sp42.vertebra>=7.5)&(sp42.vertebra<=19)).sum()})", *fit_slope_94(sp42[(sp42["vertebra"] >= 7.5) & (sp42["vertebra"] <= 19)]), P["amber"]),
        (f"Mid–lower, v$\\geq$10 (n={(sp42.vertebra>=10).sum()})", *fit_slope_94(sp42[sp42["vertebra"] >= 10]), P["gray_mid"]),
        (f"Cervical only, v$\\leq$7 (n={(sp42.vertebra<=7).sum()})", *fit_slope_94(sp42[sp42["vertebra"] <= 7], False), P["gray_mid"]),
    ]
    yb = np.arange(len(rows_b))[::-1]
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.8)
    for i, (lbl, est, lo, hi, col) in enumerate(rows_b):
        ax.errorbar(est, yb[i], xerr=[[est - lo], [hi - est]], fmt="o", color=col, ecolor=col,
                    elinewidth=2.1, capsize=4.2, capthick=1.6, markersize=8.0, markeredgecolor=P["ink"], markeredgewidth=1.0)
    ax.set_yticks(yb); ax.set_yticklabels([r[0] for r in rows_b], fontsize=11.0)
    ax.set_xlabel("Adjusted HOX5–8 slope ($\\beta$ / vert.)")
    ax.set_title("Platform, WHO grade I & compartment sensitivity")
    panel_tag(ax, "b", x=-0.50)

    # Panel c: Linear vs Nonlinear Model Fit (beta vs per-CpG mean M-value; B-spline df=3 named accurately!)
    ax = fig.add_subplot(gs_bot[0, 0])
    m_order = [("linear", "Linear"), ("hinge7p5", "Hinge\nC7/T1"), ("discrete", "Discrete\nC/T/L"),
               ("hinge10", "Hinge\nT3"), ("bs3_actual_global_cubic", "B-spline\ndf=3"), ("linear_plus_discrete", "Linear+\nDiscrete")]
    b_nl = ff[ff["response"] == "score94"].set_index("model")
    m_nl = ff[ff["response"] == "meanCpGM"].set_index("model")
    xc = np.arange(len(m_order)); w = 0.36
    b_r2 = [float(b_nl.loc[k, "adj_R2"]) for k, _ in m_order]
    m_r2 = [float(m_nl.loc[k, "adj_R2"]) for k, _ in m_order]
    ax.bar(xc - w / 2, b_r2, width=w, color=P["blue_main"], edgecolor=P["ink"], lw=1.6, label="$\\beta$-value scale")
    ax.bar(xc + w / 2, m_r2, width=w, color=P["green_3"], edgecolor=P["ink"], lw=1.6, hatch="//", label="Mean per-CpG M-value")
    for i in range(1, len(m_order)):
        daic_b = float(b_nl.loc[m_order[i][0], "AIC"] - b_nl.loc["linear", "AIC"])
        ax.text(xc[i], max(b_r2[i], m_r2[i]) + 0.012, f"$\\Delta$AIC\n{daic_b:+.1f}", ha="center", va="bottom", fontsize=10.2, fontweight="bold")
    ax.set_xticks(xc); ax.set_xticklabels([l for _, l in m_order], fontsize=10.8)
    ax.set_ylim(0.50, 0.89)
    ax.set_ylabel("Adjusted $R^2$ (cov.-adjusted)")
    ax.set_title("Linear vs exploratory nonlinear forms")
    ax.legend(loc="upper left", fontsize=10.8)
    panel_tag(ax, "c")

    # Panel d: CpG Island -> Shore -> Shelf Intensification (ALL-annotated 284 CpGs; exact t36 CIs!)
    ax = fig.add_subplot(gs_bot[0, 1])
    mods_d = [
        ("HOX5_8_all11", "HOX5–8 all 11 (284 CpGs)", P["blue_main"], "o"),
        ("HOX5_8_ABC10", "HOX5–8 A/B/C only", P["teal"], "s"),
        ("HOXD1_10", "HOXD1–10 (positive)", P["red_strong"], "^"),
    ]
    bins_d = ["Island", "Shore", "Shelf", "OpenSea"]
    ax.axhline(0, color=P["gray_mid"], ls="--", lw=1.6)
    for mk_key, mlbl, col, mk in mods_d:
        sub = isl_v3[isl_v3["Module"] == mk_key].set_index("Island_Bin")
        xs_v, ys, errs = [], [], []
        for bi, bname in enumerate(bins_d):
            if bname in sub.index:
                xs_v.append(bi); ys.append(float(sub.loc[bname, "Adj_Slope_Beta"])); errs.append(float(sub.loc[bname, "CI95_t36_half"]))
        ax.errorbar(xs_v, ys, yerr=errs, fmt=f"-{mk}", color=col, ecolor=col, lw=2.4, elinewidth=2.0,
                    capsize=4.8, capthick=1.6, markersize=8.8, markeredgecolor=P["ink"], markeredgewidth=1.0, label=mlbl)
    ax.set_xticks(range(4))
    ax.set_xticklabels(["Island\n(146)", "Shore\n(113)", "Shelf\n(18)", "OpenSea\n(7)"], fontsize=11.5)
    ax.set_ylabel("Adjusted slope ($\\beta$ / vert.; 95% $t_{36}$ CI)")
    ax.set_title("All-CpG Island $\\rightarrow$ Shore $\\rightarrow$ Shelf slopes")
    ax.legend(loc="lower left", fontsize=10.6)
    panel_tag(ax, "d")

    save_f4p(fig, OUT_SUPP, "SuppFig1_Spinal_QC_nonlinearity_and_CpG_islands")


# ==============================================================================
# SUPP FIG 2: 39-HOX x 4-CONTEXT ATLAS + ALL-4-CONTEXT PARALOG INTERACTIONS
# ==============================================================================
def make_sfig2():
    g39 = pd.read_csv(METH18 / "spinal_39HOX_recomputed_gene_models.csv")
    par = pd.read_csv(METH18 / "spinal_paralog_recomputed_models.csv")

    fig = plt.figure(figsize=(F4P_W, 15.6))
    gs = gridspec.GridSpec(1, 2, figure=fig, left=0.10, right=0.97, top=0.95, bottom=0.07, wspace=0.44, width_ratios=[1.22, 1.0])

    ax = fig.add_subplot(gs[0, 0])
    sub42 = g39[g39["n"] == 42].copy()
    genes_39 = sorted(sub42["gene"].unique(), key=lambda g: (g[3], int(g[4:])))
    ctxs = list(sub42["context"].unique())
    ctx_ord = []
    for cp in ("All", "TSS", "nonTSS", "Body"):
        for c in ctxs:
            if cp.lower() in c.lower() and c not in ctx_ord:
                ctx_ord.append(c)
    ctx_ord = ctx_ord[:4]

    mat = np.full((len(genes_39), len(ctx_ord)), np.nan)
    sig = np.zeros((len(genes_39), len(ctx_ord)), dtype=bool)
    for ci, c in enumerate(ctx_ord):
        sc = sub42[sub42["context"] == c].copy()
        pvals = sc["p"].values
        order_p = np.argsort(pvals); qvals = np.empty_like(pvals); prev = 1.0
        for rk in range(len(pvals) - 1, -1, -1):
            ix = order_p[rk]; prev = min(prev, pvals[ix] * len(pvals) / (rk + 1)); qvals[ix] = prev
        sc["q39"] = qvals; sc_idx = sc.set_index("gene")
        for gi, g in enumerate(genes_39):
            if g in sc_idx.index:
                mat[gi, ci] = sc_idx.loc[g, "beta"]; sig[gi, ci] = sc_idx.loc[g, "q39"] < 0.05

    im = ax.imshow(mat, cmap=div_cmap(), vmin=-0.032, vmax=0.032, aspect="auto")
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_linewidth(1.8); sp.set_edgecolor(P["ink"])
    for gi in range(len(genes_39)):
        for ci in range(len(ctx_ord)):
            if sig[gi, ci]:
                col_t = "white" if abs(mat[gi, ci]) > 0.018 else P["ink"]
                ax.text(ci, gi, "*", ha="center", va="center", fontsize=14.0, fontweight="bold", color=col_t)
    for cl_prev in ("HOXA", "HOXB", "HOXC"):
        idx_div = max(i for i, g in enumerate(genes_39) if g.startswith(cl_prev))
        ax.axhline(idx_div + 0.5, color=P["ink"], lw=2.0)
    ax.set_xticks(range(len(ctx_ord))); ax.set_xticklabels([c.replace("_", "\n") for c in ctx_ord], fontsize=12.0)
    ax.set_yticks(range(len(genes_39))); ax.set_yticklabels([f"$\\it{{{g}}}$" for g in genes_39], fontsize=10.5)
    ax.set_title("39-HOX $\\times$ 4-context spinal slopes ($n$=42; *BH39 $q$<0.05)")
    cbar = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.03)
    cbar.set_label("Slope ($\\beta$ / vert.)", fontsize=12.5)
    panel_tag(ax, "a", x=-0.22)

    ax = fig.add_subplot(gs[0, 1])
    p_w = par["wild_p"].values
    ord_w = np.argsort(p_w); q_w = np.empty_like(p_w); prev = 1.0
    for rk in range(len(p_w) - 1, -1, -1):
        ix = ord_w[rk]; prev = min(prev, p_w[ix] * len(p_w) / (rk + 1)); q_w[ix] = prev
    par["wild_BH8"] = q_w

    ctx_names = list(par["context"].unique())
    yp = np.arange(len(ctx_names))[::-1]
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.8)
    for ci, cn in enumerate(ctx_names):
        for _, r in par[par["context"] == cn].iterrows():
            is_42 = int(r["n"]) == 42
            dy = 0.15 if is_42 else -0.15
            col = P["blue_main"] if is_42 else P["red_strong"]
            mk = "o" if is_42 else "^"
            ax.errorbar(r["beta"], yp[ci] + dy,
                        xerr=[[r["beta"] - r["ci_low"]], [r["ci_high"] - r["beta"]]],
                        fmt=mk, color=col, ecolor=col, elinewidth=2.3, capsize=4.8, capthick=1.8,
                        markersize=9.0, markeredgecolor=P["ink"], markeredgewidth=1.0,
                        label=(f"$\\it{{NF2}}$/22q (n=42)" if (ci == 0 and is_42) else (f"$\\it{{NF2}}$-mut (n=23)" if (ci == 0 and not is_42) else None)))
            ax.text(r["ci_high"] + 0.00020, yp[ci] + dy, f"BH8 $q$={r['wild_BH8']:.4f}" if r["wild_BH8"] < 0.01 else f"BH8 $q$={r['wild_BH8']:.3f}",
                    va="center", ha="left", fontsize=10.8, color=col, fontweight="bold" if r["wild_BH8"] < 0.05 else "normal")
    ax.set_yticks(yp); ax.set_yticklabels([c.replace("_", "\n") for c in ctx_names], fontsize=12.5)
    ax.set_xlim(-0.0018, 0.0070); ax.set_ylim(-0.65, 3.55)
    ax.set_xlabel("Vertebra $\\times$ paralog slope ($\\beta$/vert./paralog)")
    ax.set_title("Patient-level paralog interactions (wild BH8)")
    ax.legend(loc="upper right", fontsize=11.5)
    ax.text(0.42, 0.48, "All CpGs & TSS show\nsignificant positive\ninteraction; non-TSS &\nExact Body unresolved",
            transform=ax.transAxes, fontsize=11.0, color=P["gray_dark"], va="center")
    panel_tag(ax, "b", x=-0.26)

    save_f4p(fig, OUT_SUPP, "SuppFig2_Spinal_39HOX_atlas_and_all4_paralog_interactions")


# ==============================================================================
# SUPP FIG 3: BAYLOR SNP DEDUP, CNV/PROXY CONCORDANCE, RAW-NOOB CONTROLS, THORACIC N=2
# ==============================================================================
def make_sfig3():
    snp = pd.read_csv(R19 / "idat_genomics/Baylor110_SNP_betas.csv", index_col=0)
    cnv = pd.read_csv(R19 / "idat_genomics/Baylor110_rawIDAT_CNV_and_purity.csv")
    b110 = pd.read_csv(BLK / "Baylor110_fresh_scores_metadata.csv")
    s3c_v3 = pd.read_csv(V3 / "Spinal42_RawNoob_Controls_SuppFig3c_v3.csv")
    cpm = pd.read_pickle(BLK / "Baylor110_fresh_CPM.pkl")
    if cpm.shape[0] == 110 and cpm.shape[1] > 1000:
        cpm = cpm.T

    fig = plt.figure(figsize=(F4P_W, 13.4))
    gs_top = gridspec.GridSpec(1, 2, figure=fig, top=0.95, bottom=0.55, left=0.08, right=0.98, wspace=0.40)
    gs_bot = gridspec.GridSpec(1, 2, figure=fig, top=0.43, bottom=0.07, left=0.08, right=0.98, wspace=0.48)

    # Panel a: Baylor SNP Identity Distribution
    ax = fig.add_subplot(gs_top[0, 0])
    corr = np.corrcoef(snp.values.astype(float).T)
    r_vals = corr[np.triu_indices(corr.shape[0], k=1)]
    ax.hist(r_vals[r_vals < 0.85], bins=45, color=P["neutral"], edgecolor=P["ink"], lw=0.8, label="Unrelated pairs (5,993)")
    ax.axvline(0.90, color=P["red_strong"], ls="--", lw=1.8)
    ax.scatter([0.9810, 0.9381], [65, 65], color=P["red_strong"], marker="D", s=120, edgecolors=P["ink"], linewidths=1.2, zorder=5, label="Identical pairs (n=2)")
    ax.annotate("17-11 vs 17-34\n($r$=0.981; drop 17-34)", xy=(0.9810, 74), xytext=(0.45, 275),
                fontsize=11.0, fontweight="bold", color=P["red_strong"], arrowprops=dict(arrowstyle="->", color=P["red_strong"], lw=1.5))
    ax.annotate("17-08 vs 17-09\n($r$=0.938; 17-09 IV)", xy=(0.9381, 74), xytext=(0.38, 160),
                fontsize=10.8, fontweight="bold", color=P["amber"], arrowprops=dict(arrowstyle="->", color=P["amber"], lw=1.5))
    ax.set_xlabel("Pairwise SNP $\\beta$ Pearson $r$ (59 rs probes)")
    ax.set_ylabel("Number of tumor pairs")
    ax.set_title("Baylor raw-IDAT genetic deduplication ($110 \\rightarrow 104$)")
    ax.set_xlim(-0.55, 1.05); ax.legend(loc="upper left", fontsize=11.2)
    panel_tag(ax, "a")

    # Panel b: Reported Arm-Call Concordance (n=110) & Non-Immune Proxy (mean beta, n=104)
    gs_b = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_top[0, 1], wspace=0.44)
    b_m = b110.merge(cnv, left_on="Sample", right_on="Sample_Title", how="inner")
    ax1 = fig.add_subplot(gs_b[0, 0])
    rng = np.random.default_rng(13)
    for xi, (col_c, col_rep) in enumerate([("CNV_1p", "Ch1pLoss_Clean"), ("CNV_22q", "Has_Chr22Loss")]):
        for st, off, col in [(False, -0.16, P["blue_main"]), (True, 0.16, P["red_strong"])]:
            mask = (b_m[col_rep].astype(str) == ("Y" if st else "N")) if col_rep == "Ch1pLoss_Clean" else (b_m[col_rep].astype(bool) == st)
            ys = b_m.loc[mask, col_c].dropna().values
            xs = xi + off + rng.uniform(-0.07, 0.07, size=len(ys))
            ax1.scatter(xs, ys, s=38, color=col, alpha=0.85, edgecolors=P["ink"], linewidths=0.5, label=("Intact" if not st else "Loss") if xi == 0 else None)
    ax1.axhline(0, color=P["gray_mid"], ls="--", lw=1.5)
    ax1.set_xticks([0, 1]); ax1.set_xticklabels(["chr1p\nAUC 0.999", "chr22q\nAUC 0.994"], fontsize=11.0)
    ax1.set_ylabel("IDAT $\\log_2$ ratio", fontsize=12.5); ax1.set_title("Arm concordance (n=110)", fontsize=12.8)
    ax1.legend(loc="lower left", fontsize=10.5)
    panel_tag(ax1, "b", x=-0.38)

    ax2 = fig.add_subplot(gs_b[0, 1])
    b104_ids = set(pd.read_csv(R19 / "cranial_deep/Baylor104_survival_input.csv")["Sample"])
    b_m104 = b_m[b_m["Sample"].isin(b104_ids)].copy()
    pure_mac = ["PTPRC","CD68","CD163","CSF1R","C1QA","C1QB","C1QC","AIF1","TYROBP","ITGAM"]
    mac_log = np.log2(cpm.loc[[g for g in pure_mac if g in cpm.index], b_m104["Sample"].values] + 1.0).mean(axis=0).values
    imp = b_m104["Meth_Immune_Fraction_Proxy"].values
    ax2.scatter(imp, mac_log, s=52, color=P["teal"], alpha=0.88, edgecolors=P["ink"], linewidths=0.7)
    rho_p, p_p = stats.spearmanr(imp, mac_log)
    ax2.text(0.04, 0.95, f"$n$=104; $\\rho$={rho_p:.3f}\n$P$={p_p:.1e}", transform=ax2.transAxes, va="top", fontsize=10.8, fontweight="bold")
    ax2.set_xlabel("Immune proxy (1 $-$ mean $\\beta$)", fontsize=11.8); ax2.set_ylabel("Pure Mac RNA (10 genes)", fontsize=12.0)
    ax2.set_title("Immune proxy check", fontsize=12.8)

    # Panel c: UNIFIED Raw-Noob Gene-Aligned Spinal Specificity Controls (SP13 FIXED!)
    ax = fig.add_subplot(gs_bot[0, 0])
    cols_s3c = [P["blue_main"], P["blue_secondary"], P["gray_mid"], P["gray_mid"], P["gray_mid"], P["red_strong"]]
    yc = np.arange(len(s3c_v3))[::-1]
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.6)
    for i, (r, col) in enumerate(zip(s3c_v3.itertuples(), cols_s3c)):
        ax.errorbar(r.beta, yc[i], xerr=[[r.beta - r.ci_low], [r.ci_high - r.beta]], fmt="o", color=col, ecolor=col,
                    elinewidth=2.3, capsize=4.5, capthick=1.8, markersize=8.5, markeredgecolor=P["ink"], markeredgewidth=1.0)
    lbls_s3c = [
        "HOX5–8 non-TSS (94)",
        "HOX5–8 A/B/C (93)",
        "$\\it{ALX3}$ locus (20)",
        "HOX1–4 raw non-TSS (71)",
        "HOX9–13 non-TSS (105)",
        "HOXD1–10 non-TSS (31)",
    ]
    ax.set_yticks(yc); ax.set_yticklabels(lbls_s3c, fontsize=11.8)
    ax.set_xlabel("Adjusted spinal slope ($\\beta$ / vert.; $n$ = 42)")
    ax.set_title("Spinal specificity (unified raw-Noob controls)")
    panel_tag(ax, "c", x=-0.44)

    # Panel d: Baylor Descriptive Thoracic Spinal (n=2, points only, NO CI!)
    ax = fig.add_subplot(gs_bot[0, 1])
    b110_t = b110[b110["Sample"] != "17-34"].copy()
    def site_tier_sp(r):
        loc = str(r["Location_Clean"]).lower()
        if "spinal" in loc or "thoracic" in loc: return "Thoracic\nspinal"
        if "ventric" in loc: return "Ventricular"
        et = str(r["Embryo_Tier"])
        if et == "Core_NC": return "Anterior"
        if et == "Core_MES_Cranial": return "Posterior"
        return "Interface"
    b110_t["Tier_Sp"] = b110_t.apply(site_tier_sp, axis=1)
    ord_t = ["Anterior", "Interface", "Posterior", "Thoracic\nspinal"]
    for xi, tk in enumerate(ord_t):
        ys = b110_t[b110_t["Tier_Sp"] == tk]["HOX_Thoracic_5_8_Z"].dropna().values
        xs = xi + rng.uniform(-0.15, 0.15, size=len(ys))
        col = P["red_strong"] if "Thoracic" in tk else P["blue_main"]
        ax.scatter(xs, ys, s=135 if "Thoracic" in tk else 72, color=col, marker="D" if "Thoracic" in tk else "o",
                   alpha=0.90, edgecolors=P["ink"], linewidths=1.0, zorder=3)
        if len(ys) >= 5:
            mu = ys.mean(); se = ys.std(ddof=1) / np.sqrt(len(ys))
            ax.plot([xi - 0.25, xi + 0.25], [mu, mu], color=P["ink"], lw=2.8, zorder=4)
            ax.errorbar(xi, mu, yerr=stats.t.ppf(0.975, len(ys) - 1) * se, fmt="none", ecolor=P["ink"], elinewidth=2.0, capsize=4.5, capthick=1.6, zorder=4)
    ax.set_xticks(range(len(ord_t)))
    ax.set_xticklabels([f"{t}\n(n={(b110_t.Tier_Sp==t).sum()})" for t in ord_t], fontsize=11.8)
    ax.set_ylabel("HOX5–8 RNA score (mean gene $Z$)")
    ax.set_title("Baylor descriptive thoracic spinal ($n$ = 2, no CI)")
    ax.text(3.0, 4.35, "Points only\n($n$ < 5)", ha="center", va="top", fontsize=11.0, fontweight="bold", color=P["red_strong"])
    panel_tag(ax, "d")

    save_f4p(fig, OUT_SUPP, "SuppFig3_Baylor_SNP_CNV_purity_and_spinal_controls")


# ==============================================================================
# SUPP FIG 4: ALL-CRANIAL TRUE LIMMA DE & 782,798-CpG EWAS + WHO GRADE I + CHR 1P
# ==============================================================================
def make_sfig4():
    de_all = pd.read_csv(AUDIT / "bulk/RNA_true_limma_AP83_trendFALSE.csv")
    ew_all = pd.read_csv(AUDIT / "bulk/full_Baylor_EWAS/AllCranial83_all_gene_descriptive_ranks.csv.gz")
    b104 = pd.read_csv(R19 / "cranial_deep/Baylor104_survival_input.csv")

    fig = plt.figure(figsize=(F4P_W, 13.6))
    gs_top = gridspec.GridSpec(1, 2, figure=fig, top=0.95, bottom=0.55, left=0.11, right=0.98, wspace=0.44)
    gs_bot = gridspec.GridSpec(1, 2, figure=fig, top=0.43, bottom=0.07, left=0.10, right=0.98, wspace=0.40)
    rng = np.random.default_rng(29)
    hi_genes = {"ALX3", "ALX4", "UBL4B", "SLC6A17", "HOXA2", "HOXA3", "HOXB3", "ALX1", "TFAP2A", "TFAP2B"}

    # Panel a: All-Cranial TRUE robust limma RNA DE Top 15 (B01!)
    ax = fig.add_subplot(gs_top[0, 0])
    t15 = de_all.head(15).iloc[::-1]; ya = np.arange(len(t15))
    cols = [(P["blue_main"] if r.logFC > 0 else P["red_strong"]) if r.Gene in hi_genes else P["neutral"] for r in t15.itertuples()]
    bars = ax.barh(ya, -np.log10(t15["adj.P.Val"].values), color=cols, edgecolor=P["ink"], lw=1.5, height=0.70)
    for bar, r in zip(bars, t15.itertuples()):
        if r.Gene in hi_genes and r.logFC < 0:
            bar.set_hatch("//")
    ax.axvline(-np.log10(0.05), color=P["gray_mid"], ls="--", lw=1.6)
    ax.set_yticks(ya)
    ax.set_yticklabels([f"$\\it{{{r.Gene}}}$ (#{int(r.rank)})" if r.Gene in hi_genes else f"{r.Gene} (#{int(r.rank)})" for r in t15.itertuples()], fontsize=11.2)
    ax.set_xlabel("$-\\log_{10}$(robust $\\it{limma}$ BH FDR)")
    ax.set_title("All-cranial $\\it{limma}$ RNA DE (15,826 genes; $n$=83)")
    panel_tag(ax, "a", x=-0.32)

    # Panel b: All-Cranial Verified 782,798-CpG EWAS Top 15 (Best-CpG descriptive rank!)
    ax = fig.add_subplot(gs_top[0, 1])
    e15 = ew_all.head(15).iloc[::-1]; yb = np.arange(len(e15))
    cols_e = [(P["blue_main"] if r.Median_Delta_Beta < 0 else P["red_strong"]) if r.Gene in hi_genes else P["neutral"] for r in e15.itertuples()]
    bars_e = ax.barh(yb, -np.log10(e15["Best_CpG_BH_FDR"].values), color=cols_e, edgecolor=P["ink"], lw=1.5, height=0.70)
    for bar, r in zip(bars_e, e15.itertuples()):
        if r.Gene in hi_genes and r.Median_Delta_Beta >= 0:
            bar.set_hatch("//")
    ax.axvline(-np.log10(0.05), color=P["gray_mid"], ls="--", lw=1.6)
    ax.set_yticks(yb)
    ax.set_yticklabels([f"$\\it{{{r.Gene}}}$ (#{int(r.Gene_Rank)})" if r.Gene in hi_genes else f"{r.Gene} (#{int(r.Gene_Rank)})" for r in e15.itertuples()], fontsize=11.2)
    ax.set_xlabel("Best CpG $-\\log_{10}$(782,798-CpG BH FDR)")
    ax.set_title("All-cranial EWAS (best-CpG desc. rank; $n$=83)")
    hnds = [
        Patch(facecolor=P["blue_main"], edgecolor=P["ink"], lw=1.4, label="Ant. hypometh. ($\\it{ALX3/4}$)"),
        Patch(facecolor=P["red_strong"], edgecolor=P["ink"], lw=1.4, hatch="//", label="Ant. hypermeth. ($\\it{TFAP2B/A, ALX1}$)"),
    ]
    ax.legend(handles=hnds, loc="lower right", fontsize=10.5)
    panel_tag(ax, "b", x=-0.32)

    # Panel c: WHO Grade I Restriction
    gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_bot[0, 0], wspace=0.44)
    g1 = b104[(b104["Grade_High"] == 0) & (b104["Op_Site_3tier"].isin(["Anterior", "Posterior"]))].copy()
    for si, (col_y, ylbl, ttl) in enumerate([("RNA_ALX3", "$\\it{ALX3}$ RNA [$\\log_2$(CPM+1)]", "WHO I: RNA"),
                                            ("ALX3_All_Beta", "$\\it{ALX3}$ meth. ($\\beta$)", "WHO I: meth.")]):
        ax = fig.add_subplot(gs_c[0, si])
        for xi, (st, col) in enumerate([("Anterior", P["blue_main"]), ("Posterior", P["red_strong"])]):
            ys = g1[g1["Op_Site_3tier"] == st][col_y].dropna().values
            xs = xi + rng.uniform(-0.16, 0.16, size=len(ys))
            ax.scatter(xs, ys, s=66, color=col, alpha=0.90, edgecolors=P["ink"], lw=0.9, zorder=3)
            mu = ys.mean(); se = ys.std(ddof=1) / np.sqrt(len(ys))
            ax.plot([xi - 0.25, xi + 0.25], [mu, mu], color=P["ink"], lw=2.8, zorder=4)
            ax.errorbar(xi, mu, yerr=stats.t.ppf(0.975, len(ys) - 1) * se, fmt="none", ecolor=P["ink"], elinewidth=2.0, capsize=4.5, capthick=1.6, zorder=4)
        p_mw = stats.mannwhitneyu(g1[g1["Op_Site_3tier"] == "Anterior"][col_y].dropna(),
                                  g1[g1["Op_Site_3tier"] == "Posterior"][col_y].dropna()).pvalue
        ax.set_xticks([0, 1])
        ax.set_xticklabels([f"Ant\n({(g1.Op_Site_3tier=='Anterior').sum()})", f"Post\n({(g1.Op_Site_3tier=='Posterior').sum()})"], fontsize=11.5)
        ax.set_ylabel(ylbl, fontsize=12.2); ax.set_title(f"{ttl}\n(MW $P$={p_mw:.1e})", fontsize=13.0)
        if si == 0:
            panel_tag(ax, "c", x=-0.46)

    # Panel d: ALX3 Methylation by Site & chr1p within NF2/22q
    ax = fig.add_subplot(gs_bot[0, 1])
    n22 = b104[(b104["NF2_22q"] == 1) & (b104["Op_Site_3tier"].isin(["Anterior", "Posterior"]))].copy()
    grps = [
        ("Ant\n1p-intact", n22[(n22["Op_Site_3tier"] == "Anterior") & (n22["Loss1p"] == 0)], P["blue_main"], "o"),
        ("Ant\n1p-loss", n22[(n22["Op_Site_3tier"] == "Anterior") & (n22["Loss1p"] == 1)], P["blue_secondary"], "s"),
        ("Post\n1p-intact", n22[(n22["Op_Site_3tier"] == "Posterior") & (n22["Loss1p"] == 0)], P["red_strong"], "^"),
        ("Post\n1p-loss", n22[(n22["Op_Site_3tier"] == "Posterior") & (n22["Loss1p"] == 1)], P["red_2"], "D"),
    ]
    for xi, (glbl, gdf, col, mk) in enumerate(grps):
        ys = gdf["ALX3_All_Beta"].dropna().values
        xs = xi + rng.uniform(-0.15, 0.15, size=len(ys))
        ax.scatter(xs, ys, s=78, color=col, marker=mk, edgecolors=P["ink"], lw=0.95, alpha=0.92, zorder=3)
        mu = ys.mean()
        ax.plot([xi - 0.25, xi + 0.25], [mu, mu], color=P["ink"], lw=2.8, zorder=4)
        if len(ys) >= 5:
            se = ys.std(ddof=1) / np.sqrt(len(ys))
            ax.errorbar(xi, mu, yerr=stats.t.ppf(0.975, len(ys) - 1) * se, fmt="none", ecolor=P["ink"], elinewidth=2.0, capsize=4.5, capthick=1.6, zorder=4)
    p_1p_m = stats.mannwhitneyu(grps[0][1]["ALX3_All_Beta"].dropna(), grps[1][1]["ALX3_All_Beta"].dropna()).pvalue
    ax.set_xticks(range(len(grps))); ax.set_xticklabels([f"{g[0]}\n(n={len(g[1])})" for g in grps], fontsize=11.8)
    ax.set_ylabel("$\\it{ALX3}$ locus methylation ($\\beta$)")
    ax.set_title(f"$\\it{{ALX3}}$ meth. by chr1p ($\\it{{NF2}}$/22q; Ant 1p $P$={p_1p_m:.3f})")
    ax.set_ylim(0.15, 0.74)
    panel_tag(ax, "d")

    save_f4p(fig, OUT_SUPP, "SuppFig4_AllCranial_GW_DE_EWAS_GradeI_and_1p")


# ==============================================================================
# SUPP FIG 5: YALE DUAL-PROBE, COMPLETE 96 DRIVERxSITE MATRIX, CHIP-SEQ OCCUPANCY
# ==============================================================================
def make_sfig5():
    p5a = pd.read_csv(EXT / "Figure_S5_A_source.csv")
    y_rna = pd.read_csv(EXT / "GSE84263_corrected_sample_scores.csv")
    chip_u = pd.read_csv(R19 / "atlas_chip_sn_spatial/Yale_ChIPseq_H3K27ac_unique_tumors.csv")
    chip_all = pd.read_csv(R19 / "atlas_chip_sn_spatial/Yale_ChIPseq_H3K27me3_H3K27ac_locus_occupancy.csv")

    fig = plt.figure(figsize=(F4P_W, 14.4))
    gs_top = gridspec.GridSpec(1, 2, figure=fig, top=0.95, bottom=0.58, left=0.09, right=0.98, wspace=0.40)
    gs_bot = gridspec.GridSpec(1, 2, figure=fig, top=0.45, bottom=0.10, left=0.09, right=0.98, wspace=0.46, width_ratios=[1.25, 1.0])

    ax = fig.add_subplot(gs_top[0, 0])
    m5a = p5a.merge(y_rna[["GSM", "region"]], on="GSM", how="inner")
    for reg, col, mk, lbl in [("forebrain", P["blue_main"], "o", "Forebrain (n=49)"),
                              ("posterior_fossa", P["red_strong"], "^", "Posterior fossa (n=7)"),
                              ("excluded", P["neutral"], "s", "Intermediate/other")]:
        sub = m5a[m5a["region"] == reg]
        if len(sub) == 0: continue
        ax.scatter(sub["ILMN_1729325"], sub["ILMN_2191902"], s=74, color=col, marker=mk, alpha=0.90,
                   edgecolors=P["ink"], lw=0.9, label=f"{lbl} (n={len(sub)})" if reg == "excluded" else lbl, zorder=4 if reg != "excluded" else 2)
    rho_ab, p_ab = stats.spearmanr(m5a["ILMN_1729325"], m5a["ILMN_2191902"])
    ax.text(0.04, 0.95, f"$n$ = {len(m5a)}; $\\rho$ = {rho_ab:.3f}\n$P$ = {p_ab:.1e}", transform=ax.transAxes, va="top", fontsize=11.8, fontweight="bold")
    ax.set_xlabel("Probe ILMN_1729325 ($\\log_2$ signal)"); ax.set_ylabel("Probe ILMN_2191902 ($\\log_2$ signal)")
    ax.set_title("GSE84263 dual-probe $\\it{ALX3}$ floor concordance")
    ax.legend(loc="lower right", fontsize=11.0)
    panel_tag(ax, "a")

    ax = fig.add_subplot(gs_top[0, 1])
    y96 = y_rna[y_rna["Location"].notna()].copy()
    def loc_grp(s):
        s = str(s)
        if s in ("ASB", "ASB_STANT", "ST_ant", "ST_mid_ant"): return "Ant./\nFront."
        if s.startswith("MSB"): return "Middle\nSB"
        if s in ("ST_mid_post", "ST_post"): return "ST_post"
        if s in ("Tentorial", "ST_mid_tent"): return "Tent."
        if s in ("PF_antmed", "PF*", "CPA"): return "Post.\nfossa"
        return "Other"
    def drv_grp(s):
        s = str(s)
        if "NF2" in s or "22" in s: return "NF2/22q"
        if "TRAF7" in s and "KLF4" in s: return "KLF4/TRAF7"
        if "AKT1" in s: return "AKT1/TRAF7"
        if "SMO" in s: return "SMO"
        if "POLR2A" in s: return "POLR2A"
        if "PIK3CA" in s: return "PIK3CA"
        return "Other/Unk"
    y96["LG"] = y96["Location"].map(loc_grp); y96["DG"] = y96["Mutation"].map(drv_grp)
    lg_ord = ["Ant./\nFront.", "Middle\nSB", "ST_post", "Tent.", "Post.\nfossa", "Other"]
    dg_ord = ["NF2/22q", "KLF4/TRAF7", "AKT1/TRAF7", "SMO", "POLR2A", "PIK3CA", "Other/Unk"]
    ct = pd.crosstab(y96["DG"], y96["LG"]).reindex(index=dg_ord, columns=lg_ord, fill_value=0)
    assert int(ct.values.sum()) == 96
    ax.imshow(ct.values, cmap=seq_cmap_blue(), aspect="auto", vmin=0, vmax=ct.values.max() + 2)
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_linewidth(1.8); sp.set_edgecolor(P["ink"])
    for r in range(ct.shape[0]):
        for c in range(ct.shape[1]):
            v = ct.values[r, c]
            ax.text(c, r, str(v), ha="center", va="center", fontsize=12.0,
                    color="white" if v >= 10 else (P["ink"] if v > 0 else P["neutral"]),
                    fontweight="bold" if v > 0 else "normal")
    ax.set_xticks(range(len(lg_ord))); ax.set_xticklabels(lg_ord, fontsize=10.8)
    ax.set_yticks(range(len(dg_ord))); ax.set_yticklabels(dg_ord, fontsize=11.5)
    ax.set_title("GSE84263 complete driver $\\times$ site ($n$ = 96)")
    panel_tag(ax, "b", x=-0.26)

    ax = fig.add_subplot(gs_bot[0, 0])
    dura_rows = pd.DataFrame([
        {"Sample_ID": "DURA-1", "Clin_Location": "Normal_Dura", "ALX3_present": 1, "TFAP2A_present": 0, "TFAP2B_present": 0, "HOXA1_4_present": 0, "HOXB1_4_present": 0, "HOXD1_4_present": 0},
        {"Sample_ID": "DURA-2", "Clin_Location": "Normal_Dura", "ALX3_present": 1, "TFAP2A_present": 0, "TFAP2B_present": 0, "HOXA1_4_present": 0, "HOXB1_4_present": 0, "HOXD1_4_present": 0},
    ])
    ac_df = pd.concat([dura_rows, chip_u], ignore_index=True)
    site_rank = {"Normal_Dura": 0, "ASB": 1, "ST_ant": 2, "ST_mid_ant": 3, "MSB_lat": 4, "MSB_mid": 4, "MSB_med": 4, "ST_post": 5, "Ventricular": 6, "PF_antmed": 7, "PF_postlat": 8}
    ac_df["sr"] = ac_df["Clin_Location"].map(lambda x: site_rank.get(str(x), 9))
    ac_df = ac_df.sort_values(["sr", "Sample_ID"]).reset_index(drop=True)
    loci_ac = ["ALX3_present", "TFAP2A_present", "TFAP2B_present", "HOXA1_4_present", "HOXB1_4_present", "HOXD1_4_present"]
    mat_ac = ac_df[loci_ac].values.T
    ax.imshow(mat_ac, cmap=mcolors.ListedColormap(["#F2F4F7", P["blue_main"]]), aspect="auto", vmin=0, vmax=1)
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_linewidth(1.8); sp.set_edgecolor(P["ink"])
    for j in range(len(ac_df)):
        if ac_df.loc[j, "HOXB1_4_present"] == 1:
            ax.add_patch(plt.Rectangle((j - 0.5, 4 - 0.5), 1, 1, facecolor=P["red_strong"], edgecolor="white", lw=1.2))
        if ac_df.loc[j, "ALX3_present"] == 1:
            ax.add_patch(plt.Rectangle((j - 0.5, 0 - 0.5), 1, 1, facecolor=P["teal"] if ac_df.loc[j, "Clin_Location"] == "Normal_Dura" else P["blue_main"], edgecolor="white", lw=1.2))
    for xdiv in [1.5, 15.5, 19.5, 22.5]:
        ax.axvline(xdiv, color=P["ink"], lw=2.0)
    ax.set_yticks(range(6)); ax.set_yticklabels(["$\\it{ALX3}$", "$\\it{TFAP2A}$", "$\\it{TFAP2B}$", "HOXA1–4", "HOXB1–4", "HOXD1–4"], fontsize=12.0)
    ax.set_xticks(range(len(ac_df)))
    ax.set_xticklabels([f"{r.Sample_ID} ({str(r.Clin_Location).replace('Normal_Dura','Dura').replace('Ventricular','Vent').replace('PF_antmed','PF').replace('PF_postlat','PF')})" for r in ac_df.itertuples()],
                       rotation=90, fontsize=8.8)
    ax.set_title("H3K27ac SE calls (24 tumors + 2 dura; $\\it{ALX3}$ $P$=0.026; HOXB $P$=0.011)", fontsize=12.2)
    panel_tag(ax, "c", x=-0.18)

    ax = fig.add_subplot(gs_bot[0, 1])
    k27 = chip_all[chip_all["Dataset"] == "GSE92558"].copy()
    k27["sr"] = k27["Clin_Location"].map(lambda x: site_rank.get(str(x), 9))
    k27 = k27.sort_values(["sr", "Sample_ID"]).reset_index(drop=True)
    bp_cols = ["ALX3_bp", "TFAP2A_bp", "TFAP2B_bp", "HOXA1_4_bp", "HOXB1_4_bp", "HOXC4_6_bp", "HOXD1_4_bp", "HOXA5_8_bp", "HOXB5_8_bp"]
    bp_lbls = ["$\\it{ALX3}$", "$\\it{TFAP2A}$", "$\\it{TFAP2B}$", "HOXA1–4", "HOXB1–4", "HOXC4–6", "HOXD1–4", "HOXA5–8", "HOXB5–8"]
    mat_k = k27[bp_cols].values.T / 1000.0
    im_k = ax.imshow(mat_k, cmap=seq_cmap_red(), aspect="auto", vmin=0, vmax=85)
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_linewidth(1.8); sp.set_edgecolor(P["ink"])
    for r in range(mat_k.shape[0]):
        for c in range(mat_k.shape[1]):
            v = mat_k[r, c]
            ax.text(c, r, f"{v:.0f}" if v >= 1 else "0", ha="center", va="center", fontsize=11.0,
                    fontweight="bold" if v >= 20 else "normal", color="white" if v > 46 else P["ink"])
    ax.set_yticks(range(len(bp_lbls))); ax.set_yticklabels(bp_lbls, fontsize=11.8)
    ax.set_xticks(range(len(k27)))
    ax.set_xticklabels([f"{r.Sample_ID}\n({str(r.Clin_Location).replace('Ventricular','Vent').replace('PF_antmed','PF').replace('ST_mid_ant','ST_ma')})" for r in k27.itertuples()], fontsize=9.8)
    ax.set_title("H3K27me3 window coverage (kb; GSE92558)", fontsize=12.6)
    cbar = fig.colorbar(im_k, ax=ax, fraction=0.052, pad=0.03)
    cbar.set_label("Window overlap (kb)", fontsize=11.8)
    panel_tag(ax, "d", x=-0.28)

    save_f4p(fig, OUT_SUPP, "SuppFig5_Yale_probes_drivers_and_ChIPseq_occupancy")


# ==============================================================================
# SUPP FIG 6: CLIVAL LOTO (HC3-t), n=104 29-PARTITION AUDIT (P=0.093), LOGO (HC3-t), BAYLOR-17
# ==============================================================================
def make_sfig6():
    b104_raw = pd.read_csv(R19 / "cranial_deep/Baylor104_survival_input.csv")
    b110_m = pd.read_csv(BLK / "Baylor110_fresh_scores_metadata.csv")[["Sample", "Age", "Gender", "RNAseq_Platform"]]
    b104 = b104_raw.merge(b110_m, on="Sample", how="left")
    p31 = pd.read_csv(AUDIT / "bulk/clival104_fresh31_partition_scan.csv")
    b17 = pd.read_csv(R19 / "cranial_deep/Baylor104_Deduplicated_All17_HC3_Models.csv")
    cpm = pd.read_pickle(BLK / "Baylor110_fresh_CPM.pkl")
    if cpm.shape[0] == 110 and cpm.shape[1] > 1000:
        cpm = cpm.T

    fig = plt.figure(figsize=(F4P_W, 13.8))
    gs_top = gridspec.GridSpec(1, 2, figure=fig, top=0.95, bottom=0.55, left=0.10, right=0.98, wspace=0.48)
    gs_bot = gridspec.GridSpec(1, 2, figure=fig, top=0.43, bottom=0.07, left=0.10, right=0.98, wspace=0.52)

    # Panel a: LOTO stability (HC3 use_t=True!)
    ax = fig.add_subplot(gs_top[0, 0])
    cliv_ids = b104[b104["Op_Site_4sub"] == "Clival_FM"]["Sample"].tolist()
    form_4 = "HOX_Anterior_1_4_Z ~ C(Op_Site_4sub, Treatment('Anterior')) + C(Driver_Cat, Treatment('NF2_22q')) + Grade_High + Loss1p + Age + C(Gender) + C(RNAseq_Platform)"
    full_m = smf.ols(form_4, data=b104).fit(cov_type="HC3", use_t=True)
    tk_cliv = [k for k in full_m.params.index if "Clival_FM" in k][0]
    loto_rows = []
    for cid in cliv_ids:
        m = smf.ols(form_4, data=b104[b104["Sample"] != cid]).fit(cov_type="HC3", use_t=True)
        ci = m.conf_int().loc[tk_cliv]
        loto_rows.append((f"Drop {cid}", float(m.params[tk_cliv]), float(ci[0]), float(ci[1])))
    loto_rows.sort(key=lambda x: x[1])
    ya = np.arange(len(loto_rows))
    ax.axvline(float(full_m.params[tk_cliv]), color=P["red_strong"], ls="--", lw=2.0, label=f"Full (n=104): {full_m.params[tk_cliv]:+.2f}")
    ax.axvline(0, color=P["gray_mid"], ls=":", lw=1.6)
    for i, (lbl, est, lo, hi) in enumerate(loto_rows):
        ax.errorbar(est, ya[i], xerr=[[est - lo], [hi - est]], fmt="o", color=P["blue_main"], ecolor=P["blue_main"],
                    elinewidth=2.0, capsize=4.0, capthick=1.5, markersize=7.5, markeredgecolor=P["ink"], markeredgewidth=0.9)
    ax.set_yticks(ya); ax.set_yticklabels([r[0] for r in loto_rows], fontsize=10.8)
    ax.set_xlabel("Adjusted Clival/FM $-$ Anterior HOX1–4 ($Z$)")
    ax.set_title("Leave-one-tumor-out stability ($n$=11 clival/FM)")
    ax.legend(loc="upper left", fontsize=11.0)
    panel_tag(ax, "a", x=-0.26)

    # Panel b: EXACT n=104 29-Partition Selection Audit (B11: P=0.093!)
    ax = fig.add_subplot(gs_top[0, 1])
    est_col = "estimable_broad29" if "estimable_broad29" in p31.columns else ("HC3_estimable" if "HC3_estimable" in p31.columns else None)
    t_col = "t_HC3" if "t_HC3" in p31.columns else "HC3_t"
    lbl_col = "selected_labels" if "selected_labels" in p31.columns else "selected"
    p_est = (p31[p31[est_col] == True].copy() if est_col else p31.copy()).sort_values(t_col, ascending=False).head(12).iloc[::-1]
    yb = np.arange(len(p_est))
    cols_p = [P["red_strong"] if ("cliv" in str(getattr(r, lbl_col)).lower() and "foramen" in str(getattr(r, lbl_col)).lower()) else P["neutral"] for r in p_est.itertuples()]
    bars_p = ax.barh(yb, p_est[t_col].values, color=cols_p, edgecolor=P["ink"], lw=1.4, height=0.68)
    for bar, col in zip(bars_p, cols_p):
        if col == P["red_strong"]:
            bar.set_hatch("//")
    def short_part(s):
        return (str(s)
                .replace("Tentorial/Cerebellar", "Tent/C")
                .replace("Foramen magnum", "FM")
                .replace("posterior fosa", "PF")
                .replace("Posterior fossa", "PF")
                .replace("Petroclival", "Petro")
                .replace("Cerebellar", "Cereb")
                .replace(" | ", "+")
                .replace(";", "+"))[:28]
    ax.set_yticks(yb); ax.set_yticklabels([short_part(s) for s in p_est[lbl_col]], fontsize=10.2)
    ax.set_xlabel("Partition HC3 $t$-statistic ($n$ = 104)")
    ax.set_title("Post-hoc 29-partition selection audit ($n$=104)")
    ax.text(0.97, 0.05, "Top: Clival+FM\n29-partition wild maxT\n$P$ = 0.093 (exploratory)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=10.8, fontweight="bold", color=P["ink"])
    panel_tag(ax, "b", x=-0.44)

    # Panel c: Leave-One-Gene-Out (3-tier vs 4-subsite; HC3 use_t=True & exact t-CIs!)
    ax = fig.add_subplot(gs_bot[0, 0])
    HOX1_4 = ["HOXA1","HOXA2","HOXA3","HOXA4","HOXB1","HOXB2","HOXB3","HOXB4","HOXC4","HOXD1","HOXD3","HOXD4"]
    log_mat = np.log2(cpm.loc[HOX1_4, b104["Sample"].values] + 1.0)
    z_mat = log_mat.sub(log_mat.mean(axis=1), axis=0).div(log_mat.std(axis=1, ddof=0), axis=0)
    logo_3, logo_4 = [], []
    form_3 = "Y_LOGO ~ C(Op_Site_3tier, Treatment('Posterior')) + C(Driver_Cat, Treatment('NF2_22q')) + Grade_High + Loss1p + Age + C(Gender) + C(RNAseq_Platform)"
    form_4l = "Y_LOGO ~ C(Op_Site_4sub, Treatment('Anterior')) + C(Driver_Cat, Treatment('NF2_22q')) + Grade_High + Loss1p + Age + C(Gender) + C(RNAseq_Platform)"
    for drop_g in HOX1_4:
        keep_g = [g for g in HOX1_4 if g != drop_g]
        tmp = b104.copy(); tmp["Y_LOGO"] = z_mat.loc[keep_g].mean(axis=0).values
        m3 = smf.ols(form_3, data=tmp).fit(cov_type="HC3", use_t=True); k3 = [k for k in m3.params.index if "Anterior" in k][0]
        c3 = m3.conf_int().loc[k3]
        logo_3.append((-float(m3.params[k3]), -float(c3[1]), -float(c3[0])))
        m4 = smf.ols(form_4l, data=tmp).fit(cov_type="HC3", use_t=True); k4 = [k for k in m4.params.index if "Clival_FM" in k][0]
        c4 = m4.conf_int().loc[k4]
        logo_4.append((float(m4.params[k4]), float(c4[0]), float(c4[1])))
    yc = np.arange(len(HOX1_4))[::-1]
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.6)
    for i, g in enumerate(HOX1_4):
        e3, l3, h3 = logo_3[i]; e4, l4, h4 = logo_4[i]
        ax.errorbar(e3, yc[i] + 0.16, xerr=[[e3 - l3], [h3 - e3]], fmt="s", color=P["teal"], ecolor=P["teal"], elinewidth=1.8, capsize=3.2, markersize=6.8,
                    markeredgecolor=P["ink"], markeredgewidth=0.8, label="3-tier (Post $-$ Ant)" if i == 0 else None)
        ax.errorbar(e4, yc[i] - 0.16, xerr=[[e4 - l4], [h4 - e4]], fmt="o", color=P["red_strong"], ecolor=P["red_strong"], elinewidth=1.8, capsize=3.2, markersize=7.0,
                    markeredgecolor=P["ink"], markeredgewidth=0.8, label="4-subsite (Clival/FM $-$ Ant)" if i == 0 else None)
    ax.set_yticks(yc); ax.set_yticklabels([f"Drop $\\it{{{g}}}$" for g in HOX1_4], fontsize=10.8)
    ax.set_ylim(-2.2, 11.6)
    ax.set_xlabel("Adjusted HOX1–4 contrast ($Z$; 95% HC3-$t$ CI)")
    ax.set_title("Leave-one-gene-out (3-tier vs 4-subsite)")
    ax.legend(loc="lower right", fontsize=10.5)
    panel_tag(ax, "c", x=-0.28)

    # Panel d: Baylor-104 Pairwise HC3 t-stats
    ax = fig.add_subplot(gs_bot[0, 1])
    keep17 = [
        ("Polarity_NC_minus_MES_Canonical_Z", "NC $-$ MES polarity"), ("NC_Canonical_Z", "Canonical NC (29g)"),
        ("HOX_Anterior_1_4_Z", "HOX1–4 (12g)"), ("HOX_Fetal_Hindbrain_Z", "Fetal Hindbrain HOX"),
        ("HOX_Thoracic_5_8_Z", "HOX5–8 (11g)"), ("HOX_Caudal_9_13_Z", "HOX9–13 (16g)"),
        ("MES_Canonical_Z", "Canonical MES (24g)"), ("NC_Fetal_Forebrain_Z", "Fetal Forebrain (29g)"),
        ("Vinsland_Topic17_OuterDura_Z", "Topic 17 (dura)"), ("Vinsland_Topic20_ArachnoidBarrier_Z", "Topic 20 (barrier)"),
        ("Vinsland_Topic30_InnerDura_Z", "Topic 30 (in. dura)"), ("Vinsland_Topic4_ChoroidPlexus_Z", "Topic 4 (choroid)"),
    ]
    b17_i = b17.set_index("Metric")
    t_site = [b17_i.loc[k, "Beta_Ant_vs_Post"] / b17_i.loc[k, "SE_Ant_vs_Post"] for k, _ in keep17]
    t_drv = [-b17_i.loc[k, "Beta_NonNF2_vs_NF2"] / b17_i.loc[k, "SE_NonNF2_vs_NF2"] for k, _ in keep17]
    p_all_site = 2.0 * stats.t.sf(np.abs(b17["Beta_Ant_vs_Post"] / b17["SE_Ant_vs_Post"]), df=94)
    p_all_drv = 2.0 * stats.t.sf(np.abs(b17["Beta_NonNF2_vs_NF2"] / b17["SE_NonNF2_vs_NF2"]), df=94)
    def bh_vec(pv):
        pv = np.asarray(pv, float); o = np.argsort(pv); q = np.empty_like(pv); prev = 1.0
        for rk in range(len(pv) - 1, -1, -1):
            ix = o[rk]; prev = min(prev, pv[ix] * len(pv) / (rk + 1)); q[ix] = prev
        return q
    q_pair_site = dict(zip(b17["Metric"], bh_vec(p_all_site)))
    q_pair_drv = dict(zip(b17["Metric"], bh_vec(p_all_drv)))
    mat17 = np.column_stack([t_site, t_drv])
    im17 = ax.imshow(mat17, cmap=div_cmap(P["red_strong"], P["blue_main"]), vmin=-6.5, vmax=6.5, aspect="auto")
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_linewidth(1.8); sp.set_edgecolor(P["ink"])
    for r in range(len(keep17)):
        mk = keep17[r][0]
        for c in range(2):
            v = mat17[r, c]
            q_val = q_pair_site[mk] if c == 0 else q_pair_drv[mk]
            st = "*" if q_val < 0.05 else ""
            ax.text(c, r, f"{v:+.1f}{st}", ha="center", va="center", fontsize=11.5,
                    color="white" if abs(v) > 3.8 else P["ink"], fontweight="bold" if st else "normal")
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Positional\n(Ant $-$ Post)", "Driver\n(NF2 $-$ non-NF2)"], fontsize=11.8)
    ax.set_yticks(range(len(keep17))); ax.set_yticklabels([l for _, l in keep17], fontsize=11.0)
    ax.set_title("Baylor $n$=104 pairwise HC3 $t$ (*pairwise BH17 $q$<0.05)")
    cbar = fig.colorbar(im17, ax=ax, fraction=0.055, pad=0.03)
    cbar.set_label("HC3 $t$-statistic", fontsize=12.0)
    panel_tag(ax, "d", x=-0.42)

    save_f4p(fig, OUT_SUPP, "SuppFig6_Clival_stability_partition_LOGO_and_Baylor17")


# ==============================================================================
# SUPP FIG 7: UCSF 3x3 & MERLIN RESCUE PREFIX SHIFTS (BALANCED ARMS) & PRIMARY-9 BH
# ==============================================================================
def make_sfig7():
    u3 = pd.read_csv(R19 / "yale_ucsf_rescue_magill/UCSF_Group_x_MeasuredNF2_crosstab.csv").set_index("Group")
    r_fresh = pd.read_csv(AUDIT / "bulk/Rescue_350_792_fresh_families_and_power.csv")
    r_ci = pd.read_csv(AUDIT / "cell_external/GSE224347_independent_prefix350_and_primary9_BH.csv")
    det = pd.read_csv(EXT18 / "GSE224347_recomputed_detectability.csv")

    fig = plt.figure(figsize=(F4P_W, 14.2))
    gs_top = gridspec.GridSpec(1, 2, figure=fig, top=0.95, bottom=0.59, left=0.10, right=0.98, wspace=0.46)
    gs_bot = gridspec.GridSpec(1, 2, figure=fig, top=0.43, bottom=0.07, left=0.10, right=0.98, wspace=0.46)

    # Panel a: UCSF 3x3 Matrix (disclosing both 2-grp approx and joint MDE!)
    ax = fig.add_subplot(gs_top[0, 0])
    grps = ["Hypermitotic", "Immune-enriched", "Merlin-intact"]
    cols3 = ["Altered", "No_reported_alteration", "Unknown"]
    mat3 = u3.loc[grps, cols3].values
    ax.imshow(mat3, cmap=seq_cmap_blue(), aspect="auto", vmin=0, vmax=62)
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_linewidth(1.8); sp.set_edgecolor(P["ink"])
    for r in range(3):
        for c in range(3):
            v = mat3[r, c]
            ax.text(c, r, str(v), ha="center", va="center", fontsize=15.0,
                    color="white" if v > 32 else P["ink"], fontweight="bold")
    ax.set_xticks(range(3)); ax.set_xticklabels(["NF2/22q\naltered (48)", "No reported\nalt. (16)", "Unknown /\nuntested (121)"], fontsize=11.5)
    ax.set_yticks(range(3)); ax.set_yticklabels(["Hypermitotic\n(53)", "Immune-enr.\n(60)", "Merlin-intact\n(72)"], fontsize=11.8)
    ax.set_title("UCSF GSE183653: 3$\\times$3 group vs $\\it{NF2}$ (14% disc.)")
    ax.text(0.5, -0.25, "Joint ($n$=64): both unresolved; 2-grp MDE 0.39–0.44 (joint 0.53–0.63 $Z$)",
            transform=ax.transAxes, ha="center", va="top", fontsize=10.2, fontweight="bold", color=P["red_strong"])
    panel_tag(ax, "a", x=-0.28)

    # Panel b: Library-Title-Prefix Shifts (NOT proven technical batch; nearly balanced arms!)
    ax = fig.add_subplot(gs_top[0, 1])
    rb_ord = r_fresh[r_fresh["prefix_p"].notna()].sort_values("prefix_p").head(10).iloc[::-1]
    yb = np.arange(len(rb_ord))
    cols_b = [P["red_strong"] if p < 0.05 else P["neutral"] for p in rb_ord["prefix_p"]]
    bars_b = ax.barh(yb, rb_ord["prefix_beta"].values, color=cols_b, edgecolor=P["ink"], lw=1.5, height=0.68)
    for bar, p in zip(bars_b, rb_ord["prefix_p"]):
        if p < 0.05:
            bar.set_hatch("//")
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.6)
    for i, r in enumerate(rb_ord.itertuples()):
        if r.prefix_p < 0.05:
            off = 0.010 if r.prefix_beta >= 0 else -0.010
            ax.text(r.prefix_beta + off, yb[i], f"$P$={r.prefix_p:.4f}" if r.prefix_p < 0.01 else f"$P$={r.prefix_p:.3f}",
                    va="center", ha="left" if off > 0 else "right", fontsize=10.2, fontweight="bold", color=P["red_strong"])
    ax.set_yticks(yb)
    ax.set_yticklabels([str(o).replace("Vinsland_", "").replace("_OuterDura", "").replace("_ArachnoidBarrier", "").replace("_InnerDura", "").replace("_control", " (ctrl)") for o in rb_ord["outcome"]], fontsize=11.0)
    ax.set_xlim(-0.40, 0.38)
    ax.set_xlabel("Title-prefix shift (287 $-$ 241, $\\log_2$ CPM+1)")
    ax.set_title("GSE224347 title-prefix shifts (balanced arms)")
    panel_tag(ax, "b", x=-0.38)

    # Panel c: Prefix-Adjusted Rescue Effects (deduplicated 12 outcomes, stratified 350 P & primary-9 q!)
    ax = fig.add_subplot(gs_bot[0, 0])
    rc_plot = r_ci.copy().iloc[::-1].reset_index(drop=True)
    yc = np.arange(len(rc_plot))
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.6)
    for i, r in enumerate(rc_plot.itertuples()):
        sig_s = r.stratified_exact_P < 0.05
        col = P["blue_main"] if (sig_s and r.prefix_adjusted_beta > 0) else (P["red_strong"] if (sig_s and r.prefix_adjusted_beta < 0) else P["gray_mid"])
        ax.errorbar(r.prefix_adjusted_beta, yc[i],
                    xerr=[[r.prefix_adjusted_beta - r.CI_low], [r.CI_high - r.prefix_adjusted_beta]],
                    fmt="o", color=col, ecolor=col, elinewidth=2.1, capsize=4.0, capthick=1.5, markersize=7.8, markeredgecolor=P["ink"], markeredgewidth=0.9)
        if sig_s or "Topic" in r.outcome:
            q_str = f" ($q_9$={r.primary9_exact_BH_q:.3f})" if pd.notna(r.primary9_exact_BH_q) and r.primary9_exact_BH_q < 0.05 else ""
            ax.text(r.CI_high + 0.025, yc[i], f"$P$={r.stratified_exact_P:.3f}{q_str}", va="center", ha="left", fontsize=9.8, fontweight="bold" if sig_s else "normal", color=col)
    ax.set_yticks(yc)
    ax.set_yticklabels([str(o).replace("Vinsland_", "").replace("_OuterDura", "").replace("_ArachnoidBarrier", "").replace("_InnerDura", "").replace("NF2", "NF2 (ctrl)") for o in rc_plot["outcome"]], fontsize=10.6)
    ax.set_xlim(-0.35, 1.48)
    ax.set_xlabel("Prefix-adjusted +Dox $-$ $-$Dox [$\\log_2$(CPM+1)]")
    ax.set_title("Merlin rescue: prefix-adj. & exact 350 perm.")
    panel_tag(ax, "c", x=-0.38)

    # Panel d: Baseline Program Detectability
    ax = fig.add_subplot(gs_bot[0, 1])
    d_p = det[det["scheme"] == "primary99"].copy()
    for r in d_p.itertuples():
        x_v = r.gene_library_zero_fraction * 100; y_v = np.log10(r.median_total_CPM + 1.0)
        is_lo = r.program in ("ALX3", "TFAP2A", "TFAP2B")
        ax.scatter([x_v], [y_v], s=120, color=P["red_strong"] if is_lo else P["teal"],
                   marker="D" if is_lo else "o", edgecolors=P["ink"], lw=1.2, zorder=3)
    offsets = {
        "NC_Canonical": (6.0, 0.02), "Vinsland_Topic17_OuterDura": (4.0, -0.14),
        "Vinsland_Topic30_InnerDura": (8.0, -0.02), "Vinsland_Topic20_ArachnoidBarrier": (22.0, 0.14),
        "HOX_Anterior_1_4": (-2.0, 0.28), "HOX_Thoracic_5_8": (-1.0, -0.34),
        "HOX_Caudal_9_13": (18.0, -0.17), "NF2": (6.0, 0.00), "TFAP2A": (6.0, 0.06),
        "ALX3": (6.0, -0.04), "TFAP2B": (-34.0, 0.28),
    }
    for r in d_p.itertuples():
        x_v = r.gene_library_zero_fraction * 100; y_v = np.log10(r.median_total_CPM + 1.0)
        dx, dy = offsets.get(r.program, (3, 0.04))
        lbl = str(r.program).replace("Vinsland_", "").replace("_OuterDura", " (dura)").replace("_ArachnoidBarrier", " (barr.)").replace("_InnerDura", " (in.dura)")
        if r.program == "TFAP2B":
            lbl = "TFAP2B (0/12 libs)"
        ax.annotate(lbl, xy=(x_v, y_v), xytext=(x_v + dx, y_v + dy), fontsize=10.5,
                    fontweight="bold" if r.program in ("ALX3", "TFAP2A", "TFAP2B") else "normal",
                    color=P["red_strong"] if r.program in ("ALX3", "TFAP2A", "TFAP2B") else P["ink"],
                    arrowprops=dict(arrowstyle="-", color=P["gray_mid"], lw=1.0))
    ax.set_xlabel("Gene-library zero fraction (%)"); ax.set_ylabel("$\\log_{10}$(Median total CPM + 1)")
    ax.set_title("CH-157MN baseline program detectability")
    ax.set_xlim(-6, 108); ax.set_ylim(-0.14, 3.05)
    panel_tag(ax, "d")

    save_f4p(fig, OUT_SUPP, "SuppFig7_UCSF_3x3_joint_and_Merlin_rescue_batch_power")


# ==============================================================================
# SUPP FIG 8: ANTERIOR SENSITIVITIES, SAME-EXPOSURE BOX COX (STR_known), UCSF, BEN-2
# ==============================================================================
def make_sfig8():
    ant = pd.read_csv(R20 / "Baylor58_Anterior_Patient_Table.csv")
    corr = pd.read_csv(R20 / "Baylor_Anterior_Continuous_Correlations.csv")
    cox_v3 = pd.read_csv(V3 / "Baylor_Cox_Unified_GEO_and_Box_v3.csv")
    ucsf = pd.read_csv(R20 / "UCSF185_ALX3_Progression.csv")
    ben2 = pd.read_csv(R20 / "Maas_ben2_Positional_Comparison.csv")

    fig = plt.figure(figsize=(F4P_W, 14.0))
    gs_top = gridspec.GridSpec(1, 2, figure=fig, top=0.95, bottom=0.55, left=0.09, right=0.98, wspace=0.40)
    gs_bot = gridspec.GridSpec(1, 2, figure=fig, top=0.43, bottom=0.08, left=0.09, right=0.98, wspace=0.42)

    # Panel a: Baylor Anterior (n=58) ALX3 RNA vs Methylation (beta bimodal, RNA unimodal density!)
    ax = fig.add_subplot(gs_top[0, 0])
    ax.axhspan(1.42, 2.95, color=P["neutral"], alpha=0.25, zorder=0)
    ax.axvspan(0.442, 0.678, color=P["neutral"], alpha=0.25, zorder=0)
    ax.axhline(np.log2(11.0), color=P["red_strong"], ls="--", lw=1.8)
    ax.axvline(0.45, color=P["red_strong"], ls="--", lw=1.8)
    mg_cols = {"MenG A": P["green_3"], "MenG B": P["blue_main"], "MenG C": P["red_strong"], "Unknown": P["neutral"]}
    for mg, col in mg_cols.items():
        for l1p, mk in [(0, "o"), (1, "^")]:
            sub = ant[(ant["MenG"] == mg) & (ant["Loss1p"] == l1p)]
            if len(sub) == 0: continue
            ax.scatter(sub["ALX3_All_Beta"], sub["RNA_ALX3"], s=95 if l1p == 1 else 82,
                       color=col, marker=mk, alpha=0.92, edgecolors=P["ink"], linewidths=1.0, zorder=3)
    handles_a = [
        Line2D([0], [0], marker="o", color="w", markerfacecolor=P["green_3"], markeredgecolor=P["ink"], markersize=8.5, label="MenG A (28)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=P["blue_main"], markeredgecolor=P["ink"], markersize=8.5, label="MenG B (10)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=P["red_strong"], markeredgecolor=P["ink"], markersize=8.5, label="MenG C (16)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor=P["neutral"], markeredgecolor=P["ink"], markersize=8.5, label="Unknown (4)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="white", markeredgecolor=P["ink"], markeredgewidth=1.4, markersize=8.2, label="1p intact"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="white", markeredgecolor=P["ink"], markeredgewidth=1.4, markersize=8.8, label="1p loss"),
    ]
    ax.legend(handles=handles_a, loc="lower left", fontsize=10.2, ncol=2, columnspacing=0.6, handletextpad=0.2)
    ax.set_xlabel("$\\it{ALX3}$ locus methylation ($\\beta$)"); ax.set_ylabel("$\\it{ALX3}$ RNA [$\\log_2$(CPM+1)]")
    ax.set_title("Baylor anterior ($n$=58): $\\beta$ bimodal ($\\Delta$BIC=$-$35.1)")
    ax.set_xlim(0.16, 0.71); ax.set_ylim(1.25, 5.30)
    ax.text(0.97, 0.96, "Attenuated: 18/58 (31%)\nHyperMeth: 11/58 (19%)\n<5 CPM: 4/58 (6.9%)",
            transform=ax.transAxes, ha="right", va="top", fontsize=10.8, fontweight="bold")
    panel_tag(ax, "a")

    # Panel b: Cis-1p13.3 vs Trans-TF & Subsite Sensitivity
    ax = fig.add_subplot(gs_top[0, 1])
    preds_b = [
        ("RNA_UBL4B", "$\\it{UBL4B}$ (1p13.3)"), ("RNA_SLC6A17", "$\\it{SLC6A17}$ (1p13.3)"),
        ("Vinsland_Topic17_OuterDura_Z", "Topic 17 (dura)"), ("Vinsland_Topic30_InnerDura_Z", "Topic 30 (in. dura)"),
        ("RNA_ALX4", "$\\it{ALX4}$ (11p11)"), ("RNA_TFAP2B", "$\\it{TFAP2B}$ (6p12)"),
        ("RNA_ALX1", "$\\it{ALX1}$ (12q21)"), ("Grade_High", "WHO grade II"),
        ("CellCycle_Z", "Cell cycle (10g)"), ("Loss1p", "Chr 1p loss"), ("is_MenGC", "MenG C subtype"),
    ]
    c58 = corr[(corr["Subset"] == "Anterior_n58") & (corr["Outcome"] == "RNA_ALX3")].set_index("Predictor")
    c50 = corr[(corr["Subset"] == "StrictAnterior_exclOccPar_n50") & (corr["Outcome"] == "RNA_ALX3")].set_index("Predictor")
    yb = np.arange(len(preds_b))[::-1]
    ax.axvline(0, color=P["gray_mid"], ls="--", lw=1.6)
    for i, (pk, plbl) in enumerate(preds_b):
        r58 = c58.loc[pk, "Spearman_rho"]; p58 = c58.loc[pk, "P_value"]
        col_r = P["blue_main"] if (p58 < 0.05 and r58 > 0) else (P["red_strong"] if (p58 < 0.05 and r58 < 0) else P["neutral"])
        ax.barh(yb[i], r58, height=0.64, color=col_r, edgecolor=P["ink"], linewidth=1.4, hatch="//" if (p58 < 0.05 and r58 < 0) else None,
                label="All anterior (n=58)" if i == 0 else None)
        if pk in c50.index:
            ax.scatter([c50.loc[pk, "Spearman_rho"]], [yb[i]], color=P["highlight"], edgecolors=P["ink"], linewidths=1.2,
                       marker="D", s=58, zorder=4, label="Excl. Occ/Par (n=50)" if i == 0 else None)
    ax.set_yticks(yb); ax.set_yticklabels([l for _, l in preds_b], fontsize=11.5)
    ax.set_xlim(-0.90, 0.96)
    ax.set_xlabel("Spearman $\\rho$ with $\\it{ALX3}$ RNA")
    ax.set_title("1p13.3 specificity & subsite sensitivity")
    ax.legend(loc="lower right", fontsize=10.5)
    panel_tag(ax, "b", x=-0.30)

    # Panel c: Baylor Anterior Cox (Box RFS, unified STR_known n=55, EXACT SAME-EXPOSURE HRs!) + UCSF
    gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_bot[0, 0], wspace=0.50, width_ratios=[1.15, 0.92])
    axc1 = fig.add_subplot(gs_c[0, 0])
    c_rows = [("Eroded_bin", "Atten.\n(bin.)"), ("ALX3_All_Beta", "$\\it{ALX3}$ $\\beta$\n(/SD)"),
              ("RNA_ALX3", "$\\it{ALX3}$ RNA\n(/SD)"), ("CellCycle10_Z", "Cell cycle\n(/SD)")]
    c_idx = cox_v3[(cox_v3["RFS_Source"] == "Box_2021_12_02") & (cox_v3["Cohort"] == "Anterior")].set_index("Feature")
    yc = np.arange(len(c_rows))[::-1]
    axc1.axvline(1.0, color=P["gray_mid"], ls="--", lw=1.6)
    for i, (fk, flbl) in enumerate(c_rows):
        r = c_idx.loc[fk]
        axc1.errorbar(r.Uni_HR, yc[i] + 0.16, xerr=[[r.Uni_HR - r.Uni_CI_lo], [r.Uni_CI_hi - r.Uni_HR]],
                      fmt="o", color=P["red_strong"] if r.Uni_P < 0.05 else P["blue_main"], elinewidth=2.0, capsize=3.8,
                      markersize=7.6, markeredgecolor=P["ink"], markeredgewidth=0.9, label="Univ. (56)" if i == 0 else None)
        hi_clip = min(r.AdjKnown_CI_hi, 70.0)
        axc1.errorbar(r.AdjKnown_HR, yc[i] - 0.16, xerr=[[r.AdjKnown_HR - r.AdjKnown_CI_lo], [hi_clip - r.AdjKnown_HR]],
                      fmt="s", color=P["ink"], elinewidth=1.7, capsize=3.8, markersize=6.6, alpha=0.82, label="Adj. STR (55)" if i == 0 else None)
    axc1.set_xscale("log"); axc1.xaxis.set_minor_formatter(plt.NullFormatter())
    axc1.set_xticks([0.25, 0.5, 1.0, 2.0, 5.0, 20.0, 60.0]); axc1.set_xticklabels(["0.25", "0.5", "1", "2", "5", "20", "60"], fontsize=9.8)
    axc1.set_xlim(0.20, 75.0); axc1.set_ylim(-1.35, 3.55)
    axc1.set_yticks(yc); axc1.set_yticklabels([l for _, l in c_rows], fontsize=10.8)
    axc1.set_xlabel("Anterior RFS HR (same exp.)", fontsize=11.6); axc1.set_title("Anterior Box Cox\n(9 rec.; wide CI)", fontsize=12.4)
    axc1.legend(loc="lower center", ncol=2, columnspacing=0.5, fontsize=9.2, handletextpad=0.2,
                frameon=True, facecolor="white", edgecolor="none", framealpha=0.92)
    panel_tag(axc1, "c", x=-0.46)

    axc2 = fig.add_subplot(gs_c[0, 1])
    rng_u = np.random.default_rng(7)
    for gi, (gname, col_u) in enumerate([("WHO 1", P["green_3"]), ("WHO 2", P["amber"]), ("WHO 3", P["red_strong"])]):
        vals = ucsf[ucsf["WHO_Grade"] == gname]["RNA_ALX3"].dropna().values
        xs = gi + rng_u.uniform(-0.18, 0.18, size=len(vals))
        axc2.scatter(xs, vals, s=34, color=col_u, alpha=0.72, edgecolors=P["ink"], linewidths=0.45, zorder=2)
        axc2.plot([gi - 0.26, gi + 0.26], [np.median(vals), np.median(vals)], color=P["ink"], lw=3.0, zorder=4)
    axc2.set_xticks([0, 1, 2]); axc2.set_xticklabels(["G1\n(86)", "G2\n(74)", "G3\n(25)"], fontsize=11.2)
    axc2.set_ylabel("UCSF $\\it{ALX3}$ [$\\log_2$(TPM+1)]", fontsize=12.0)
    axc2.set_title("UCSF ($n$=185; site unannot.)\n$\\rho$=$-$0.28, $P$=1.2e-4", fontsize=11.8)

    # Panel d: GSE313693 ben-2 FFV6GL Posterior-Like Transcriptional State (CE04!)
    ax = fig.add_subplot(gs_bot[0, 1])
    genes_d = ["ALX3", "ALX4", "HOXA2", "HOXA3", "HOXB2", "HOXB3", "HOXC4", "HOXD3"]
    b2i = ben2.set_index("gene"); xd = np.arange(len(genes_d)); w = 0.26
    for pi, (pat, col_p, h_p, lbl_p) in enumerate([
        ("J4KUVD", P["blue_main"], None, "J4KUVD (ben-2, ALX3+)"),
        ("G5J1PY", P["green_3"], None, "G5J1PY (ben-2, ALX3+)"),
        ("FFV6GL", P["red_strong"], "//", "FFV6GL (ben-2, HOXB2/B3+)"),
    ]):
        vals = [np.log2(b2i.loc[g, pat] + 1.0) for g in genes_d]
        ax.bar(xd + (pi - 1) * w, vals, width=w, color=col_p, edgecolor=P["ink"], linewidth=1.4, hatch=h_p, label=lbl_p)
    ax.set_xticks(xd); ax.set_xticklabels([f"$\\it{{{g}}}$" for g in genes_d], fontsize=11.5, rotation=22, ha="right")
    ax.set_ylabel("Neoplastic $\\log_2$(CPM+1)")
    ax.set_title("GSE313693 $\\it{ben}$-2: FFV6GL posterior-like HOX")
    ax.set_ylim(0, 7.8); ax.legend(loc="upper right", fontsize=10.5, handletextpad=0.3)
    ax.text(0.02, 0.96, "FFV6GL SET_HOX1–4:\n128.0 vs 0.18–1.52 CPM\n(site unannotated)",
            transform=ax.transAxes, ha="left", va="top", fontsize=10.5, fontweight="bold", color=P["red_strong"])
    panel_tag(ax, "d", x=-0.18)

    save_f4p(fig, OUT_SUPP, "SuppFig8_Anterior_ALX3_Erosion_Sensitivities_and_Ben2")


# ==============================================================================
# SUPP FIG 9: SNRNA BIMODAL, PER-NUCLEUS DENSITY (P=0.94), MAGILL ICCs (300 vs 2000 boot)
# ==============================================================================
def make_sfig9():
    sn_p = pd.read_csv(SUPP17 / "single_nucleus_patient_paired_values.csv")
    dn = pd.read_csv(R19 / "atlas_chip_sn_spatial/GSE278452_per_nucleus_ALX3_HOX_density.csv")
    m_dna_all = pd.read_csv(ROOT18 / "Magill_DNA_ICC_recomputed.csv")
    m_dna_p = pd.read_csv(R19 / "yale_ucsf_rescue_magill/Magill_Methylation_Purity_and_ALX3_ICC.csv")
    m_rna = pd.read_csv(R19 / "atlas_chip_sn_spatial/Magill76_RNA_ICC1_exact76_ALX3_and_PureMac.csv")

    fig = plt.figure(figsize=(F4P_W, 13.6))
    gs_top = gridspec.GridSpec(1, 2, figure=fig, top=0.95, bottom=0.55, left=0.10, right=0.98, wspace=0.42)
    gs_bot = gridspec.GridSpec(1, 2, figure=fig, top=0.43, bottom=0.07, left=0.10, right=0.98, wspace=0.48)

    gs_a = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs_top[0, 0], wspace=0.42)
    ax1 = fig.add_subplot(gs_a[0, 0])
    s_hox = sn_p[(sn_p["program"] == "HOX_Anterior_1_4") & (sn_p["comparator"].str.contains("Endo", case=False))]
    for r in s_hox.itertuples():
        hi_c = r.cancer > 6.5
        ax1.plot([0, 1], [r.cancer, r.comparator_value], color=P["red_strong"] if hi_c else P["neutral"], lw=2.4 if hi_c else 1.5, zorder=2)
        ax1.scatter([0, 1], [r.cancer, r.comparator_value], s=76, color=[P["blue_main"] if not hi_c else P["red_strong"], P["teal"]],
                    edgecolors=P["ink"], linewidths=0.9, zorder=3)
    ax1.set_xticks([0, 1]); ax1.set_xticklabels(["Cancer", "Endo."], fontsize=12.0)
    ax1.set_ylabel("HOX1–4 score", fontsize=12.5); ax1.set_title("Bimodal HOX1–4\n(2/7 pts high)", fontsize=13.0)
    panel_tag(ax1, "a", x=-0.42)

    ax2 = fig.add_subplot(gs_a[0, 1])
    s_t30 = sn_p[(sn_p["program"] == "Vinsland_Topic30_InnerDura") & (sn_p["comparator"].str.contains("Fibro", case=False))]
    for r in s_t30.itertuples():
        ax2.plot([0, 1], [r.cancer, r.comparator_value], color=P["neutral"], lw=1.6, zorder=2)
        ax2.scatter([0, 1], [r.cancer, r.comparator_value], s=76, color=[P["blue_main"], P["amber"]], edgecolors=P["ink"], linewidths=0.9, zorder=3)
    ax2.set_xticks([0, 1]); ax2.set_xticklabels(["Cancer", "Fibro."], fontsize=12.0)
    ax2.set_ylabel("Topic 30 score", fontsize=12.5); ax2.set_title("Topic 30 vs fibro.\n(GSE278452, $n$=7)", fontsize=13.0)

    # Panel b: Per-Nucleus ALX3 UMI Density (CE07: exact density paired Wilcoxon P=0.94!)
    ax = fig.add_subplot(gs_top[0, 1])
    cts_d = ["Cancer cells", "Fibroblasts", "Endothelial cells", "Macrophage", "T cells", "Pericytes"]
    sub_dn = dn.set_index("Cell_Type").loc[[c for c in cts_d if c in dn["Cell_Type"].values]].reset_index()
    yb = np.arange(len(sub_dn))[::-1]
    cols_d = [P["blue_main"] if "Cancer" in c else (P["amber"] if "Fibro" in c else P["neutral"]) for c in sub_dn["Cell_Type"]]
    ax.barh(yb, sub_dn["ALX3_UMIs_per_Nucleus"].values, color=cols_d, edgecolor=P["ink"], lw=1.5, height=0.66)
    for i, r in enumerate(sub_dn.itertuples()):
        ax.text(r.ALX3_UMIs_per_Nucleus + 0.0012, yb[i],
                f"{r.ALX3_UMIs_per_Nucleus:.4f} (n={int(r.N_Nuclei):,}; {r.ALX3_Share_pct:.1f}%)",
                va="center", ha="left", fontsize=10.5, color=P["ink"])
    ax.set_yticks(yb); ax.set_yticklabels([c.replace(" cells", "") for c in sub_dn["Cell_Type"]], fontsize=11.8)
    ax.set_xlim(0, 0.078)
    ax.set_xlabel("$\\it{ALX3}$ UMIs per nucleus (GSE278452)")
    ax.set_title("Per-nucleus $\\it{ALX3}$ density (paired density $P$=0.94)")
    ax.text(0.97, 0.05, "Normal convexity dura\n(GSE183655 MSC5):\n$\\it{ALX3}$ = 8.61 CPM",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=10.8, fontweight="bold")
    panel_tag(ax, "b", x=-0.26)

    # Panel c: Multiregional Methylation ICC (CE12/R07: 300-boot purity CI; keep-last vs keep-first run policy!)
    ax = fig.add_subplot(gs_bot[0, 0])
    m_sub = m_dna_all[m_dna_all["definition"] == "annotation_weighted"].copy()
    p_row = m_dna_p[m_dna_p["Feature"] == "Meth_NonImmune_Purity"].iloc[0]
    lbl_c = {"HOX5_8": "HOX5–8", "ALX3": "$\\it{ALX3}$", "HOX9_13": "HOX9–13", "HOX1_4": "HOX1–4",
             "HOX_Fetal_Hindbrain": "Fetal Hindbrain HOX", "TFAP2A": "$\\it{TFAP2A}$", "ALX1": "$\\it{ALX1}$", "TFAP2B": "$\\it{TFAP2B}$"}
    rows_c = [(lbl_c.get(r.feature, r.feature), float(r.ICC), np.nan, np.nan, P["blue_main"]) for r in m_sub.itertuples()]
    rows_c.append(("Non-imm. proxy* (300b)", float(p_row["RunAdj_ICC"]), float(p_row["CI95_low"]), float(p_row["CI95_high"]), P["amber"]))
    rows_c.sort(key=lambda x: x[1])
    yc = np.arange(len(rows_c))
    ax.axvline(0.75, color=P["gray_mid"], ls=":", lw=1.6)
    for i, (lbl, est, lo, hi, col) in enumerate(rows_c):
        ax.barh(yc[i], est, color=col, edgecolor=P["ink"], lw=1.5, height=0.66, hatch="//" if col == P["amber"] else None)
        if np.isfinite(lo):
            ax.errorbar(est, yc[i], xerr=[[est - lo], [hi - est]], fmt="none", ecolor=P["ink"], elinewidth=2.0, capsize=4.2, capthick=1.6)
            ax.text(hi + 0.018, yc[i], f"{est:.3f}", va="center", ha="left", fontsize=11.0, color=P["amber"], fontweight="bold")
        else:
            ax.text(min(est + 0.018, 0.99), yc[i], f"{est:.3f}", va="center", ha="left", fontsize=11.0, color=P["ink"])
    ax.set_yticks(yc); ax.set_yticklabels([r[0] for r in rows_c], fontsize=11.2)
    ax.set_xlim(0, 1.18); ax.set_ylim(-0.7, 8.7)
    ax.set_xlabel("Run-adjusted ICC (78 biopsies / 11 tumors)")
    ax.set_title("GSE151067 DNA ICC (point est.; *300-boot CI)")
    panel_tag(ax, "c", x=-0.38)

    # Panel d: Multiregional RNA ICC(1) (exact 76 biopsies / 13 tumors; 2,000-boot CI)
    ax = fig.add_subplot(gs_bot[0, 1])
    lbl_d = {
        "Macrophage_Pure": "Pure Macrophage (10g)*", "ALX3_log2": "$\\it{ALX3}$ RNA",
        "Tcell_CD3": "T-cell ($\\it{CD3D/E}$)", "Dura_ECM": "Dura ECM (10g)",
        "Canonical_NC": "Canonical NC (29g)", "HOX1_4": "HOX1–4 (12g)",
    }
    mr = m_rna[m_rna["Feature"] != "Macrophage_Immune_12g"].sort_values("ICC1").reset_index(drop=True)
    yd = np.arange(len(mr))
    for i, r in enumerate(mr.itertuples()):
        is_imm = ("Macrophage" in r.Feature or "Tcell" in r.Feature)
        col = P["red_strong"] if is_imm else (P["blue_main"] if "ALX3" in r.Feature else P["teal"])
        ax.errorbar(r.ICC1, yd[i], xerr=[[r.ICC1 - r.CI95_low], [r.CI95_high - r.ICC1]],
                    fmt="o", color=col, ecolor=col, elinewidth=2.3, capsize=4.8, capthick=1.8, markersize=9.0, markeredgecolor=P["ink"], markeredgewidth=1.0)
        ax.text(r.CI95_high + 0.018, yd[i], f"{r.ICC1:.3f}", va="center", ha="left", fontsize=11.2, fontweight="bold", color=col)
    ax.axvline(0.75, color=P["gray_mid"], ls=":", lw=1.6)
    ax.set_yticks(yd); ax.set_yticklabels([lbl_d.get(f, f) for f in mr["Feature"]], fontsize=11.5)
    ax.set_xlim(0.20, 1.14)
    ax.set_xlabel("Multiregional RNA ICC(1) & 95% 2k-boot CI")
    ax.set_title("GSE151921 exact-76 intracranial RNA ICC")
    ax.text(0.03, 0.96, "M12-LivMet_2 excluded;\n*pure myeloid (CD3D/E\nseparated) ICC = 0.931",
            transform=ax.transAxes, va="top", ha="left", fontsize=10.5, fontweight="bold", color=P["red_strong"])
    panel_tag(ax, "d", x=-0.40)

    save_f4p(fig, OUT_SUPP, "SuppFig9_SingleNucleus_CNV_perNucleus_and_Multiregional_ICCs")


if __name__ == "__main__":
    make_sfig1()
    make_sfig2()
    make_sfig3()
    make_sfig4()
    make_sfig5()
    make_sfig6()
    make_sfig7()
    make_sfig8()
    make_sfig9()
    print("=== ALL 9 SUPPLEMENTARY FIGURES (v3) COMPLETE ===", flush=True)
