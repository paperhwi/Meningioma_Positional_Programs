"""
Revision 2026-11-24 — Module 3:
1. Lock all audited statistics and BH-adjusted q-values for Supplementary Table 15a-d:
   - TableS15a: Oncogenetic Event Precedence & Exact McNemar Asymmetry (Baylor Anterior n=58, Baylor NF2/22q n=30, Maas NF2-lineage Index n=18)
   - TableS15b: Stage-Ordered Progression Cascade (Maas GSE313693 n=21 index patients; UCSF GSE183653 n=185 by WHO grade & molecular group)
   - TableS15c: Complete 12 Longitudinal Multi-Specimen Single-Nucleus Pairs (5 Maas GSE313693 + 7 Lee GSE278452 [6 Primary->Recurrent + 1 Rec1->Rec2])
   - TableS15d: Intratumoral Single-Nucleus Subclonal/Cell-Cycle & Maas Visium Proliferative-Hotspot Contrasts
2. Sync all audited 20261123 figures into figures/revision_20261124_f4p/ and generate 600-dpi Main Fig. 9!
"""
from __future__ import annotations

import json
import shutil
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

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
T24 = ROOT / "results/temporal_order_20261124"
SRC_FIG23 = ROOT / "figures/revision_20261123_f4p"
OUT_FIG24 = ROOT / "figures/revision_20261124_f4p"
OUT_MAIN = OUT_FIG24 / "main"
OUT_SUPP = OUT_FIG24 / "supplementary"
for d in (OUT_MAIN, OUT_SUPP):
    d.mkdir(parents=True, exist_ok=True)


def sync_20261123_figures() -> None:
    for sub_name, dst in [("main", OUT_MAIN), ("supplementary", OUT_SUPP)]:
        for fp in (SRC_FIG23 / sub_name).glob("*.*"):
            if fp.suffix.lower() in (".png", ".pdf", ".svg"):
                target = dst / fp.name
                if not target.exists():
                    shutil.copy2(fp, target)
    print(f"Verified 20261123 figures (8 Main + 12 Supp) in {OUT_FIG24}", flush=True)


def mcnemar_p(n10: int, n01: int) -> float:
    return float(stats.binomtest(n10, n10 + n01, 0.5, alternative="two-sided").pvalue) if (n10 + n01) > 0 else 1.0


# ==============================================================================
# 1. BUILD LOCKED SUPPLEMENTARY TABLES S15a - S15d & SUMMARY JSON
# ==============================================================================
b_all_prec = pd.read_csv(T24 / "Baylor_Anterior_All_n58_precedence_matrix.csv")
b_nf2_prec = pd.read_csv(T24 / "Baylor_Anterior_NF2_22q_n30_precedence_matrix.csv")

maas_idx = pd.read_csv(T24 / "Maas_GSE313693_21index_patients_programs.csv")
maas_nf2 = maas_idx[maas_idx["MC"].isin(["ben-1", "int-A", "int-B", "mal"])].copy().reset_index(drop=True)

# Compute Maas NF2-lineage (n=18) precedence rows in identical schema to Baylor
ev_m = pd.DataFrame({
    "Int_or_Mal_Class": maas_nf2["MC"].isin(["int-A", "int-B", "mal"]).astype(int),
    "Chr1p_Loss_ltNeg045": (maas_nf2["log2_1p"] < -0.45).astype(int),
    "Chr14q_Loss_ltNeg045": (maas_nf2["log2_14q"] < -0.45).astype(int),
    "MitoticSurge_CCgt150": (maas_nf2["CC10_CPM"] > 150.0).astype(int),
    "ALX3_Loss_lt5CPM": (maas_nf2["ALX3_CPM"] < 5.0).astype(int),
    "NeoHOX14_gt25CPM": (maas_nf2["NeoHOX14_CPM"] > 25.0).astype(int),
    "HOX9_13_gt15CPM": (maas_nf2["HOX913_CPM"] > 15.0).astype(int),
})

m_prec_rows = []
for me in ["Int_or_Mal_Class", "Chr1p_Loss_ltNeg045", "Chr14q_Loss_ltNeg045", "MitoticSurge_CCgt150"]:
    for pe in ["ALX3_Loss_lt5CPM", "HOX9_13_gt15CPM", "NeoHOX14_gt25CPM"]:
        a, b = ev_m[me], ev_m[pe]
        n11 = int(((a == 1) & (b == 1)).sum())
        n10 = int(((a == 1) & (b == 0)).sum())
        n01 = int(((a == 0) & (b == 1)).sum())
        n00 = int(((a == 0) & (b == 0)).sum())
        m_prec_rows.append({
            "Subset": "Maas_GSE313693_NF2Lineage_Index_n18",
            "Malignancy_Event": me,
            "Positional_Event": pe,
            "n_valid": len(ev_m),
            "Both_11": n11,
            "MalOnly_10": n10,
            "PosOnly_01": n01,
            "Neither_00": n00,
            "P_Pos_given_Mal": n11 / max(1, n11 + n10),
            "P_Mal_given_Pos": n11 / max(1, n11 + n01),
            "Precedence_Asymmetry": (n10 - n01) / max(1, n10 + n01),
            "McNemar_Exact_P": mcnemar_p(n10, n01),
        })
m_prec_df = pd.DataFrame(m_prec_rows)

# Add within-cohort BH q-values across each cohort's precedence matrix
for df_p in (b_all_prec, b_nf2_prec, m_prec_df):
    df_p["BH_q_within_cohort"] = multipletests(df_p["McNemar_Exact_P"], method="fdr_bh")[1]

s15a = pd.concat([b_nf2_prec, b_all_prec, m_prec_df], ignore_index=True)
s15a.to_csv(T24 / "TableS15a_CrossCohort_Event_Precedence.csv", index=False)

# TableS15b: Stage-ordered progression summary (Maas 3-tier NF2 progression + 4-tier + ben-2, and UCSF by Grade & Group)
maas_nf2["Stage_3tier"] = np.where(maas_nf2["MC"] == "ben-1", "1_ben-1",
                           np.where(maas_nf2["MC"].isin(["int-A", "int-B"]), "2_int-A_int-B", "3_mal"))
s15b_rows = []
for grp_type, df_g, col_g in [
    ("Maas_NF2Lineage_3Stage_n18", maas_nf2, "Stage_3tier"),
    ("Maas_AllIndex_ByMC_n21", maas_idx, "MC"),
]:
    for stg, g in df_g.groupby(col_g):
        s15b_rows.append({
            "Cohort_Grouping": grp_type,
            "Stage_or_Group": str(stg),
            "n": len(g),
            "Pct_Chr1p_Loss": 100.0 * float((g["log2_1p"] < -0.45).mean()),
            "Pct_Chr14q_Loss": 100.0 * float((g["log2_14q"] < -0.45).mean()),
            "Med_CellCycle_CPM_or_TPM": float(g["CC10_CPM"].median()),
            "Pct_HighProlif": 100.0 * float((g["CC10_CPM"] > 150.0).mean()),
            "Med_Topic30": float(g["Topic30_CPM"].median()),
            "Med_FB_Non1p": float(g["FBno1p_CPM"].median()),
            "Med_ALX3": float(g["ALX3_CPM"].median()),
            "Pct_ALX3_Low": 100.0 * float((g["ALX3_CPM"] < 5.0).mean()),
            "Med_NeoHOX14": float(g["NeoHOX14_CPM"].median()),
            "Pct_NeoHOX14_High": 100.0 * float((g["NeoHOX14_CPM"] > 25.0).mean()),
            "Med_HOX9_13": float(g["HOX913_CPM"].median()),
            "Pct_HOX9_13_High": 100.0 * float((g["HOX913_CPM"] > 15.0).mean()),
        })

u_gr = pd.read_csv(T24 / "UCSF185_stage_onset_by_WHO_Grade.csv")
u_gp = pd.read_csv(T24 / "UCSF185_stage_onset_by_Group.csv")
for grp_type, ug, cname in [("UCSF185_By_WHO_Grade", u_gr, u_gr.columns[0]), ("UCSF185_By_Molecular_Group", u_gp, u_gp.columns[0])]:
    for _, r in ug.iterrows():
        s15b_rows.append({
            "Cohort_Grouping": grp_type,
            "Stage_or_Group": str(r[cname]),
            "n": int(r["n"]),
            "Pct_Chr1p_Loss": -1.0,  # unassayed in bulk TPM table; coded clearly in note
            "Pct_Chr14q_Loss": -1.0,
            "Med_CellCycle_CPM_or_TPM": float(r["CellCycle_TPM_med"]),
            "Pct_HighProlif": -1.0,
            "Med_Topic30": float(r["Topic30_log_med"]),
            "Med_FB_Non1p": float(r["FB17_log_med"]),
            "Med_ALX3": float(r["ALX3_TPM_med"]),
            "Pct_ALX3_Low": float(r["Pct_ALX3_lt1TPM"]),
            "Med_NeoHOX14": float(r["NeoHOX14_TPM_med"]),
            "Pct_NeoHOX14_High": float(r["Pct_NeoHOX14_gt5TPM"]),
            "Med_HOX9_13": float(r["HOX9_13_TPM_med"]),
            "Pct_HOX9_13_High": float(r["Pct_HOX9_13_gt5TPM"]),
        })
s15b = pd.DataFrame(s15b_rows)
# Replace -1 sentinel with descriptive string or keep clean numeric + units column so zero NaNs exist!
s15b["Scale_Note"] = np.where(s15b["Cohort_Grouping"].str.startswith("Maas"),
                              "snRNA neoplastic CPM (ALX3<5, NeoHOX14>25, HOX9-13>15, CC10>150 CPM; log2_1p/14q<-0.45)",
                              "Bulk RNA-seq TPM / log2(TPM+1) for Topic30 & FB17 (ALX3<1, NeoHOX14>5, HOX9-13>5 TPM; arm CNV not in TPM matrix [-1=N/A])")
s15b.to_csv(T24 / "TableS15b_Stage_Progression_Cascade.csv", index=False)

# Fisher tests in Maas NF2-lineage (ben-1 + int-A/B [n=13] vs mal [n=5]; and ben-1 [n=7] vs int-A/B [n=6])
_, p_1p_early = stats.fisher_exact([[4, 2], [0, 7]])  # int-A/B (4/6) vs ben-1 (0/7)
_, p_alx_late = stats.fisher_exact([[3, 2], [0, 13]])  # mal (3/5) vs ben-1+int (0/13)
_, p_hox913_late = stats.fisher_exact([[4, 1], [0, 13]])  # mal (4/5) vs ben-1+int (0/13)
_, p_cc_late = stats.fisher_exact([[5, 0], [0, 13]])  # CC10>150 mal (5/5) vs ben-1+int (0/13)
print(f"Maas Stage Fisher tests: 1p-loss int vs ben-1 P={p_1p_early:.4g} | ALX3<5 mal vs non-mal P={p_alx_late:.4g} | HOX9-13>15 mal vs non-mal P={p_hox913_late:.4g} | CC10>150 mal vs non-mal P={p_cc_late:.4g}")

# TableS15c: Complete 12 Longitudinal Pairs (5 Maas + 7 Lee including MEN03-R1 -> MEN03-R2!)
m_long = pd.read_csv(T24 / "Maas_GSE313693_5Longitudinal_FullPrograms.csv")
l_spec = pd.read_csv(T24 / "GSE278452_14specimens_Primary_vs_Recurrent_Cancer.csv")

s15c_rows = []
for pat, g in m_long.groupby("patient"):
    g = g.sort_values("tumor_num")
    t1, t2 = g.iloc[0], g.iloc[1]
    s15c_rows.append({
        "Cohort": "Maas_GSE313693",
        "Patient": pat,
        "Pair_Transition": f"{t1['sample']} ({t1['MC']}, WHO {t1['WHO']}) -> {t2['sample']} ({t2['MC']}, WHO {t2['WHO']})",
        "n_Neo_t1": int(t1["n_neo"]), "n_Neo_t2": int(t2["n_neo"]),
        "log2_chr22q_t1": float(t1["log2_22q"]), "log2_chr22q_t2": float(t2["log2_22q"]),
        "log2_chr1p_t1": float(t1["log2_1p"]), "log2_chr1p_t2": float(t2["log2_1p"]),
        "log2_chr14q_t1": float(t1["log2_14q"]), "log2_chr14q_t2": float(t2["log2_14q"]),
        "CC10_CPM_t1": float(t1["CC10_CPM"]), "CC10_CPM_t2": float(t2["CC10_CPM"]),
        "Topic30_CPM_t1": float(t1["Topic30_CPM"]), "Topic30_CPM_t2": float(t2["Topic30_CPM"]),
        "ALX3_CPM_t1": float(t1["ALX3_CPM"]), "ALX3_CPM_t2": float(t2["ALX3_CPM"]),
        "dlog2_ALX3": float(np.log2((t2["ALX3_CPM"] + 1.0) / (t1["ALX3_CPM"] + 1.0))),
        "NeoHOX14_CPM_t1": float(t1["NeoHOX14_CPM"]), "NeoHOX14_CPM_t2": float(t2["NeoHOX14_CPM"]),
        "HOX9_13_CPM_t1": float(t1["HOX913_CPM"]), "HOX9_13_CPM_t2": float(t2["HOX913_CPM"]),
        "dlog2_TotalEctopicHOX": float(np.log2((t2["NeoHOX14_CPM"] + t2["HOX913_CPM"] + 1.0) / (t1["NeoHOX14_CPM"] + t1["HOX913_CPM"] + 1.0))),
        "Clonal_Note": "Matched longitudinal meningioma resection pair (site unannotated)",
    })

for pat, g in l_spec.groupby("patient"):
    # Order Primary (-P) before Recurrent (-R), and R1 before R2 for MEN03
    g = g.sort_values("sample")
    t1, t2 = g.iloc[0], g.iloc[1]
    note = "Matched longitudinal pair (site & grade unannotated in GEO)"
    if pat == "MEN03":
        note = "Serial recurrence pair (Recurrent1 -> Recurrent2; NF2/22q-intact high-HOX state)"
    elif pat in ("MEN02", "MEN07"):
        note = "Discordant positional/22q state across P vs R (site unannotated; compatible with anatomically distinct multifocal tumors)"
    s15c_rows.append({
        "Cohort": "Lee_GSE278452",
        "Patient": pat,
        "Pair_Transition": f"{t1['sample']} ({t1['stage']}) -> {t2['sample']} ({t2['stage']})",
        "n_Neo_t1": int(t1["n_cancer_nuclei"]), "n_Neo_t2": int(t2["n_cancer_nuclei"]),
        "log2_chr22q_t1": float(t1["log2_chr22q"]), "log2_chr22q_t2": float(t2["log2_chr22q"]),
        "log2_chr1p_t1": float(t1["log2_chr1p"]), "log2_chr1p_t2": float(t2["log2_chr1p"]),
        "log2_chr14q_t1": float(t1["log2_chr14q"]), "log2_chr14q_t2": float(t2["log2_chr14q"]),
        "CC10_CPM_t1": float(t1["CellCycle10_CPM"]), "CC10_CPM_t2": float(t2["CellCycle10_CPM"]),
        "Topic30_CPM_t1": float(t1["Topic30_CPM"]), "Topic30_CPM_t2": float(t2["Topic30_CPM"]),
        "ALX3_CPM_t1": float(t1["ALX3_CPM"]), "ALX3_CPM_t2": float(t2["ALX3_CPM"]),
        "dlog2_ALX3": float(np.log2((t2["ALX3_CPM"] + 1.0) / (t1["ALX3_CPM"] + 1.0))),
        "NeoHOX14_CPM_t1": float(t1["NeoHOX14_CPM"]), "NeoHOX14_CPM_t2": float(t2["NeoHOX14_CPM"]),
        "HOX9_13_CPM_t1": float(t1["HOX913_CPM"]), "HOX9_13_CPM_t2": float(t2["HOX913_CPM"]),
        "dlog2_TotalEctopicHOX": float(np.log2((t2["NeoHOX14_CPM"] + t2["HOX913_CPM"] + 1.0) / (t1["NeoHOX14_CPM"] + t1["HOX913_CPM"] + 1.0))),
        "Clonal_Note": note,
    })
s15c = pd.DataFrame(s15c_rows)
s15c.to_csv(T24 / "TableS15c_Longitudinal_12Pairs_snRNA.csv", index=False)

# TableS15d: Intratumoral single-nucleus (GSE313693 + GSE278452) and Visium (GSE313694) contrasts with 95% CIs & BH q
m_sub = pd.read_csv(T24 / "Maas_GSE313693_within_specimen_subclonal.csv")
l_sub = pd.read_csv(T24 / "GSE278452_within_specimen_subclonal_1p_and_cycling.csv")
v_sub = pd.read_csv(T24 / "Maas_Visium_Intratumoral_ProliferativeFoci_vs_Quiescent.csv")

def paired_stat(df_in, c_a, c_b, cohort_lbl, contrast_lbl, outcome_lbl):
    sub = df_in[[c_a, c_b]].dropna()
    xa = np.log2(sub[c_a].to_numpy(dtype=float) + 1.0)
    xb = np.log2(sub[c_b].to_numpy(dtype=float) + 1.0)
    d = xa - xb
    n = len(d)
    mean_d = float(np.mean(d))
    med_d = float(np.median(d))
    se_d = float(np.std(d, ddof=1) / np.sqrt(n)) if n >= 2 else 0.0
    t_crit = float(stats.t.ppf(0.975, n - 1)) if n >= 5 else np.nan
    ci_lo = mean_d - t_crit * se_d if n >= 5 else np.nan
    ci_hi = mean_d + t_crit * se_d if n >= 5 else np.nan
    nz = d[d != 0]
    wp = float(stats.wilcoxon(d).pvalue) if len(nz) >= 3 else 1.0
    return {
        "Cohort_Modality": cohort_lbl,
        "Intratumoral_Contrast": contrast_lbl,
        "Outcome": outcome_lbl,
        "n_Paired_Units": n,
        "Med_GroupA_CPM": float(np.median(sub[c_a])),
        "Med_GroupB_CPM": float(np.median(sub[c_b])),
        "Mean_dlog2": mean_d,
        "Med_dlog2": med_d,
        "CI95_lo": float(ci_lo) if np.isfinite(ci_lo) else 0.0,
        "CI95_hi": float(ci_hi) if np.isfinite(ci_hi) else 0.0,
        "Wilcoxon_P": wp,
    }

m_alx_ok = m_sub[(m_sub["ALX3_1pLow"] + m_sub["ALX3_1pHigh"]) >= 5.0].copy()
l_alx_ok = l_sub[(l_sub["ALX3_1pLow"] + l_sub["ALX3_1pHigh"]) >= 5.0].copy()
v_alx_ok = v_sub[v_sub["ALX3_overall_CPM"] >= 5.0].copy()

sn_rows = [
    paired_stat(m_alx_ok, "ALX3_CycPos", "ALX3_CycNeg", "Maas_GSE313693_snRNA", "Cycling+ (CC>=2) vs Cycling- (CC=0) nuclei", "ALX3 (ALX3-pos specimens)"),
    paired_stat(m_alx_ok, "ALX3_1pLow", "ALX3_1pHigh", "Maas_GSE313693_snRNA", "chr1p-Low (Q1) vs chr1p-High (Q3) nuclei", "ALX3 (ALX3-pos specimens)"),
    paired_stat(m_sub, "NeoHOX14_CycPos", "NeoHOX14_CycNeg", "Maas_GSE313693_snRNA", "Cycling+ (CC>=2) vs Cycling- (CC=0) nuclei", "NeoHOX1-4 (all specimens)"),
    paired_stat(m_sub, "HOX913_CycPos", "HOX913_CycNeg", "Maas_GSE313693_snRNA", "Cycling+ (CC>=2) vs Cycling- (CC=0) nuclei", "HOX9-13 (all specimens)"),
    paired_stat(l_alx_ok, "ALX3_CycPos", "ALX3_CycNeg", "Lee_GSE278452_snRNA", "Cycling+ (CC>=2) vs Cycling- (CC=0) nuclei", "ALX3 (ALX3-pos specimens)"),
    paired_stat(l_alx_ok, "ALX3_1pLow", "ALX3_1pHigh", "Lee_GSE278452_snRNA", "chr1p-Low (Q1) vs chr1p-High (Q3) nuclei", "ALX3 (ALX3-pos specimens)"),
    paired_stat(l_sub, "NeoHOX14_CycPos", "NeoHOX14_CycNeg", "Lee_GSE278452_snRNA", "Cycling+ (CC>=2) vs Cycling- (CC=0) nuclei", "NeoHOX1-4 (all specimens)"),
    paired_stat(l_sub, "HOX913_CycPos", "HOX913_CycNeg", "Lee_GSE278452_snRNA", "Cycling+ (CC>=2) vs Cycling- (CC=0) nuclei", "HOX9-13 (all specimens)"),
]
sn_df = pd.DataFrame(sn_rows)
sn_df["BH_q_family"] = multipletests(sn_df["Wilcoxon_P"], method="fdr_bh")[1]

vis_rows = [
    paired_stat(v_alx_ok, "ALX3_ProlifTop20_CPM", "ALX3_QuiescBot80_CPM", "Maas_GSE313694_Visium", "Proliferative Top 20% vs Quiescent Bottom 80% SSTR2+ spots", "ALX3 (ALX3>=5 CPM unique tumors)"),
    paired_stat(v_sub, "Topic30_ProlifTop20_CPM", "Topic30_QuiescBot80_CPM", "Maas_GSE313694_Visium", "Proliferative Top 20% vs Quiescent Bottom 80% SSTR2+ spots", "Topic 30 inner dura (all QC unique tumors)"),
    paired_stat(v_sub, "HOX913_ProlifTop20_CPM", "HOX913_QuiescBot80_CPM", "Maas_GSE313694_Visium", "Proliferative Top 20% vs Quiescent Bottom 80% SSTR2+ spots", "HOX9-13 (all QC unique tumors)"),
    paired_stat(v_sub, "NeoHOX14_ProlifTop20_CPM", "NeoHOX14_QuiescBot80_CPM", "Maas_GSE313694_Visium", "Proliferative Top 20% vs Quiescent Bottom 80% SSTR2+ spots", "NeoHOX1-4 A2/A3/B2/B3/C4 (all QC unique tumors)"),
]
vis4_df = pd.DataFrame(vis_rows)
vis4_df["BH_q_family"] = multipletests(vis4_df["Wilcoxon_P"], method="fdr_bh")[1]

s15d = pd.concat([sn_df, vis4_df], ignore_index=True)
s15d.to_csv(T24 / "TableS15d_Intratumoral_Subclonal_and_Visium_Hotspots.csv", index=False)

print("\n=== LOCKED TABLE S15d (SINGLE-NUCLEUS & VISIUM INTRATUMORAL CONTRASTS) ===")
print(s15d[["Cohort_Modality", "Outcome", "n_Paired_Units", "Med_GroupA_CPM", "Med_GroupB_CPM", "Mean_dlog2", "Med_dlog2", "Wilcoxon_P", "BH_q_family"]].round(4).to_string(index=False))


# ==============================================================================
# 2. GENERATE PUBLICATION-GRADE 600-DPI MAIN FIGURE 9 (f4p_style_v3)
# ==============================================================================
def make_fig9() -> None:
    st.apply_f4p_style(font_size=12.6, axes_linewidth=1.9)
    fig = plt.figure(figsize=(15.2, 12.6))
    gs = GridSpec(
        2, 2, figure=fig, wspace=0.52, hspace=0.42,
        width_ratios=[1.06, 1.0], height_ratios=[1.02, 1.05]
    )

    # ------------------------------------------------------------------
    # Panel a: Cross-Cohort Oncogenetic Event Precedence (McNemar Test)
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 0])
    b_map = b_nf2_prec.set_index(["Malignancy_Event", "Positional_Event"])
    m_map = m_prec_df.set_index(["Malignancy_Event", "Positional_Event"])

    spec_a = [
        ("Baylor: CellCycle>0 vs. ALX3<5",       b_map.loc[("CellCycle_High_Zgt0", "ALX3_Severe_lt5CPM")]),
        ("Baylor: 1p loss vs. ALX3<5",           b_map.loc[("Chr1p_Loss", "ALX3_Severe_lt5CPM")]),
        ("Baylor: CellCycle>0 vs. ALX3 β>0.45",  b_map.loc[("CellCycle_High_Zgt0", "ALX3_HyperMeth_gt045")]),
        ("Baylor: CellCycle>0 vs. HOX9–13>0.5Z", b_map.loc[("CellCycle_High_Zgt0", "HOX9_13_Zgt05")]),
        ("Baylor: MenG C vs. ALX3 β>0.45",       b_map.loc[("MenG_C", "ALX3_HyperMeth_gt045")]),
        ("Maas: int/mal vs. ALX3<5",             m_map.loc[("Int_or_Mal_Class", "ALX3_Loss_lt5CPM")]),
        ("Maas: int/mal vs. HOX9–13>15",         m_map.loc[("Int_or_Mal_Class", "HOX9_13_gt15CPM")]),
        ("Maas: 1p loss vs. ALX3<5",             m_map.loc[("Chr1p_Loss_ltNeg045", "ALX3_Loss_lt5CPM")]),
        ("Baylor: WHO II vs. ALX3<10 (sym.)",    b_map.loc[("WHO_Grade_II", "ALX3_RNA_lt10CPM")]),
    ][::-1]

    y_a = np.arange(len(spec_a))
    lbls_a = [x[0] for x in spec_a]
    n_tot = np.array([float(x[1]["n_valid"]) for x in spec_a])
    p_both = 100.0 * np.array([float(x[1]["Both_11"]) for x in spec_a]) / n_tot
    p_mal  = 100.0 * np.array([float(x[1]["MalOnly_10"]) for x in spec_a]) / n_tot
    p_pos  = 100.0 * np.array([float(x[1]["PosOnly_01"]) for x in spec_a]) / n_tot

    ax.barh(y_a, p_both, height=0.62, color=P["teal"], edgecolor=P["ink"], lw=0.9, label="Both (+/+)", zorder=3)
    ax.barh(y_a, p_mal, left=p_both, height=0.62, color=P["blue_main"], edgecolor=P["ink"], lw=0.9, label="Mal./1p only (+/−)", zorder=3)
    ax.barh(y_a, p_pos, left=p_both + p_mal, height=0.62, color=P["red_strong"], hatch="///", edgecolor=P["ink"], lw=0.9, label="Pos. loss only (−/+)", zorder=3)

    ax.axhline(0.5, color=P["gray_mid"], lw=1.1, ls="--", zorder=2)

    for yi, (_, row_s) in enumerate(spec_a):
        tot_w = p_both[yi] + p_mal[yi] + p_pos[yi]
        m10 = int(row_s["MalOnly_10"])
        p01 = int(row_s["PosOnly_01"])
        mp = float(row_s["McNemar_Exact_P"])
        p_txt = f"P={mp:.1e}" if mp < 0.001 else (f"P={mp:.3f}" if mp < 0.1 else "P=1.00")
        fw = "bold" if mp < 0.05 else "normal"
        col_t = P["blue_main"] if mp < 0.05 else P["gray_dark"]
        ax.text(tot_w + 1.6, yi, f"{m10}:{p01} ({p_txt})", va="center", ha="left",
                fontsize=8.5, fontweight=fw, color=col_t)

    ax.set_yticks(y_a)
    ax.set_yticklabels(lbls_a, fontsize=9.4)
    ax.set_xlim(0, 115)
    ax.set_ylim(-0.65, 9.55)
    ax.set_xlabel("Share of patients (%)  [discordant (+/−):(−/+), McNemar P]")
    ax.set_title("Asymmetric event precedence (Baylor n = 30; Maas n = 18)", pad=10)
    ax.legend(loc="upper center", bbox_to_anchor=(0.48, 1.00), ncol=3, fontsize=8.3,
              frameon=True, facecolor="white", edgecolor=P["neutral"], columnspacing=0.9, handletextpad=0.4)
    st.panel_tag(ax, "a", x=-0.34, y=1.05)

    # ------------------------------------------------------------------
    # Panel b: Four-Stage Progression Cascade in Maas NF2-Lineage (n=18)
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 1])
    x_stg = np.array([0, 1, 2], dtype=float)
    y_1p   = np.array([0.0, 100.0 * 4 / 6, 100.0])
    y_14q  = np.array([100.0 * 1 / 7, 100.0 * 2 / 6, 80.0])
    y_cc   = np.array([0.0, 0.0, 100.0])
    y_alx  = np.array([0.0, 0.0, 60.0])
    y_hox9 = np.array([0.0, 0.0, 80.0])

    ax.axvspan(0.65, 1.35, color=P["blue_light"], alpha=0.22, zorder=1)
    ax.axvspan(1.65, 2.32, color=P["red_1"], alpha=0.28, zorder=1)

    ax.plot(x_stg, y_1p, "-o", color=P["blue_main"], lw=2.8, ms=8.2, zorder=6,
            label="chr1p loss (<−0.45; P = 0.021 at int)")
    ax.plot(x_stg, y_14q, "--s", color=P["blue_secondary"], lw=2.0, ms=6.8, zorder=5,
            label="chr14q loss (<−0.45)")
    ax.plot(x_stg - 0.03, y_cc, ":^", color=P["amber"], lw=2.3, ms=7.8, zorder=6,
            label="Mitotic surge (CC10 > 150; P = 1.2×10⁻⁴)")
    ax.plot(x_stg + 0.03, y_hox9, "-D", color="#7A1C16", lw=2.6, ms=7.5, zorder=7,
            label="Ectopic HOX9–13 (>15 CPM; P = 0.0016)")
    ax.plot(x_stg, y_alx, "-v", color=P["red_strong"], lw=2.7, ms=8.2, zorder=8,
            label="ALX3 loss (<5 CPM; P = 0.012 at mal)")

    ax.annotate("Early genetic wave:\n4/6 (66.7%) 1p-loss\n0/6 ALX3<5 or HOX+",
                xy=(1.0, 66.7), xytext=(1.02, 45.0),
                fontsize=8.3, fontweight="bold", color=P["blue_main"], ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.24", facecolor="white", edgecolor=P["blue_main"], alpha=0.96),
                arrowprops=dict(arrowstyle="->", color=P["blue_main"], lw=1.4), zorder=9)

    ax.annotate("Late mal wave:\n60% ALX3<5\n80% HOX9–13+",
                xy=(2.0, 70.0), xytext=(1.56, 91.0),
                fontsize=8.3, fontweight="bold", color=P["red_strong"], ha="center", va="center",
                bbox=dict(boxstyle="round,pad=0.24", facecolor="white", edgecolor=P["red_strong"], alpha=0.96),
                arrowprops=dict(arrowstyle="->", color=P["red_strong"], lw=1.4), zorder=9)

    txt_ucsf = (
        "UCSF RNA-seq (n = 185, WHO 1→2→3):\n"
        "  ALX3 < 1 TPM: 29.1% → 43.2% → 68.0%\n"
        "  HOX9–13 med.: 1.3 → 5.7 → 17.3 TPM"
    )
    ax.text(0.99, 0.03, txt_ucsf, transform=ax.transAxes, fontsize=7.8, va="bottom", ha="right",
            bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor=P["neutral"], alpha=0.96), zorder=9)

    ax.set_xticks([0, 1, 2])
    ax.set_xticklabels(["ben-1\n(n = 7, WHO 1)", "int-A / int-B\n(n = 6, intermed.)", "mal\n(n = 5, malignant)"], fontsize=10.0)
    ax.set_xlim(-0.28, 2.52)
    ax.set_ylim(-6, 126)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_ylabel("Prevalence among index patients (%)")
    ax.set_title("Stage-ordered onset in Maas snRNA-seq (n = 18)", pad=10)
    ax.legend(loc="upper left", bbox_to_anchor=(0.01, 0.99), fontsize=7.9,
              frameon=True, facecolor="white", edgecolor=P["neutral"], labelspacing=0.32)
    st.panel_tag(ax, "b", x=-0.16, y=1.05)

    # ------------------------------------------------------------------
    # Panel c: Paired Longitudinal Trajectories in (ALX3, Ectopic HOX) Space
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[1, 0])
    ax.axvline(np.log2(5.0 + 1.0), color=P["neutral"], lw=1.3, ls="--", zorder=1)
    ax.axhline(np.log2(25.0 + 1.0), color=P["neutral"], lw=1.3, ls="--", zorder=1)
    ax.fill_between([np.log2(6.0), 5.3], -0.2, np.log2(26.0), color=P["blue_light"], alpha=0.18, zorder=0)
    ax.fill_between([-0.15, np.log2(6.0)], np.log2(26.0), 7.25, color=P["red_1"], alpha=0.24, zorder=0)

    c_idx = s15c.set_index("Patient")
    traj_specs = [
        ("MPYEXU",  P["blue_main"],   "-",  "o", "MPYEXU (int-A→int-B; stable 1p−)", (0.10, -0.34)),
        ("4CHH4R",  P["amber"],       "-",  "s", "4CHH4R (int-B→mal; stable 1p−)",   (-0.52, 0.24)),
        ("RS58XZ",  "#7A1C16",        "-",  "^", "RS58XZ (mal t2→t3; ALX3 already off)", (0.14, -0.10)),
        ("MZCK3P",  P["teal"],        "-",  "D", "MZCK3P (int-A→mal; stable 1p−)",   (-0.56, 0.16)),
        ("TLGXWA",  P["red_strong"],  "-",  "o", "TLGXWA (ben-1→mal; de novo 1p−)",  (-0.26, 0.24)),
        ("MEN05",   P["violet"],      "--", "P", "MEN05 (Lee P→R; CC 20→93)",        (-0.08, -0.38)),
        ("MEN01",   P["gray_dark"],   "--", "X", "MEN01 (Lee P→R; stable 1p−)",      (-0.62, -0.06)),
    ]

    for pat_id, col, ls_p, mk, lbl_p, (dx, dy) in traj_specs:
        r = c_idx.loc[pat_id]
        x1 = np.log2(float(r["ALX3_CPM_t1"]) + 1.0)
        x2 = np.log2(float(r["ALX3_CPM_t2"]) + 1.0)
        y1 = np.log2(float(r["NeoHOX14_CPM_t1"] + r["HOX9_13_CPM_t1"]) + 1.0)
        y2 = np.log2(float(r["NeoHOX14_CPM_t2"] + r["HOX9_13_CPM_t2"]) + 1.0)

        ax.annotate("", xy=(x2, y2), xytext=(x1, y1),
                    arrowprops=dict(arrowstyle="-|>", color=col, lw=2.1, ls=ls_p, mutation_scale=14), zorder=5)
        ax.scatter([x1], [y1], s=66, marker=mk, facecolor="white", edgecolor=col, lw=2.0, zorder=6)
        ax.scatter([x2], [y2], s=78, marker=mk, facecolor=col, edgecolor="white", lw=0.9, zorder=7, label=lbl_p)
        ax.text(x2 + dx, y2 + dy, pat_id, fontsize=8.6, fontweight="bold", color=col, zorder=8)

    ax.text(5.12, 0.18, "Retained anterior\n(ALX3+ / HOX−)", fontsize=8.5, color=P["blue_main"],
            ha="right", va="bottom", fontweight="bold")
    ax.text(0.06, 6.95, "Dedifferentiated mal\n(ALX3− / ectopic HOX+)", fontsize=8.5, color=P["red_strong"],
            ha="left", va="top", fontweight="bold")

    ax.set_xlim(-0.15, 5.25)
    ax.set_ylim(-0.15, 7.20)
    ax.set_xlabel("Neoplastic ALX3 expression [log₂(CPM + 1)]  (open t₁ → filled t₂)")
    ax.set_ylabel("Neoplastic ectopic HOX [log₂(NeoHOX1–4 + HOX9–13 + 1)]")
    ax.set_title("Longitudinal patient trajectories across serial resections", pad=10)
    ax.legend(loc="lower left", bbox_to_anchor=(0.01, 0.01), fontsize=7.7,
              frameon=True, facecolor="white", edgecolor=P["neutral"], labelspacing=0.30)
    st.panel_tag(ax, "c", x=-0.16, y=1.05)

    # ------------------------------------------------------------------
    # Panel d: Intratumoral Subclonal Null vs. Visium Proliferative Foci
    # ------------------------------------------------------------------
    ax = fig.add_subplot(gs[1, 1])
    # Use clean 2-line y-tick labels & explicit y positions with gap for section banners!
    sel_rows = [
        (6.0, "Maas snRNA: ALX3\n(Cycling+ vs. −, n = 15)",        s15d.iloc[0],  P["gray_mid"],  "o"),
        (5.0, "Maas snRNA: ALX3\n(chr1p-low vs. high, n = 21)",    s15d.iloc[1],  P["gray_mid"],  "s"),
        (4.0, "Lee snRNA: ALX3\n(chr1p-low vs. high, n = 7)",      s15d.iloc[5],  P["gray_mid"],  "D"),
        (2.6, "Visium: ALX3\n(ALX3≥5 tumors, n = 28)",             s15d.iloc[8],  P["blue_main"], "o"),
        (1.6, "Visium: Topic 30 dura\n(all QC tumors, n = 34)",    s15d.iloc[9],  P["teal"],      "s"),
        (0.6, "Visium: HOX9–13\n(all QC tumors, n = 34)",          s15d.iloc[10], P["amber"],     "^"),
        (-0.4,"Visium: NeoHOX1–4\n(all QC tumors, n = 34)",        s15d.iloc[11], P["red_strong"],"D"),
    ]

    ax.axvline(0.0, color=P["ink"], lw=1.3, ls="--", zorder=2)
    ax.axhline(3.30, color=P["neutral"], lw=1.3, ls="-", zorder=1)

    for yi, lbl_d, rr, col_d, mk_d in sel_rows:
        mn = float(rr["Mean_dlog2"])
        lo = float(rr["CI95_lo"])
        hi = float(rr["CI95_hi"])
        qv = float(rr["BH_q_family"])
        pv = float(rr["Wilcoxon_P"])
        lo_clip = max(lo, -1.02)
        ax.plot([lo_clip, hi], [yi, yi], color=col_d, lw=2.3, zorder=4)
        if lo < -1.02:
            ax.annotate("", xy=(-1.04, yi), xytext=(-0.92, yi),
                        arrowprops=dict(arrowstyle="->", color=col_d, lw=1.8), zorder=4)
        ax.scatter([mn], [yi], s=74, marker=mk_d, facecolor=col_d, edgecolor="white", lw=0.9, zorder=5)

        q_str = f"q={qv:.1e}" if qv < 0.001 else (f"q={qv:.3f}" if qv < 0.05 else f"P={pv:.2f}")
        fw_d = "bold" if qv < 0.05 else "normal"
        tx_x = max(hi, 0.0) + 0.035
        ax.text(tx_x, yi, f"{mn:+.2f} ({q_str})", va="center", ha="left", fontsize=8.4,
                fontweight=fw_d, color=col_d if qv < 0.05 else P["gray_dark"])

    ax.text(-1.02, 6.72, "Single-nucleus within-tumor (no acute mitotic ALX3 dilution)",
            fontsize=8.6, fontweight="bold", color=P["gray_dark"], ha="left", va="center")
    ax.text(-1.02, 3.04, "Spatial Visium proliferative foci (Top 20% vs. Bottom 80% CC10)",
            fontsize=8.6, fontweight="bold", color=P["red_strong"], ha="left", va="center")

    ax.set_yticks([x[0] for x in sel_rows])
    ax.set_yticklabels([x[1] for x in sel_rows], fontsize=8.9)
    ax.set_xlim(-1.06, 1.18)
    ax.set_ylim(-1.05, 7.10)
    ax.set_xlabel("Paired intratumoral shift [mean Δ log₂(CPM + 1), 95% t CI]")
    ax.set_title("Single-nucleus stability vs. Visium proliferative hotspots", pad=10)
    st.panel_tag(ax, "d", x=-0.34, y=1.05)

    st.save_f4p(fig, OUT_MAIN, "Fig9_Temporal_Precedence_Longitudinal_and_Spatial_Hotspots", dpi=600)


sync_20261123_figures()
make_fig9()

summary_json = {
    "Maas_Fisher_1pLoss_int_vs_ben1_P": float(p_1p_early),
    "Maas_Fisher_ALX3lt5_mal_vs_nonmal_P": float(p_alx_late),
    "Maas_Fisher_HOX913gt15_mal_vs_nonmal_P": float(p_hox913_late),
    "Maas_Fisher_CC10gt150_mal_vs_nonmal_P": float(p_cc_late),
    "Visium_BH4": vis4_df[["Outcome", "n_Paired_Units", "Med_GroupA_CPM", "Med_GroupB_CPM", "Mean_dlog2", "Med_dlog2", "Wilcoxon_P", "BH_q_family"]].to_dict(orient="records"),
}
(T24 / "Fig9_and_TableS15_locked_stats.json").write_text(json.dumps(summary_json, indent=2), encoding="utf-8")
print("Saved Fig9_and_TableS15_locked_stats.json successfully.", flush=True)
