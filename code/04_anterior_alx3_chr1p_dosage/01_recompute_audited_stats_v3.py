"""
Revision 2026-11-20 v3 — Module 1:
Unified, fully audited statistical recomputation resolving every P1/P2/P3 finding
from results/manuscript_audit_20261120_v2 without modifying any frozen audit snapshot.

Outputs all clean v3 statistical tables into results/revision_20261120_v3/.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats
from statsmodels.duration.hazard_regression import PHReg

sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
AUDIT = ROOT / "results/manuscript_audit_20261120_v2"
R19 = ROOT / "results/revision_20261119"
R20 = ROOT / "results/revision_20261120"
BLK = ROOT / "results/reaudit_20261118/bulk_logic"
METH17 = ROOT / "results/revision_20261117/methylation"
EXT = ROOT / "results/reaudit_20261118/external_rescue/corrected_metadata"

OUT = ROOT / "results/revision_20261120_v3"
OUT.mkdir(parents=True, exist_ok=True)


def bh_adjust(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n, dtype=float)
    prev = 1.0
    for rk in range(n - 1, -1, -1):
        ix = order[rk]
        prev = min(prev, p[ix] * n / (rk + 1))
        q[ix] = prev
    return np.clip(q, 0.0, 1.0)


def fit_cox_phreg(df: pd.DataFrame, time_col: str, event_col: str, cols: list[str], ties: str = "efron") -> dict:
    sub = df[[time_col, event_col] + cols].dropna().copy()
    sub = sub[sub[time_col] > 0].copy()
    endog = sub[time_col].to_numpy(dtype=float)
    status = sub[event_col].to_numpy(dtype=int)
    exog = sub[cols].to_numpy(dtype=float)
    res = PHReg(endog, exog, status=status, ties=ties).fit()
    b = float(res.params[0])
    se = float(res.bse[0])
    z = b / se
    p = float(2.0 * stats.norm.sf(abs(z)))
    return {
        "n": int(len(sub)),
        "events": int(status.sum()),
        "n_params": len(cols),
        "HR": float(np.exp(b)),
        "CI95_low": float(np.exp(b - 1.959963984540054 * se)),
        "CI95_high": float(np.exp(b + 1.959963984540054 * se)),
        "p": p,
        "beta": b,
        "se": se,
    }


def main():
    master: dict = {}

    # ==========================================================================
    # 1. BAYLOR N=104 MASTER TABLE + BOX CLINICAL JOIN (B02, B03, B04, B09, B12, B17)
    # ==========================================================================
    b104 = pd.read_csv(R19 / "cranial_deep/Baylor104_survival_input.csv")
    b110 = pd.read_csv(BLK / "Baylor110_fresh_scores_metadata.csv")
    cnv110 = pd.read_csv(R19 / "idat_genomics/Baylor110_rawIDAT_CNV_and_purity.csv")
    m_sc = pd.read_csv(METH17 / "baylor_raw_IDAT_probe_context_sample_scores.csv")
    box_j = pd.read_csv(AUDIT / "root/clinical_endpoint_sources/Box_vs_GEO_RFS_covariate_join.csv")
    cpm_df = pd.read_pickle(BLK / "Baylor110_fresh_CPM.pkl")
    if cpm_df.shape[0] == 110 and cpm_df.shape[1] > 1000:
        cpm_df = cpm_df.T

    # Merge missing metadata cleanly without duplicating columns
    add_b110 = [c for c in ["Age", "Gender", "RNAseq_Platform", "ResectionType", "Simpson_grade",
                            "NF2_mut", "TRAF7_mut", "KLF4_mut", "AKT1_mut", "SMO_mut",
                            "POLR2A_mut", "PIK3CA_mut", "SMARCB1_mut", "MIB",
                            "Endo_Z", "Peri_Z", "Dura_Z", "Mac_Z"]
                if c in b110.columns and c not in b104.columns]
    df104 = b104.merge(b110[["Sample"] + add_b110], on="Sample", how="left")
    add_cnv = [c for c in ["Meth_NonImmune_Purity", "Meth_Immune_Fraction_Proxy", "CNV_ALX3_1p13", "CNV_1p", "CNV_22q"]
               if c in cnv110.columns and c not in df104.columns]
    df104 = df104.merge(cnv110[["Sample_Title"] + add_cnv].rename(columns={"Sample_Title": "Sample"}), on="Sample", how="left")
    add_m = [c for c in ["HOX_Anterior_1_4_TSS_Beta", "HOX_Anterior_1_4_TSS200_Beta"]
             if c in m_sc.columns and c not in df104.columns]
    df104 = df104.merge(m_sc[["Sample"] + add_m], on="Sample", how="left")

    # Add Box RFS columns
    box_cols = ["Sample", "BOX__Date_of_Surgery", "BOX__Last_follow_up_or_recurrence",
                "Box_RFS_days", "Box_RFS_months30", "Box_Event", "GEO_FU_months", "GEO_Event"]
    df104 = df104.merge(box_j[box_cols], on="Sample", how="left")

    # Compute HOX1-4 mean log2(CPM+1) and Endothelial/Stromal scores directly from fresh CPM
    def mean_z(genes):
        avail = [g for g in genes if g in cpm_df.index]
        mat = np.log2(cpm_df.loc[avail, df104["Sample"].values] + 1.0)
        z = mat.sub(mat.mean(axis=1), axis=0).div(mat.std(axis=1, ddof=0), axis=0)
        return z.mean(axis=0).values

    HOX1_4 = ["HOXA1","HOXA2","HOXA3","HOXA4","HOXB1","HOXB2","HOXB3","HOXB4","HOXC4","HOXD1","HOXD3","HOXD4"]
    ENDO = ["PECAM1","CDH5","VWF","CLDN5","KDR","FLT1","ERG","TIE1","TEK","ESAM"]
    PERI = ["RGS5","PDGFRB","CSPG4","ACTA2","MYH11","TAGLN","MCAM","NOTCH3"]
    DURA = ["COL1A1","COL1A2","COL3A1","DCN","LUM","POSTN","PDGFRA","FBLN1","CLEC3B","DPEP1"]
    MAC = ["CD68","CD163","CSF1R","AIF1","C1QA","C1QB","C1QC","TYROBP","PTPRC","ITGAM"]
    CC = ["MKI67","TOP2A","BIRC5","CCNB1","CCNB2","CDC20","AURKA","AURKB","FOXM1","PCNA"]

    df104["HOX1_4_meanlog"] = np.log2(cpm_df.loc[HOX1_4, df104["Sample"].values] + 1.0).mean(axis=0).values
    df104["Endo10_Z"] = mean_z(ENDO)
    df104["Peri8_Z"] = mean_z(PERI)
    df104["Dura10_Z"] = mean_z(DURA)
    df104["Mac10_Z"] = mean_z(MAC)
    df104["CellCycle10_Z"] = mean_z(CC)
    df104["ALX3_CPM"] = cpm_df.loc["ALX3", df104["Sample"].values].values
    df104["Eroded_bin"] = ((df104["ALX3_CPM"] < 10.0) | (df104["ALX3_All_Beta"] > 0.45)).astype(int)

    # Unified STR definition: preserve Unknown (DCC37) as NaN!
    simp = pd.to_numeric(df104["Simpson_grade"], errors="coerce")
    df104["STR_known"] = np.where(simp.notna(), (simp >= 4).astype(float), np.nan)
    df104["STR_published"] = (df104["ResectionType"].astype(str).str.upper() != "GTR").astype(int)
    df104["STR_simpson_fill0"] = (simp.fillna(0) >= 4).astype(int)

    # Check DCC37 & individual driver columns
    unknown_str_samples = df104.loc[df104["STR_known"].isna(), ["Sample", "Op_Site_3tier", "ResectionType", "Simpson_grade"]].to_dict("records")
    master["unknown_STR_samples"] = unknown_str_samples

    # --------------------------------------------------------------------------
    # 1A. CLIVAL HOX1-4 ALL 5 MODELS WITH STRICT HC3 use_t=True (B02)
    # --------------------------------------------------------------------------
    # Check individual driver columns in Baylor110_fresh_scores_metadata.csv
    b110_full = pd.read_csv(BLK / "Baylor110_fresh_scores_metadata.csv")
    drv_raw_cols = ["Has_NF2_Mut", "Has_Chr22Loss", "TRAF7", "KLF4", "AKT1", "SMO", "POLR2A", "PIK3CA", "SMARCB1"]
    df104_drv = df104.merge(b110_full[["Sample"] + [c for c in drv_raw_cols if c in b110_full.columns and c not in df104.columns]], on="Sample", how="left")
    indiv_terms = []
    for c in drv_raw_cols:
        if c in df104_drv.columns:
            col_bin = "ind_" + c
            s = df104_drv[c]
            if s.dtype == bool or pd.api.types.is_numeric_dtype(s):
                df104_drv[col_bin] = (pd.to_numeric(s, errors="coerce").fillna(0) > 0).astype(int)
            else:
                df104_drv[col_bin] = (s.notna() & (~s.astype(str).str.strip().str.upper().isin(["", "NA", "NAN", "WT", "NONE", "N", "NO", "0"]))).astype(int)
            if df104_drv[col_bin].nunique() > 1:
                indiv_terms.append(col_bin)
    assert len(indiv_terms) >= 8, f"Expected >=8 individual driver flags, got {indiv_terms}"
    base_cliv = "HOX_Anterior_1_4_Z ~ C(Op_Site_4sub, Treatment('Anterior')) + C(Driver_Cat, Treatment('NF2_22q')) + Grade_High + Loss1p + Age + C(Gender) + C(RNAseq_Platform)"
    cliv_specs = [
        ("Base_4subsite_n104", base_cliv),
        ("Plus_Endothelial_Score", base_cliv + " + Endo10_Z"),
        ("Plus_Endo_Peri_Dura_Mac", base_cliv + " + Endo10_Z + Peri8_Z + Dura10_Z + Mac10_Z"),
        ("Plus_Endo_and_MethPurity", base_cliv + " + Endo10_Z + Meth_NonImmune_Purity"),
        ("Plus_Individual_Drivers_and_Endo",
         "HOX_Anterior_1_4_Z ~ C(Op_Site_4sub, Treatment('Anterior')) + " + " + ".join(indiv_terms) + " + Grade_High + Loss1p + Age + C(Gender) + C(RNAseq_Platform) + Endo10_Z"),
    ]
    cliv_rows = []
    for mname, form in cliv_specs:
        m = smf.ols(form, data=df104_drv).fit(cov_type="HC3", use_t=True)
        tk = [k for k in m.params.index if "Clival_FM" in k][0]
        ci = m.conf_int().loc[tk]
        row = {
            "Model": mname,
            "n": int(m.nobs),
            "df_resid": int(m.df_resid),
            "Clival_vs_Ant_Beta": float(m.params[tk]),
            "SE_HC3": float(m.bse[tk]),
            "t_stat": float(m.tvalues[tk]),
            "P_HC3_t": float(m.pvalues[tk]),
            "CI95_low": float(ci[0]),
            "CI95_high": float(ci[1]),
        }
        if "Endo10_Z" in m.params.index:
            eci = m.conf_int().loc["Endo10_Z"]
            row["Endo_Beta"] = float(m.params["Endo10_Z"])
            row["Endo_P_HC3_t"] = float(m.pvalues["Endo10_Z"])
            row["Endo_CI_low"] = float(eci[0])
            row["Endo_CI_high"] = float(eci[1])
        # Also extract Other_Posterior vs Anterior for Base
        if mname == "Base_4subsite_n104":
            ok = [k for k in m.params.index if "Other_Posterior" in k][0]
            oci = m.conf_int().loc[ok]
            row["OtherPost_Beta"] = float(m.params[ok])
            row["OtherPost_P_HC3_t"] = float(m.pvalues[ok])
            row["OtherPost_CI_low"] = float(oci[0])
            row["OtherPost_CI_high"] = float(oci[1])
        cliv_rows.append(row)
    cliv_df = pd.DataFrame(cliv_rows)
    cliv_df.to_csv(OUT / "Baylor104_Clival_HOX1_4_HC3t_v3.csv", index=False)
    master["clival_HC3t"] = cliv_rows

    # --------------------------------------------------------------------------
    # 1B. BAYLOR N=104 ADJUSTED METHYLATION-RNA COUPLING WITH FULL COVARIATES (B12)
    # --------------------------------------------------------------------------
    coup_specs = [
        ("ALX3_3tier_full_AgeSex", "RNA_ALX3 ~ ALX3_All_Beta + C(Op_Site_3tier) + C(Driver_Cat) + Grade_High + Loss1p + Age + C(Gender) + C(RNAseq_Platform)", "ALX3_All_Beta"),
        ("ALX3_4sub_full_AgeSex", "RNA_ALX3 ~ ALX3_All_Beta + C(Op_Site_4sub) + C(Driver_Cat) + Grade_High + Loss1p + Age + C(Gender) + C(RNAseq_Platform)", "ALX3_All_Beta"),
        ("ALX3_3tier_noAgeSex", "RNA_ALX3 ~ ALX3_All_Beta + C(Op_Site_3tier) + C(Driver_Cat) + Grade_High + Loss1p + C(RNAseq_Platform)", "ALX3_All_Beta"),
        ("HOX14_TSS_3tier_full_AgeSex", "HOX1_4_meanlog ~ HOX_Anterior_1_4_TSS_Beta + C(Op_Site_3tier) + C(Driver_Cat) + Grade_High + Loss1p + Age + C(Gender) + C(RNAseq_Platform)", "HOX_Anterior_1_4_TSS_Beta"),
        ("HOX14_TSS_4sub_full_AgeSex", "HOX1_4_meanlog ~ HOX_Anterior_1_4_TSS_Beta + C(Op_Site_4sub) + C(Driver_Cat) + Grade_High + Loss1p + Age + C(Gender) + C(RNAseq_Platform)", "HOX_Anterior_1_4_TSS_Beta"),
        ("HOX14_TSS200_3tier_full_AgeSex", "HOX1_4_meanlog ~ HOX_Anterior_1_4_TSS200_Beta + C(Op_Site_3tier) + C(Driver_Cat) + Grade_High + Loss1p + Age + C(Gender) + C(RNAseq_Platform)", "HOX_Anterior_1_4_TSS200_Beta"),
        ("HOX14_TSS200_4sub_full_AgeSex", "HOX1_4_meanlog ~ HOX_Anterior_1_4_TSS200_Beta + C(Op_Site_4sub) + C(Driver_Cat) + Grade_High + Loss1p + Age + C(Gender) + C(RNAseq_Platform)", "HOX_Anterior_1_4_TSS200_Beta"),
    ]
    coup_rows = []
    for name, form, term in coup_specs:
        m = smf.ols(form, data=df104).fit(cov_type="HC3", use_t=True)
        ci = m.conf_int().loc[term]
        coup_rows.append({
            "Model": name, "Term": term, "n": int(m.nobs), "df_resid": int(m.df_resid),
            "Beta": float(m.params[term]), "SE_HC3": float(m.bse[term]), "t_stat": float(m.tvalues[term]),
            "P_HC3_t": float(m.pvalues[term]), "CI95_low": float(ci[0]), "CI95_high": float(ci[1]),
        })
    pd.DataFrame(coup_rows).to_csv(OUT / "Baylor104_Coupling_HC3t_v3.csv", index=False)
    master["coupling_HC3t"] = coup_rows

    # --------------------------------------------------------------------------
    # 1C. BAYLOR COX RFS: BOTH GEO & BOX, UNIFIED STR_known + SAME-EXPOSURE (B03, B04, B17)
    # --------------------------------------------------------------------------
    # Standardize continuous exposures within each analytic cohort (AllCranial vs Anterior)
    cox_all_rows = []
    for rfs_src, t_col, e_col in [("GEO_clinical", "GEO_FU_months", "GEO_Event"),
                                   ("Box_2021_12_02", "Box_RFS_months30", "Box_Event")]:
        for cohort_name, sub_df in [("AllCranial", df104), ("Anterior", df104[df104["Op_Site_3tier"] == "Anterior"])]:
            sub_fu = sub_df[sub_df[t_col] > 0].copy()
            # Standardize continuous features within positive-FU cohort
            for feat in ["RNA_ALX3", "ALX3_All_Beta", "HOX_Anterior_1_4_Z", "HOX_Caudal_9_13_Z",
                         "Vinsland_Topic17_OuterDura_Z", "Vinsland_Topic20_ArachnoidBarrier_Z",
                         "Vinsland_Topic30_InnerDura_Z", "CellCycle10_Z"]:
                mu = sub_fu[feat].mean()
                sd = sub_fu[feat].std(ddof=0)
                sub_fu[feat + "_sd"] = (sub_fu[feat] - mu) / sd

            feats_list = [
                ("Eroded_bin", "Eroded_bin", False),
                ("RNA_ALX3", "RNA_ALX3_sd", True),
                ("ALX3_All_Beta", "ALX3_All_Beta_sd", True),
                ("HOX_Anterior_1_4_Z", "HOX_Anterior_1_4_Z_sd", True),
                ("HOX_Caudal_9_13_Z", "HOX_Caudal_9_13_Z_sd", True),
                ("Vinsland_Topic17_OuterDura_Z", "Vinsland_Topic17_OuterDura_Z_sd", True),
                ("Vinsland_Topic20_ArachnoidBarrier_Z", "Vinsland_Topic20_ArachnoidBarrier_Z_sd", True),
                ("Vinsland_Topic30_InnerDura_Z", "Vinsland_Topic30_InnerDura_Z_sd", True),
                ("CellCycle10_Z", "CellCycle10_Z_sd", True),
            ]
            for flbl, fcol, is_cont in feats_list:
                # Univariate (all positive FU)
                u_all = fit_cox_phreg(sub_fu, t_col, e_col, [fcol])
                # Univariate (known-STR complete-case)
                u_k = fit_cox_phreg(sub_fu[sub_fu["STR_known"].notna()], t_col, e_col, [fcol])
                # Adjusted (STR_known complete-case: primary unified rule!)
                a_k = fit_cox_phreg(sub_fu, t_col, e_col, [fcol, "Grade_High", "Loss1p", "STR_known"])
                # Adjusted sensitivities (STR_published and STR_simpson_fill0)
                a_pub = fit_cox_phreg(sub_fu, t_col, e_col, [fcol, "Grade_High", "Loss1p", "STR_published"])
                a_simp = fit_cox_phreg(sub_fu, t_col, e_col, [fcol, "Grade_High", "Loss1p", "STR_simpson_fill0"])
                cox_all_rows.append({
                    "RFS_Source": rfs_src, "Cohort": cohort_name, "Feature": flbl, "Continuous_perSD": is_cont,
                    "Uni_n": u_all["n"], "Uni_events": u_all["events"],
                    "Uni_HR": u_all["HR"], "Uni_CI_lo": u_all["CI95_low"], "Uni_CI_hi": u_all["CI95_high"], "Uni_P": u_all["p"],
                    "UniKnown_n": u_k["n"], "UniKnown_HR": u_k["HR"], "UniKnown_CI_lo": u_k["CI95_low"], "UniKnown_CI_hi": u_k["CI95_high"], "UniKnown_P": u_k["p"],
                    "AdjKnown_n": a_k["n"], "AdjKnown_events": a_k["events"],
                    "AdjKnown_HR": a_k["HR"], "AdjKnown_CI_lo": a_k["CI95_low"], "AdjKnown_CI_hi": a_k["CI95_high"], "AdjKnown_P": a_k["p"],
                    "AdjPub_HR": a_pub["HR"], "AdjPub_CI_lo": a_pub["CI95_low"], "AdjPub_CI_hi": a_pub["CI95_high"], "AdjPub_P": a_pub["p"],
                    "AdjSimp0_HR": a_simp["HR"], "AdjSimp0_CI_lo": a_simp["CI95_low"], "AdjSimp0_CI_hi": a_simp["CI95_high"], "AdjSimp0_P": a_simp["p"],
                })
    cox_v3 = pd.DataFrame(cox_all_rows)
    # Add BH7 across the 7 continuous AllCranial features (matching original family)
    for rfs_src in ["GEO_clinical", "Box_2021_12_02"]:
        m7 = (cox_v3["RFS_Source"] == rfs_src) & (cox_v3["Cohort"] == "AllCranial") & (~cox_v3["Feature"].isin(["Eroded_bin", "CellCycle10_Z"]))
        cox_v3.loc[m7, "Uni_BH7_q"] = bh_adjust(cox_v3.loc[m7, "Uni_P"].values)
        cox_v3.loc[m7, "AdjKnown_BH7_q"] = bh_adjust(cox_v3.loc[m7, "AdjKnown_P"].values)
    cox_v3.to_csv(OUT / "Baylor_Cox_Unified_GEO_and_Box_v3.csv", index=False)

    # Also check recurrence counts by MenG in Box vs GEO
    meng_rec = {}
    for rfs_src, t_col, e_col in [("GEO", "GEO_FU_months", "GEO_Event"), ("Box", "Box_RFS_months30", "Box_Event")]:
        sub_fu = df104[df104[t_col] > 0]
        d = {}
        for mg in ["MenG A", "MenG B", "MenG C"]:
            s_all = df104[df104["MenG"] == mg]
            s_fu = sub_fu[sub_fu["MenG"] == mg]
            d[mg] = {"n_fu": int(len(s_fu)), "ev_fu": int(s_fu[e_col].sum()),
                     "n_all": int(len(s_all)), "ev_all": int(s_all[e_col].sum())}
        meng_rec[rfs_src] = d
    master["MenG_recurrence_GEO_vs_Box"] = meng_rec

    # --------------------------------------------------------------------------
    # 1D. ANTERIOR N=58 CLINICAL ENRICHMENT WITH EXPLICIT BH7 FAMILY (B08)
    # --------------------------------------------------------------------------
    ant = pd.read_csv(R20 / "Baylor58_Anterior_Patient_Table.csv")
    ant = ant.merge(box_j[["Sample", "Box_RFS_months30", "Box_Event"]], on="Sample", how="left")
    if "MIB" not in ant.columns:
        ant = ant.merge(b110[["Sample", "MIB"]], on="Sample", how="left")
    er = ant["Eroded_Combined"] == 1
    ret = ~er
    ant_tests = []
    # 5 binary Fisher tests
    ant_cls = ant[ant["MenG"].isin(["MenG A", "MenG B", "MenG C"])]
    for name, a1, n1, a0, n0 in [
        ("MenG_C", int((ant_cls["Eroded_Combined"].eq(1) & ant_cls["MenG"].eq("MenG C")).sum()), int(ant_cls["Eroded_Combined"].eq(1).sum()),
         int((ant_cls["Eroded_Combined"].eq(0) & ant_cls["MenG"].eq("MenG C")).sum()), int(ant_cls["Eroded_Combined"].eq(0).sum())),
        ("Loss1p", int(ant.loc[er, "Loss1p"].sum()), int(er.sum()), int(ant.loc[ret, "Loss1p"].sum()), int(ret.sum())),
        ("NF2_22q", int(ant.loc[er, "NF2_22q"].sum()), int(er.sum()), int(ant.loc[ret, "NF2_22q"].sum()), int(ret.sum())),
        ("WHO_Grade_II", int(ant.loc[er, "Grade_High"].sum()), int(er.sum()), int(ant.loc[ret, "Grade_High"].sum()), int(ret.sum())),
        ("Recurrence_FU56", int(ant.loc[er & (ant["MonthsFU"] > 0), "Event_Rec"].sum()), int((er & (ant["MonthsFU"] > 0)).sum()),
         int(ant.loc[ret & (ant["MonthsFU"] > 0), "Event_Rec"].sum()), int((ret & (ant["MonthsFU"] > 0)).sum())),
    ]:
        or_val, p_val = stats.fisher_exact([[a1, n1 - a1], [a0, n0 - a0]])
        ant_tests.append({
            "Feature": name, "Test": "Fisher_2sided", "Eroded_stat": f"{a1}/{n1} ({100*a1/n1:.1f}%)",
            "Retained_stat": f"{a0}/{n0} ({100*a0/n0:.1f}%)", "Effect": float(or_val), "P": float(p_val)
        })
    # 2 continuous MW tests
    for name, col in [("CellCycle_Z", "CellCycle_Z"), ("MIB1", "MIB")]:
        v1 = pd.to_numeric(ant.loc[er, col], errors="coerce").dropna()
        v0 = pd.to_numeric(ant.loc[ret, col], errors="coerce").dropna()
        p_mw = float(stats.mannwhitneyu(v1, v0, alternative="two-sided").pvalue)
        ant_tests.append({
            "Feature": name, "Test": "MannWhitney_2sided",
            "Eroded_stat": f"med {v1.median():.3f} (n={len(v1)})",
            "Retained_stat": f"med {v0.median():.3f} (n={len(v0)})",
            "Effect": float(v1.median() - v0.median()), "P": p_mw,
        })
    ant_bh_df = pd.DataFrame(ant_tests)
    ant_bh_df["BH7_q"] = bh_adjust(ant_bh_df["P"].values)
    ant_bh_df.to_csv(OUT / "Baylor58_Anterior_Erosion_BH7_v3.csv", index=False)
    master["anterior58_BH7"] = ant_bh_df.to_dict("records")

    # Also verify Box recurrence in Anterior58 (identical 6/17 vs 3/39!)
    box_rec_er = int(ant.loc[er & (ant["Box_RFS_months30"] > 0), "Box_Event"].sum())
    box_rec_ret = int(ant.loc[ret & (ant["Box_RFS_months30"] > 0), "Box_Event"].sum())
    master["anterior58_Box_recurrence_counts"] = {
        "eroded": f"{box_rec_er}/{int((er & (ant['Box_RFS_months30']>0)).sum())}",
        "retained": f"{box_rec_ret}/{int((ret & (ant['Box_RFS_months30']>0)).sum())}",
    }

    # --------------------------------------------------------------------------
    # 2. YALE DNA HYPERMETHYLATED 7/37 EXACT BREAKDOWN (CE11)
    # --------------------------------------------------------------------------
    yd = pd.read_csv(EXT / "GSE91375_corrected_sample_scores.csv")
    yd_fb = yd[yd["region"] == "forebrain"].copy()
    yd_fb["Grade_num"] = pd.to_numeric(yd_fb["WHO.Grade"], errors="coerce")
    yd_hy = yd_fb[yd_fb["ALX3_All__source_processed"] > 0.45].copy()
    master["yale_DNA_hyper7"] = {
        "n_forebrain": int(len(yd_fb)),
        "n_hyper_processed": int(len(yd_hy)),
        "n_hyper_static": int((yd_fb["ALX3_All__source_plus_static"] > 0.45).sum()),
        "n_ST_post": int((yd_hy["Location"] == "ST_post").sum()),
        "n_WHO2": int((yd_hy["Grade_num"] >= 2).sum()),
        "n_both_ST_post_and_WHO2": int(((yd_hy["Location"] == "ST_post") & (yd_hy["Grade_num"] >= 2)).sum()),
        "n_strict_anterior_WHO2": int(((yd_hy["Location"] != "ST_post") & (yd_hy["Grade_num"] >= 2)).sum()),
        "n_union_ST_post_or_WHO2": int(((yd_hy["Location"] == "ST_post") | (yd_hy["Grade_num"] >= 2)).sum()),
        "cases": yd_hy[["Sample.ID" if "Sample.ID" in yd_hy.columns else "Sample ID", "Location", "WHO.Grade", "Mutation", "ALX3_All__source_processed"]].to_dict("records"),
    }

    # --------------------------------------------------------------------------
    # 3. SPINAL UNIFIED TABLES (SP01-SP14)
    # --------------------------------------------------------------------------
    # Copy & consolidate exact audited spinal tables into v3 results
    sp_cl = pd.read_csv(AUDIT / "spinal/independent_cluster_and_island_context_models.csv")
    sp_al = pd.read_csv(AUDIT / "spinal/gene_aligned_vs_whole_string_nonTSS_models.csv")
    sp_ff = pd.read_csv(AUDIT / "spinal/independent_functional_forms.csv")
    sp_ext = pd.read_csv(AUDIT / "spinal/independent_extended_models_and_diagnostics.csv")
    sp_pic = pd.read_csv(AUDIT / "spinal/paired_internal_control_gradient_differences.csv")
    sp_g1 = pd.read_csv(AUDIT / "spinal/GRADE_I_spinal_HC3_audit_sensitivity.csv")

    # Build unified gene-aligned Fig 1b cluster table (with BH10 across the 10 plotted items)
    aligned_rows = []
    # 9 nonTSS gene-aligned + ALX3 All
    sp_al_idx = sp_al[sp_al["nonTSS_definition"] == "gene_aligned"].set_index("family")
    sp_cl_idx = sp_cl.set_index(["family", "context"])
    plot_items = [
        ("HOXA9", "nonTSS", "HOXA9 (HOX9–13)"),
        ("HOXC5_9", "nonTSS", "HOXC5–9 (49 CpGs)"),
        ("HOXC9", "nonTSS", "HOXC9 (HOX9–13)"),
        ("HOXA5_9", "nonTSS", "HOXA5–9 (21 CpGs)"),
        ("HOX5_8_ABC", "nonTSS", "HOX5–8 A/B/C (93 CpGs)"),
        ("HOXB6_8", "nonTSS", "HOXB6–8 (22 CpGs)"),
        ("ALX3", "All", "ALX3 (cranial ctrl, 20)"),
        ("HOX9_13", "nonTSS", "HOX9–13 pooled* (105)"),
        ("HOXD1_10", "nonTSS", "HOXD1–10 (31 CpGs)"),
        ("HOXD8", "nonTSS", "HOXD8 (1 non-TSS CpG)"),
    ]
    for fam, ctx, lbl in plot_items:
        if (fam, ctx) in sp_cl_idx.index:
            r = sp_cl_idx.loc[(fam, ctx)]
            aligned_rows.append({
                "key": fam, "context": ctx, "label": lbl, "n_probes": int(r["n_probes"]),
                "beta": float(r["beta"]), "se_HC3": float(r["se_HC3"]),
                "ci_low": float(r["ci_low"]), "ci_high": float(r["ci_high"]),
                "p_t": float(r["p_t"]), "rho": float(r["rho"]),
            })
        else:
            r = sp_al_idx.loc[fam]
            aligned_rows.append({
                "key": fam, "context": ctx, "label": lbl, "n_probes": int(r["n_probes"]),
                "beta": float(r["beta"]), "se_HC3": float(r["se_HC3"]),
                "ci_low": float(r["ci_low"]), "ci_high": float(r["ci_high"]),
                "p_t": float(r["p_t"]), "rho": float(r["rho"]),
            })
    sp_fig1b = pd.DataFrame(aligned_rows)
    sp_fig1b["BH10_q"] = bh_adjust(sp_fig1b["p_t"].values)
    sp_fig1b.to_csv(OUT / "Spinal42_Unified_GeneAligned_Fig1b_v3.csv", index=False)

    # SuppFig 3c unified raw-Noob gene-aligned spinal controls
    hox58_r = sp_al_idx.loc["HOX5_8"]
    hox58abc_r = sp_al_idx.loc["HOX5_8_ABC"]
    alx3_r = sp_cl_idx.loc[("ALX3", "All")]
    hox14_r = sp_al_idx.loc["HOX1_4"]
    hox913_r = sp_al_idx.loc["HOX9_13"]
    hoxd_r = sp_al_idx.loc["HOXD1_10"]
    s3c_rows = [
        ("HOX5–8 non-TSS (94)", hox58_r),
        ("HOX5–8 A/B/C (93)", hox58abc_r),
        ("ALX3 locus (20)", alx3_r),
        ("HOX1–4 raw non-TSS (71)", hox14_r),
        ("HOX9–13 non-TSS (105)", hox913_r),
        ("HOXD1–10 non-TSS (31)", hoxd_r),
    ]
    s3c_df = pd.DataFrame([{
        "label": lbl, "n_probes": int(r["n_probes"]),
        "beta": float(r["beta"]), "se_HC3": float(r["se_HC3"]),
        "ci_low": float(r["ci_low"]), "ci_high": float(r["ci_high"]),
        "p_t": float(r["p_t"]),
    } for lbl, r in s3c_rows])
    s3c_df.to_csv(OUT / "Spinal42_RawNoob_Controls_SuppFig3c_v3.csv", index=False)

    # Also compute HOX5_8_ABC10 island/shore/shelf/opensea with exact t36 CIs for SuppFig 1d
    isl_old = pd.read_csv(R19 / "spinal_deep/Spinal_HOX_Island_Shore_Shelf_Slopes.csv")
    t36 = float(stats.t.ppf(0.975, 36))
    isl_old["CI95_t36_half"] = t36 * isl_old["SE_HC3"]
    isl_old["CI95_t36_low"] = isl_old["Adj_Slope_Beta"] - isl_old["CI95_t36_half"]
    isl_old["CI95_t36_high"] = isl_old["Adj_Slope_Beta"] + isl_old["CI95_t36_half"]
    isl_old.to_csv(OUT / "Spinal42_Island_Context_t36_v3.csv", index=False)

    # Verify Fig 1a unadjusted R2
    sp42 = pd.read_csv(R19 / "spinal_deep/Spinal42_merged_analysis_table.csv")
    m_lin_u = smf.ols("HOX5_8_nonTSS ~ vertebra", data=sp42).fit()
    m_bs3_u = smf.ols("HOX5_8_nonTSS ~ bs(vertebra, df=3)", data=sp42).fit()
    master["spinal_fig1a_unadj"] = {
        "linear_adjR2": float(m_lin_u.rsquared_adj),
        "bs3_adjR2": float(m_bs3_u.rsquared_adj),
    }

    # --------------------------------------------------------------------------
    # 4. MAAS GSE313693 INDEX-ONLY & LONGITUDINAL SENSITIVITY (CE03)
    # --------------------------------------------------------------------------
    maas_idx = pd.read_csv(AUDIT / "cell_external/Maas_index_only_vs_pooled_ALX3_diagnostic.csv")
    maas_idx["log2_cpm1_index"] = np.log2(maas_idx["cpm_index"] + 1.0)
    maas_idx.to_csv(OUT / "Maas21_IndexSpecimenOnly_ALX3_v3.csv", index=False)
    maas_summary = {}
    for mc, grp in maas_idx.groupby("index_MC"):
        maas_summary[mc] = {
            "n": int(len(grp)),
            "median_cpm": float(grp["cpm_index"].median()),
            "mean_cpm": float(grp["cpm_index"].mean()),
            "min_cpm": float(grp["cpm_index"].min()),
            "max_cpm": float(grp["cpm_index"].max()),
            "n_gt5": int((grp["cpm_index"] > 5.0).sum()),
            "n_lt1": int((grp["cpm_index"] < 1.0).sum()),
        }
    master["maas21_index_only"] = maas_summary

    # Print concise audit summary of ALL key v3 updates
    (OUT / "v3_audited_master_stats.json").write_text(json.dumps(master, indent=2, ensure_ascii=False), encoding="utf-8")

    print("=== KEY V3 RECOMPUTED STATISTICS ===")
    print("\n1. Clival HOX1-4 (HC3 use_t=True):")
    print(cliv_df[["Model", "df_resid", "Clival_vs_Ant_Beta", "CI95_low", "CI95_high", "P_HC3_t"]].to_string(index=False))
    print("   Endothelial term in Plus_Endothelial_Score: beta=%.4f, P_t=%.3e" % (cliv_rows[1]["Endo_Beta"], cliv_rows[1]["Endo_P_HC3_t"]))
    print("   Other_Posterior vs Anterior in Base: beta=%.4f, P_t=%.4f" % (cliv_rows[0]["OtherPost_Beta"], cliv_rows[0]["OtherPost_P_HC3_t"]))

    print("\n2. Baylor n=104 Adjusted Methylation-RNA Coupling (HC3 use_t=True):")
    print(pd.DataFrame(coup_rows)[["Model", "df_resid", "Beta", "CI95_low", "CI95_high", "P_HC3_t"]].to_string(index=False))

    print("\n3. Baylor Cox RFS (GEO vs Box, Unified STR_known):")
    sel = cox_v3[cox_v3["Feature"].isin(["Eroded_bin", "RNA_ALX3", "ALX3_All_Beta", "HOX_Anterior_1_4_Z", "HOX_Caudal_9_13_Z", "Vinsland_Topic17_OuterDura_Z", "Vinsland_Topic30_InnerDura_Z", "CellCycle10_Z"])]
    print(sel[["RFS_Source", "Cohort", "Feature", "Uni_n", "Uni_events", "Uni_HR", "Uni_P", "AdjKnown_n", "AdjKnown_HR", "AdjKnown_CI_lo", "AdjKnown_CI_hi", "AdjKnown_P"]].to_string(index=False))

    print("\n4. Baylor Anterior n=58 Clinical Enrichment (BH7):")
    print(ant_bh_df.to_string(index=False))

    print("\n5. Yale DNA Hypermethylated >0.45 breakdown:")
    print(json.dumps(master["yale_DNA_hyper7"], indent=2))

    print("\n6. Spinal Fig 1b Unified Gene-Aligned:")
    print(sp_fig1b[["key", "n_probes", "beta", "ci_low", "ci_high", "p_t", "BH10_q"]].to_string(index=False))

    print("\n7. Spinal SuppFig 3c Raw-Noob Controls:")
    print(s3c_df.to_string(index=False))

    print("\n8. MenG Recurrence GEO vs Box:")
    print(json.dumps(meng_rec, indent=2))


if __name__ == "__main__":
    main()
