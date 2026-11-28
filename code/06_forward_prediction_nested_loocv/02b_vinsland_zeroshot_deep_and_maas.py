"""
Revision 2026-11-21 — Analysis 2B:
Deep follow-up on Vinsland Zero-Shot Cranial Classifier:
1. Diagnose fetal-to-tumor intercept shift (Vinsland vs Baylor vs Yale score distributions)
   and test strictly zero-shot scale/shift-invariant rules:
   - Vinsland-only thresholded DE gene set (|log2FC| >= 2 & |mod_t| >= 3.5 inside Vinsland — zero K tuning!)
   - Symmetric zero-threshold (S > 0: Forebrain rank > Hindbrain rank) vs Vinsland midpoint
   - Single-sample Nearest Centroid (Pearson & Cosine correlation to Vinsland Forebrain vs Hindbrain centroids)
   - Unsupervised 2-component GMM / cohort-centered sensitivity (zero tumor labels, shown clearly as cohort-level)
2. Diagnose UCSF (n=185) WHO Grade 3 Posterior-call inflation (1p loss / forebrain dedifferentiation vs genuine HOX1-4!)
3. Run exact frozen Vinsland zero-shot classifier on Maas Visium (GSE313694, 42 sections / 37 unique tumors)
   and check Maas snRNA-seq (GSE313693, 21 patients) & Aggarwal Visium (GSE299374, N21-202 vs NP21-104)!
"""
from __future__ import annotations

import sys
import warnings
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse, stats
from sklearn.metrics import roc_auc_score

warnings.filterwarnings("ignore")
sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
DATA = ROOT / "data"
D19 = DATA / "revision_20261119"
ENH = ROOT / "results/enhancement_20261118"
BLK = ROOT / "results/reaudit_20261118/bulk_logic"
R19 = ROOT / "results/revision_20261119"
R20 = ROOT / "results/revision_20261120"
OUT = ROOT / "results/revision_20261121"

# Import helpers from script 02
sys.path.insert(0, str(ROOT / "scripts/revision_20261121"))
from importlib import import_module
m02 = import_module("02_vinsland_zeroshot_cranial_classifier")


def load_maas_visium_pseudobulk() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compute exact full-transcriptome section-pooled CPM across all 42 Maas Visium .h5 files -> 37 unique tumors."""
    cache_p = OUT / "_cache_maas_visium37_full_logcpm.pkl"
    v44 = pd.read_csv(ENH / "spatial_visium/Visium_44_sections_summary.csv")
    v42 = v44[v44["cohort"] == "GSE313694"].copy().reset_index(drop=True)
    if cache_p.exists():
        tum_log, tum_meta = pd.read_pickle(cache_p)
        print(f"Loaded cached Maas Visium 37 full log2(CPM+1): {tum_log.shape}")
        return tum_log, tum_meta

    vis_dir = DATA / "enhancement_20261118/spatial_visium/GSE313694"
    h5_files = {p.name.split("_")[0]: p for p in vis_dir.glob("*_raw_feature_bc_matrix.h5")}
    print(f"Reading {len(v42)} Maas Visium .h5 files (found {len(h5_files)} h5)...", flush=True)

    sec_counts = {}
    gene_names_ref = None
    for row in v42.itertuples():
        gsm = row.gsm
        fp = h5_files.get(gsm)
        if fp is None:
            continue
        with h5py.File(fp, "r") as f:
            grp = f["matrix"]
            data = grp["data"][:]
            indices = grp["indices"][:]
            indptr = grp["indptr"][:]
            shape = tuple(grp["shape"][:])
            gnames = [x.decode("utf-8", errors="ignore") if isinstance(x, (bytes, np.bytes_)) else str(x) for x in grp["features"]["name"][:]]
            X = sparse.csc_matrix((data, indices, indptr), shape=shape)
            # Filter tissue spots (UMI >= 100 to exclude empty background spots in raw_feature_bc_matrix)
            spot_umi = np.asarray(X.sum(axis=0)).ravel()
            keep_s = spot_umi >= 100
            gsum = np.asarray(X[:, keep_s].sum(axis=1)).ravel()
            if gene_names_ref is None:
                gene_names_ref = gnames
            s = pd.Series(gsum, index=gnames)
            if s.index.duplicated().any():
                s = s.groupby(level=0).sum()
            sec_counts[gsm] = s

    cdf = pd.DataFrame(sec_counts).fillna(0.0)
    # Pool counts across slides belonging to the same unique_tumor
    gsm_to_tum = dict(zip(v42["gsm"], v42["unique_tumor"]))
    cdf.columns = [gsm_to_tum[g] for g in cdf.columns]
    tum_counts = cdf.T.groupby(level=0).sum().T
    tum_cpm = tum_counts.div(tum_counts.sum(axis=0), axis=1) * 1e6
    tum_log = np.log2(tum_cpm + 1.0)

    tum_meta = v42.groupby("unique_tumor", as_index=False).agg(
        MC_bulk=("MC_bulk", "first"),
        WHO_grade=("WHO_grade", "first"),
        Visium_method=("Visium_method", "first"),
        matched_snRNA_alias=("matched_snRNA_alias", "first"),
        n_sections=("gsm", "count"),
        ALX3_cpm_ref=("ALX3_section_cpm", "mean"),
        HOX1_4_cpm_ref=("SET_HOX1_4_section_cpm", "mean"),
    )
    tum_log = tum_log[tum_meta["unique_tumor"].tolist()]
    pd.to_pickle((tum_log, tum_meta), cache_p)
    print(f"Computed and cached Maas Visium 37 full log2(CPM+1): {tum_log.shape}", flush=True)
    return tum_log, tum_meta


def main():
    rng = np.random.default_rng(20261121)

    V_df, v_meta = m02.load_vinsland()
    B_df, b_meta = m02.load_baylor()
    Y_med, Y_maxp, y_meta = m02.load_yale_full_expression()
    U_df, u_meta, u_scol = m02.load_ucsf()
    M_df, m_meta = load_maas_visium_pseudobulk()

    shared_genes = sorted(set(V_df.index) & set(B_df.index) & set(Y_med.index))
    V_log = V_df.loc[shared_genes].to_numpy(dtype=float)
    B_log = B_df.loc[shared_genes].to_numpy(dtype=float)
    Y_log = Y_med.loc[shared_genes].to_numpy(dtype=float)

    V_rank = m02.to_within_sample_percentile_ranks(V_log)
    B_rank = m02.to_within_sample_percentile_ranks(B_log)
    Y_rank = m02.to_within_sample_percentile_ranks(Y_log)

    idx_f = np.where(v_meta["CellType"].str.contains("forebrain|anterior", case=False, regex=True))[0]
    idx_h = np.where(v_meta["CellType"].str.contains("hindbrain", case=False, regex=True))[0]

    # Compute Vinsland V2 DE stats
    Xf, Xh = V_log[:, idx_f], V_log[:, idx_h]
    mean_f, mean_h = Xf.mean(axis=1), Xh.mean(axis=1)
    diff = mean_f - mean_h
    var_p = ((Xf.shape[1]-1)*Xf.var(axis=1, ddof=1) + (Xh.shape[1]-1)*Xh.var(axis=1, ddof=1)) / (Xf.shape[1]+Xh.shape[1]-2)
    mod_t = diff / np.sqrt(var_p + 0.1)
    expr_ok = np.maximum(mean_f, mean_h) >= 1.0
    ok_idx = np.where(expr_ok)[0]
    ord_f = ok_idx[np.argsort(-mod_t[ok_idx])]
    ord_h = ok_idx[np.argsort(mod_t[ok_idx])]

    b_ap_mask = b_meta["Op_Site_3tier"].isin(["Anterior", "Posterior"]).to_numpy()
    b_y_ap = (b_meta.loc[b_ap_mask, "Op_Site_3tier"] == "Anterior").astype(int).to_numpy()
    b_nf222_mask = b_ap_mask & (b_meta["Driver_Cat"] == "NF2_22q").to_numpy()
    b_y_nf222 = (b_meta.loc[b_nf222_mask, "Op_Site_3tier"] == "Anterior").astype(int).to_numpy()
    b_nf2m_mask = b_ap_mask & (b_meta["Has_NF2_Mut"].fillna(0).astype(int) == 1).to_numpy()
    b_y_nf2m = (b_meta.loc[b_nf2m_mask, "Op_Site_3tier"] == "Anterior").astype(int).to_numpy()

    y_strict_mask = y_meta["region"].isin(["forebrain", "posterior_fossa"]).to_numpy()
    y_y_strict = (y_meta.loc[y_strict_mask, "region"] == "forebrain").astype(int).to_numpy()
    y_dual_mask = y_strict_mask & y_meta["dual_identifier_agreement"].astype(str).str.lower().isin(["true", "1"]).to_numpy()
    y_y_dual = (y_meta.loc[y_dual_mask, "region"] == "forebrain").astype(int).to_numpy()

    # ==========================================================================
    # 1. DIAGNOSE INTERCEPT SHIFT & TEST SINGLE-SAMPLE NEAREST-CENTROID / CORRELATION / SYMMETRIC RULES
    # ==========================================================================
    print("\n================ 1. ZERO-SHOT FORMULATION COMPARISON (V2: 9 Forebrain vs 4 Hindbrain) ================")
    V_sub_rank = np.hstack([V_rank[:, idx_f], V_rank[:, idx_h]])
    V_sub_log = np.hstack([V_log[:, idx_f], V_log[:, idx_h]])

    # Also define purely Vinsland-criterion DE set: |log2FC| >= 2.0 & |mod_t| >= 3.0 (no arbitrary K!)
    v_crit_f = ok_idx[(diff[ok_idx] >= 2.0) & (mod_t[ok_idx] >= 3.0)]
    v_crit_h = ok_idx[(diff[ok_idx] <= -2.0) & (mod_t[ok_idx] <= -3.0)]
    print(f"Vinsland-only statistical cutoff (|log2FC|>=2, |mod_t|>=3): {len(v_crit_f)} Forebrain-UP, {len(v_crit_h)} Hindbrain-UP genes")
    print("  Forebrain-UP:", [shared_genes[i] for i in v_crit_f[np.argsort(-mod_t[v_crit_f])]])
    print("  Hindbrain-UP:", [shared_genes[i] for i in v_crit_h[np.argsort(mod_t[v_crit_h])]])

    rows = []
    # Test:
    # (a) Vinsland Statistical Cutoff (|log2FC|>=2, |mod_t|>=3) — RankDiff (tau_mid & tau=0) & Nearest-Centroid Pearson/Spearman
    # (b) Top-K (K = 10, 15, 20, 30, 50) — RankDiff (tau_mid & tau=0) & Nearest-Centroid Pearson on Ranks & Nearest-Centroid Pearson on Log2!
    gene_sets = [
        ("VinsStat_FC2_t3", v_crit_f, v_crit_h),
        ("Top10x2", ord_f[:10], ord_h[:10]),
        ("Top15x2", ord_f[:15], ord_h[:15]),
        ("Top20x2", ord_f[:20], ord_h[:20]),
        ("Top30x2", ord_f[:30], ord_h[:30]),
        ("Top50x2", ord_f[:50], ord_h[:50]),
    ]

    for gname, gf, gh in gene_sets:
        gh = np.array([g for g in gh if g not in set(gf)], dtype=int)
        feat = np.concatenate([gf, gh])
        w = np.zeros(len(shared_genes))
        w[gf] = 1.0 / len(gf)
        w[gh] = -1.0 / len(gh)

        # (i) RankDiff with tau_mid (Vinsland midpoint) and tau = 0 (exact symmetry)
        sv = w @ V_sub_rank
        tau_mid = 0.5 * (float(sv[:len(idx_f)].mean()) + float(sv[len(idx_f):].mean()))
        b_rd = w @ B_rank
        y_rd = w @ Y_rank

        # Print distribution diagnostics once for key sets
        if gname in ["VinsStat_FC2_t3", "Top15x2", "Top20x2", "Top50x2"]:
            print(f"\n[Dist Diagnostic {gname}] Vinsland F={sv[:len(idx_f)].mean():.3f}, H={sv[len(idx_f):].mean():.3f}, tau_mid={tau_mid:.3f} | "
                  f"Baylor Ant={b_rd[b_ap_mask][b_y_ap==1].mean():.3f}, Post={b_rd[b_ap_mask][b_y_ap==0].mean():.3f} | "
                  f"Yale Ant={y_rd[y_strict_mask][y_y_strict==1].mean():.3f}, Post={y_rd[y_strict_mask][y_y_strict==0].mean():.3f}")

        for rule_lbl, tau_use in [("RankDiff_VinsMid", tau_mid), ("RankDiff_SymZero", 0.0)]:
            for cname, yt, sc in [
                ("Baylor_All_58v25", b_y_ap, b_rd[b_ap_mask]),
                ("Baylor_NF2_22q_30v16", b_y_nf222, b_rd[b_nf222_mask]),
                ("Baylor_NF2mut_19v8", b_y_nf2m, b_rd[b_nf2m_mask]),
                ("Yale_Strict_49v7", y_y_strict, y_rd[y_strict_mask]),
                ("Yale_DualID_47v5", y_y_dual, y_rd[y_dual_mask]),
            ]:
                met = m02.eval_binary_classifier(yt, sc, tau_use, rng, n_boot=5000)
                met.update(GeneSet=gname, Rule=rule_lbl, Cohort=cname)
                rows.append(met)

        # (ii) Single-Sample Nearest-Template-Prediction (Pearson correlation to Vinsland Forebrain centroid minus Hindbrain centroid, threshold = 0!)
        # Compute centroids strictly in Vinsland (both in rank space and log2 space!)
        for space_lbl, Vm, Bm, Ym in [("Rank", V_rank, B_rank, Y_rank), ("Log", V_log, B_log, Y_log)]:
            cF = Vm[feat][:, idx_f].mean(axis=1)
            cH = Vm[feat][:, idx_h].mean(axis=1)
            def corr_diff(M_sub):
                out = np.empty(M_sub.shape[1])
                for j in range(M_sub.shape[1]):
                    v = M_sub[:, j]
                    rF = stats.pearsonr(v, cF)[0]
                    rH = stats.pearsonr(v, cH)[0]
                    out[j] = rF - rH
                return out
            b_cd = corr_diff(Bm[feat])
            y_cd = corr_diff(Ym[feat])
            # Strictly symmetric decision rule: corr(sample, Forebrain) > corr(sample, Hindbrain) => diff > 0!
            for cname, yt, sc in [
                ("Baylor_All_58v25", b_y_ap, b_cd[b_ap_mask]),
                ("Baylor_NF2_22q_30v16", b_y_nf222, b_cd[b_nf222_mask]),
                ("Baylor_NF2mut_19v8", b_y_nf2m, b_cd[b_nf2m_mask]),
                ("Yale_Strict_49v7", y_y_strict, y_cd[y_strict_mask]),
                ("Yale_DualID_47v5", y_y_dual, y_cd[y_dual_mask]),
            ]:
                met = m02.eval_binary_classifier(yt, sc, 0.0, rng, n_boot=5000)
                met.update(GeneSet=gname, Rule=f"NearestCentroid_Pearson_{space_lbl}", Cohort=cname)
                rows.append(met)

        # (iii) Also check Single-Sample Binary Template Correlation (NTP: +1 for Forebrain-UP, -1 for Hindbrain-UP -> Spearman/Pearson with sample's raw expression, threshold = 0!)
        # Notice: Pearson(x_i, [+1..-1]) is mathematically proportional to mean(z_i[gf]) - mean(z_i[gh])!
        tmpl = np.concatenate([np.ones(len(gf)), -np.ones(len(gh))])
        for space_lbl, Bm, Ym in [("Rank", B_rank, Y_rank), ("Log", B_log, Y_log)]:
            def ntp_score(M_sub):
                return np.array([stats.pearsonr(M_sub[:, j], tmpl)[0] for j in range(M_sub.shape[1])])
            b_nt = ntp_score(Bm[feat])
            y_nt = ntp_score(Ym[feat])
            for cname, yt, sc in [
                ("Baylor_All_58v25", b_y_ap, b_nt[b_ap_mask]),
                ("Baylor_NF2mut_19v8", b_y_nf2m, b_nt[b_nf2m_mask]),
                ("Yale_Strict_49v7", y_y_strict, y_nt[y_strict_mask]),
            ]:
                met = m02.eval_binary_classifier(yt, sc, 0.0, rng, n_boot=5000)
                met.update(GeneSet=gname, Rule=f"NTP_BinaryTemplate_{space_lbl}", Cohort=cname)
                rows.append(met)

    df_cmp = pd.DataFrame(rows)
    df_cmp.to_csv(OUT / "Vinsland_ZeroShot_AllFormulations_Comparison.csv", index=False)

    print("\n=== SUMMARY: Baylor_All_58v25 & Yale_Strict_49v7 across Zero-Shot Rules ===")
    sub_c = df_cmp[df_cmp["Cohort"].isin(["Baylor_All_58v25", "Yale_Strict_49v7"]) & df_cmp["Rule"].isin(["RankDiff_VinsMid", "RankDiff_SymZero", "NearestCentroid_Pearson_Rank", "NearestCentroid_Pearson_Log"])]
    print(sub_c[["GeneSet", "Rule", "Cohort", "Accuracy", "Acc_CP95_lo", "Acc_CP95_hi", "Balanced_Acc", "BalAcc_Boot95_lo", "BalAcc_Boot95_hi", "Sensitivity_Ant", "Specificity_Post", "Spec_CP95_lo", "Spec_CP95_hi", "AUROC", "AUROC_Boot95_lo", "AUROC_Boot95_hi", "Fisher_P"]].round(3).to_string(index=False))

    print("\n=== SUMMARY: Baylor_NF2mut_19v8 & Baylor_NF2_22q_30v16 & Yale_DualID_47v5 (VinsStat_FC2_t3 & Top20x2) ===")
    sub_s = df_cmp[df_cmp["GeneSet"].isin(["VinsStat_FC2_t3", "Top20x2", "Top15x2"]) & df_cmp["Rule"].isin(["RankDiff_VinsMid", "NearestCentroid_Pearson_Rank", "NearestCentroid_Pearson_Log"])]
    print(sub_s[["GeneSet", "Rule", "Cohort", "Accuracy", "Acc_CP95_lo", "Acc_CP95_hi", "Balanced_Acc", "Sensitivity_Ant", "Specificity_Post", "Spec_CP95_lo", "Spec_CP95_hi", "AUROC", "Fisher_P"]].round(3).to_string(index=False))

    # ==========================================================================
    # 2. DIAGNOSE UCSF (n=185) WHO GRADE 3 / 1p LOSS CONFOUNDING!
    # ==========================================================================
    print("\n================ 2. UCSF (n=185) DEEP DIAGNOSIS OF WHO GRADE 3 POSTERIOR CALLS ================")
    u_aud = pd.read_csv(OUT / "UCSF185_Vinsland_ZeroShot_Imputation_Audit.csv")
    # Also compute NearestCentroid_Pearson_Rank & VinsStat_FC2_t3 on UCSF!
    u_shared = [g for g in shared_genes if g in U_df.index]
    u_idx_sh = [shared_genes.index(g) for g in u_shared]
    U_log_s = U_df.loc[u_shared].to_numpy(dtype=float)
    U_rank_s = m02.to_within_sample_percentile_ranks(U_log_s)
    V_rank_u = m02.to_within_sample_percentile_ranks(V_log[u_idx_sh])

    # Load UCSF chr1p CNV from MOESM19 if available!
    moesm19 = pd.read_excel(DATA / "Choudhury2022_MOESM19_UCSF_clinical_CNV.xlsx")
    print("MOESM19 shape:", moesm19.shape, "cols[:15]:", list(moesm19.columns)[:15])
    # Check 1p column
    p1_cols = [c for c in moesm19.columns if "1p" in str(c).lower()]
    print("MOESM19 1p cols:", p1_cols)

    # Check VinsStat_FC2_t3 PRIMARY RankDiff_VinsMid AND NearestCentroid_Pearson_Rank on UCSF
    f_u = [u_shared.index(shared_genes[i]) for i in v_crit_f if shared_genes[i] in u_shared]
    h_u = [u_shared.index(shared_genes[i]) for i in v_crit_h if shared_genes[i] in u_shared]
    feat_u = np.array(f_u + h_u, dtype=int)
    w_vs_u = np.zeros(len(u_shared))
    w_vs_u[f_u] = 1.0 / len(f_u)
    w_vs_u[h_u] = -1.0 / len(h_u)
    sv_vs_u = w_vs_u @ np.hstack([V_rank_u[:, idx_f], V_rank_u[:, idx_h]])
    tau_vs_u = 0.5 * (float(sv_vs_u[:len(idx_f)].mean()) + float(sv_vs_u[len(idx_f):].mean()))
    u_vs_rd = w_vs_u @ U_rank_s
    u_aud["VinsStat_RD_score"] = u_vs_rd
    u_aud["VinsStat_RD_pred"] = np.where(u_vs_rd > tau_vs_u, "Anterior", "Posterior")

    cF_u = V_rank_u[feat_u][:, idx_f].mean(axis=1)
    cH_u = V_rank_u[feat_u][:, idx_h].mean(axis=1)
    u_nc = np.array([stats.pearsonr(U_rank_s[feat_u, j], cF_u)[0] - stats.pearsonr(U_rank_s[feat_u, j], cH_u)[0] for j in range(U_rank_s.shape[1])])
    u_aud["NC_VinsStat_score"] = u_nc
    u_aud["NC_VinsStat_pred"] = np.where(u_nc > 0, "Anterior", "Posterior")

    # Separate Forebrain-only rank mean vs Hindbrain-only rank mean in UCSF!
    u_aud["UCSF_Forebrain_MeanRank"] = U_rank_s[f_u].mean(axis=0)
    u_aud["UCSF_Hindbrain_MeanRank"] = U_rank_s[h_u].mean(axis=0)
    u_aud["UCSF_HOX_4gene_MeanLog"] = U_df.loc[["HOXA2", "HOXA3", "HOXB2", "HOXB3"], u_aud[u_scol].tolist()].mean(axis=0).values
    u_aud["UCSF_Forebrain_Non1p_MeanRank"] = U_rank_s[[u_shared.index(g) for g in ["ALX1", "ALX4", "SIX2", "EMX2", "TFAP2B", "MAB21L1"] if g in u_shared]].mean(axis=0)

    print("UCSF NC_VinsStat by WHO_Grade:")
    print(pd.crosstab(u_aud["WHO_Grade"], u_aud["NC_VinsStat_pred"], margins=True).to_string())
    print("\nUCSF Forebrain vs Hindbrain module means by WHO_Grade (shows whether WHO 3 loses Forebrain or gains Hindbrain!):")
    print(u_aud.groupby("WHO_Grade")[["ALX3_log2TPM1", "UCSF_Forebrain_MeanRank", "UCSF_Forebrain_Non1p_MeanRank", "UCSF_Hindbrain_MeanRank", "UCSF_HOX_4gene_MeanLog", "HOXB2_log2TPM1", "NC_VinsStat_score"]].median().round(3).to_string())
    # Check Spearman of WHO grade_num with Forebrain rank vs Hindbrain rank vs HOX 4-gene!
    gnum = u_aud["WHO_Grade"].astype(str).str.extract(r"(\d)").astype(float)[0]
    for col in ["ALX3_log2TPM1", "UCSF_Forebrain_MeanRank", "UCSF_Forebrain_Non1p_MeanRank", "UCSF_Hindbrain_MeanRank", "UCSF_HOX_4gene_MeanLog", "NC_VinsStat_score"]:
        r, p = stats.spearmanr(gnum, u_aud[col], nan_policy="omit")
        print(f"  UCSF WHO Grade vs {col}: rho={r:+.3f}, P={p:.4g}")

    # Check the 13 WHO Grade 3 tumors predicted Posterior by RankDiff_Top20!
    g3p = u_aud[(u_aud["WHO_Grade"] == "WHO 3") & (u_aud["pred_RankDiff_Top20"] == "Posterior")]
    print(f"\nUCSF WHO 3 predicted Posterior by RankDiff_Top20 (n={len(g3p)}/25):")
    print(g3p[[u_scol, "Group", "ALX3_log2TPM1", "HOXB2_log2TPM1", "UCSF_HOX_4gene_MeanLog", "UCSF_Forebrain_MeanRank", "UCSF_Hindbrain_MeanRank", "score_RankDiff_Top20", "NC_VinsStat_pred"]].round(2).to_string(index=False))

    # ==========================================================================
    # 3. EMPIRICAL TEST ON MAAS VISIUM (GSE313694, 37 UNIQUE TUMORS)
    # ==========================================================================
    print("\n================ 3. MAAS VISIUM (GSE313694, n=37 UNIQUE TUMORS) ZERO-SHOT AUDIT ================")
    m_shared = [g for g in shared_genes if g in M_df.index]
    m_idx_sh = [shared_genes.index(g) for g in m_shared]
    M_log_s = M_df.loc[m_shared].to_numpy(dtype=float)
    M_rank_s = m02.to_within_sample_percentile_ranks(M_log_s)
    V_rank_m = m02.to_within_sample_percentile_ranks(V_log[m_idx_sh])

    f_m = [m_shared.index(shared_genes[i]) for i in v_crit_f if shared_genes[i] in m_shared]
    h_m = [m_shared.index(shared_genes[i]) for i in v_crit_h if shared_genes[i] in m_shared]
    feat_m = np.array(f_m + h_m, dtype=int)
    # Primary VinsStat_FC2_t3 RankDiff_VinsMid on Maas Visium
    w_vs_m = np.zeros(len(m_shared))
    w_vs_m[f_m] = 1.0 / len(f_m)
    w_vs_m[h_m] = -1.0 / len(h_m)
    sv_vs_m = w_vs_m @ np.hstack([V_rank_m[:, idx_f], V_rank_m[:, idx_h]])
    tau_vs_m = 0.5 * (float(sv_vs_m[:len(idx_f)].mean()) + float(sv_vs_m[len(idx_f):].mean()))
    m_vs_rd = w_vs_m @ M_rank_s

    cF_m = V_rank_m[feat_m][:, idx_f].mean(axis=1)
    cH_m = V_rank_m[feat_m][:, idx_h].mean(axis=1)
    m_nc = np.array([stats.pearsonr(M_rank_s[feat_m, j], cF_m)[0] - stats.pearsonr(M_rank_s[feat_m, j], cH_m)[0] for j in range(M_rank_s.shape[1])])

    # Also RankDiff_Top20 on Maas Visium
    f20_m = [m_shared.index(shared_genes[i]) for i in ord_f[:20] if shared_genes[i] in m_shared]
    h20_m = [m_shared.index(shared_genes[i]) for i in ord_h[:20] if shared_genes[i] in m_shared]
    w20_m = np.zeros(len(m_shared))
    w20_m[f20_m] = 1.0 / len(f20_m); w20_m[h20_m] = -1.0 / len(h20_m)
    sv20_m = w20_m @ np.hstack([V_rank_m[:, idx_f], V_rank_m[:, idx_h]])
    tau20_m = 0.5 * (sv20_m[:len(idx_f)].mean() + sv20_m[len(idx_f):].mean())
    m_rd20 = w20_m @ M_rank_s

    m_out = m_meta.copy()
    m_out["VinsStat_RD_score"] = m_vs_rd
    m_out["VinsStat_RD_pred"] = np.where(m_vs_rd > tau_vs_m, "Anterior", "Posterior")
    m_out["RD20_score"] = m_rd20
    m_out["RD20_pred"] = np.where(m_rd20 > tau20_m, "Anterior", "Posterior")
    m_out["NC_VinsStat_score"] = m_nc
    m_out["NC_VinsStat_pred"] = np.where(m_nc > 0, "Anterior", "Posterior")
    m_out["Forebrain_MeanRank"] = M_rank_s[f_m].mean(axis=0)
    m_out["Hindbrain_MeanRank"] = M_rank_s[h_m].mean(axis=0)
    m_out["HOXB2_log2CPM1"] = M_df.loc["HOXB2", m_out["unique_tumor"].tolist()].values if "HOXB2" in M_df.index else np.nan
    m_out["ALX3_log2CPM1"] = M_df.loc["ALX3", m_out["unique_tumor"].tolist()].values if "ALX3" in M_df.index else np.nan
    m_out.to_csv(OUT / "Maas37_Visium_Vinsland_ZeroShot_Imputation_Audit.csv", index=False)

    print("Maas Visium (n=37) by MC_bulk (RD20_pred):")
    print(pd.crosstab(m_out["MC_bulk"].fillna("Unclassified"), m_out["RD20_pred"], margins=True).to_string())
    print("\nMaas Visium (n=37) by MC_bulk (NC_VinsStat_pred):")
    print(pd.crosstab(m_out["MC_bulk"].fillna("Unclassified"), m_out["NC_VinsStat_pred"], margins=True).to_string())
    print("\nMaas Visium (n=37) by Visium_method (FFPE vs fresh frozen) — CHECK PLATFORM ARTIFACT!:")
    print(pd.crosstab(m_out["Visium_method"], m_out["RD20_pred"], margins=True).to_string())
    print(pd.crosstab(m_out["Visium_method"], m_out["NC_VinsStat_pred"], margins=True).to_string())
    print("\nMaas Visium medians by MC_bulk:")
    print(m_out.groupby("MC_bulk")[["ALX3_cpm_ref", "HOX1_4_cpm_ref", "HOXB2_log2CPM1", "Forebrain_MeanRank", "Hindbrain_MeanRank", "RD20_score", "NC_VinsStat_score"]].median().round(3).to_string())

    # Show all tumors predicted Posterior by either RD20 or NC_VinsStat
    m_post = m_out[(m_out["RD20_pred"] == "Posterior") | (m_out["NC_VinsStat_pred"] == "Posterior")]
    print(f"\nMaas Visium tumors predicted Posterior by RD20 or NC_VinsStat (n={len(m_post)}/37):")
    print(m_post[["unique_tumor", "MC_bulk", "WHO_grade", "Visium_method", "matched_snRNA_alias", "ALX3_cpm_ref", "HOX1_4_cpm_ref", "HOXB2_log2CPM1", "RD20_pred", "NC_VinsStat_pred"]].round(2).to_string(index=False))

    u_aud.to_csv(OUT / "UCSF185_Vinsland_ZeroShot_Imputation_Audit.csv", index=False)

    # ==========================================================================
    # 4. VinsStat_FC2_t3 ABLATION STUDY (re-frozen solely in Vinsland V2)
    # ==========================================================================
    abls_vs = [
        ("Full_VinsStat_53g", set()),
        ("Drop_ALX3_only", {"ALX3"}),
        ("Drop_1p13_ALX3_UBL4B_SLC6A17", {"ALX3", "UBL4B", "SLC6A17"}),
        ("Drop_All_HOX_genes", {g for g in shared_genes if g.startswith("HOX")}),
    ]
    rows_vs_abl = []
    for aname, drops in abls_vs:
        gf_a = np.array([i for i in v_crit_f if shared_genes[i] not in drops], dtype=int)
        gh_a = np.array([i for i in v_crit_h if shared_genes[i] not in drops], dtype=int)
        w_a = np.zeros(len(shared_genes))
        w_a[gf_a] = 1.0 / len(gf_a)
        w_a[gh_a] = -1.0 / len(gh_a)
        sv_a = w_a @ V_sub_rank
        tau_a = 0.5 * (float(sv_a[:len(idx_f)].mean()) + float(sv_a[len(idx_f):].mean()))
        for cname, yt, sc in [
            ("Baylor_All_58v25", b_y_ap, (w_a @ B_rank)[b_ap_mask]),
            ("Yale_Strict_49v7", y_y_strict, (w_a @ Y_rank)[y_strict_mask]),
        ]:
            met = m02.eval_binary_classifier(yt, sc, tau_a, rng, n_boot=5000)
            rows_vs_abl.append(dict(
                Model="VinsStat_FC2_t3", Ablation=aname, Cohort=cname,
                Accuracy=met["Accuracy"], Balanced_Acc=met["Balanced_Acc"],
                Sens_Ant=met["Sensitivity_Ant"], Spec_Post=met["Specificity_Post"],
                AUROC=met["AUROC"], AUROC_lo=met["AUROC_Boot95_lo"],
                AUROC_hi=met["AUROC_Boot95_hi"], Fisher_P=met["Fisher_P"],
            ))
    df_vs_abl = pd.DataFrame(rows_vs_abl)
    abl_path = OUT / "Vinsland_V2_Ablation_Study.csv"
    if abl_path.exists():
        old_abl = pd.read_csv(abl_path)
        old_abl = old_abl[old_abl["Model"] != "VinsStat_FC2_t3"]
        comb_abl = pd.concat([df_vs_abl, old_abl], ignore_index=True)
    else:
        comb_abl = df_vs_abl
    comb_abl.to_csv(abl_path, index=False)

    # ==========================================================================
    # 5. APPEND PRIMARY VinsStat_FC2_t3 COLUMNS TO BAYLOR & YALE PREDICTION CSVS
    # ==========================================================================
    w_vs_full = np.zeros(len(shared_genes))
    w_vs_full[v_crit_f] = 1.0 / len(v_crit_f)
    w_vs_full[v_crit_h] = -1.0 / len(v_crit_h)
    sv_vs_full = w_vs_full @ V_sub_rank
    tau_vs_full = 0.5 * (float(sv_vs_full[:len(idx_f)].mean()) + float(sv_vs_full[len(idx_f):].mean()))
    for fname, R_mat in [
        ("Baylor104_Vinsland_ZeroShot_Predictions.csv", B_rank),
        ("Yale96_Vinsland_ZeroShot_Predictions.csv", Y_rank),
    ]:
        fpath = OUT / fname
        if fpath.exists():
            df_p = pd.read_csv(fpath)
            sc_p = w_vs_full @ R_mat
            df_p["score_VinsStat_FC2_t3"] = sc_p
            df_p["pred_VinsStat_FC2_t3"] = np.where(sc_p > tau_vs_full, "Anterior", "Posterior")
            df_p.to_csv(fpath, index=False)


if __name__ == "__main__":
    main()
