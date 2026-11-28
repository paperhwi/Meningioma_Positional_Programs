"""
Revision 2026-11-21 — Analysis 2:
Zero-Shot Developmental-to-Tumor Cranial Location Classification.
Classifier trained EXCLUSIVELY on Vinsland et al. (2026) fetal human meningeal
fibroblasts (Forebrain vs Hindbrain) and applied VERBATIM (zero refitting, zero
threshold tuning on tumor data) to:
  1) Baylor RNA-seq (GSE189672, n=104 genetically unique cranial tumors: 58 Ant, 25 Post, 21 Interface)
  2) Yale Microarray (GSE84263, n=96 clinically linked WHO I tumors: 49 Forebrain, 7 Posterior, 40 MSB/Boundary/Other)
  3) UCSF site-unannotated RNA-seq (GSE183653, n=185) — empirical feasibility test for location imputation!
"""
from __future__ import annotations

import gzip
import json
import sys
import warnings
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

warnings.filterwarnings("ignore")
sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
DATA = ROOT / "data"
D19 = DATA / "revision_20261119"
EXT_D = DATA / "revision_20261117/external_last_search"
EXT_R = ROOT / "results/reaudit_20261118/external_rescue/corrected_metadata"
BLK = ROOT / "results/reaudit_20261118/bulk_logic"
R19 = ROOT / "results/revision_20261119"
R20 = ROOT / "results/revision_20261120"
OUT = ROOT / "results/revision_20261121"
OUT.mkdir(parents=True, exist_ok=True)


def dec(arr):
    return [x.decode("utf-8", errors="ignore") if isinstance(x, (bytes, np.bytes_)) else str(x) for x in arr]


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    if n == 0:
        return (np.nan, np.nan)
    lo = 0.0 if k == 0 else float(stats.beta.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return lo, hi


def wilson_ci(k: int, n: int, alpha: float = 0.05) -> tuple[float, float]:
    if n == 0:
        return (np.nan, np.nan)
    z = float(stats.norm.ppf(1.0 - alpha / 2.0))
    p = k / n
    denom = 1.0 + z ** 2 / n
    center = (p + z ** 2 / (2.0 * n)) / denom
    half = (z / denom) * np.sqrt(p * (1.0 - p) / n + z ** 2 / (4.0 * n ** 2))
    return float(max(0.0, center - half)), float(min(1.0, center + half))


def eval_binary_classifier(y_true: np.ndarray, scores: np.ndarray, thresh: float, rng: np.random.Generator, n_boot: int = 10000) -> dict:
    """y_true: 1 = Anterior/Forebrain, 0 = Posterior/Hindbrain."""
    y_true = np.asarray(y_true, dtype=int)
    scores = np.asarray(scores, dtype=float)
    y_pred = (scores > thresh).astype(int)

    n = len(y_true)
    n_pos = int((y_true == 1).sum())
    n_neg = int((y_true == 0).sum())
    tp = int(((y_true == 1) & (y_pred == 1)).sum())
    fn = int(((y_true == 1) & (y_pred == 0)).sum())
    tn = int(((y_true == 0) & (y_pred == 0)).sum())
    fp = int(((y_true == 0) & (y_pred == 1)).sum())

    acc = (tp + tn) / n
    acc_cp_lo, acc_cp_hi = clopper_pearson_ci(tp + tn, n)
    acc_w_lo, acc_w_hi = wilson_ci(tp + tn, n)

    sens = tp / n_pos if n_pos > 0 else np.nan
    sens_lo, sens_hi = clopper_pearson_ci(tp, n_pos)
    spec = tn / n_neg if n_neg > 0 else np.nan
    spec_lo, spec_hi = clopper_pearson_ci(tn, n_neg)
    bal_acc = 0.5 * (sens + spec)

    ppv = tp / (tp + fp) if (tp + fp) > 0 else np.nan
    npv = tn / (tn + fn) if (tn + fn) > 0 else np.nan

    auc = float(roc_auc_score(y_true, scores)) if (n_pos > 0 and n_neg > 0) else np.nan
    _, mw_p = stats.mannwhitneyu(scores[y_true == 1], scores[y_true == 0], alternative="two-sided")
    _, fish_p = stats.fisher_exact([[tp, fn], [fp, tn]])

    # Stratified bootstrap 95% CIs for Balanced Accuracy and AUROC
    pos_idx = np.where(y_true == 1)[0]
    neg_idx = np.where(y_true == 0)[0]
    b_pos = rng.choice(pos_idx, size=(n_boot, n_pos), replace=True)
    b_neg = rng.choice(neg_idx, size=(n_boot, n_neg), replace=True)
    b_sens = (y_pred[b_pos] == 1).mean(axis=1)
    b_spec = (y_pred[b_neg] == 0).mean(axis=1)
    b_bal = 0.5 * (b_sens + b_spec)
    bal_lo, bal_hi = np.quantile(b_bal, [0.025, 0.975])

    # Vectorized exact Mann-Whitney AUC for bootstrap resamples
    sp = scores[b_pos]  # (B, n_pos)
    sn = scores[b_neg]  # (B, n_neg)
    # Chunk to avoid memory spikes
    b_aucs = np.empty(n_boot, dtype=float)
    step = 1000
    for st in range(0, n_boot, step):
        ed = min(n_boot, st + step)
        diff = sp[st:ed, :, None] - sn[st:ed, None, :]
        b_aucs[st:ed] = ((diff > 0).astype(float) + 0.5 * (diff == 0).astype(float)).mean(axis=(1, 2))
    auc_lo, auc_hi = np.quantile(b_aucs, [0.025, 0.975])

    return {
        "n_total": n, "n_Ant": n_pos, "n_Post": n_neg,
        "TP_Ant": tp, "FN_AntAsPost": fn, "TN_Post": tn, "FP_PostAsAnt": fp,
        "Accuracy": float(acc), "Acc_CP95_lo": acc_cp_lo, "Acc_CP95_hi": acc_cp_hi,
        "Acc_Wilson95_lo": acc_w_lo, "Acc_Wilson95_hi": acc_w_hi,
        "Balanced_Acc": float(bal_acc), "BalAcc_Boot95_lo": float(bal_lo), "BalAcc_Boot95_hi": float(bal_hi),
        "Sensitivity_Ant": float(sens), "Sens_CP95_lo": sens_lo, "Sens_CP95_hi": sens_hi,
        "Specificity_Post": float(spec), "Spec_CP95_lo": spec_lo, "Spec_CP95_hi": spec_hi,
        "PPV_Ant": float(ppv), "NPV_Post": float(npv),
        "AUROC": auc, "AUROC_Boot95_lo": float(auc_lo), "AUROC_Boot95_hi": float(auc_hi),
        "MW_P": float(mw_p), "Fisher_P": float(fish_p),
        "Frozen_Threshold": float(thresh),
    }


def load_vinsland():
    with h5py.File(D19 / "Vinsland2026_loom/HumanMeningesDev_Fibroblasts.agg.loom", "r") as f:
        genes = dec(f["row_attrs"]["Gene"][:])
        mat = f["matrix"][:]
        ca = f["col_attrs"]
        meta = pd.DataFrame({
            "Cluster": ca["Clusters"][:],
            "ClassAnn": dec(ca["ClassAnn"][:]),
            "Subclass": dec(ca["Subclass"][:]),
            "CellType": dec(ca["CellType"][:]),
            "NCells": ca["NCells"][:],
            "F_D": ca["Tissue_F_D_Meninges"][:],
            "F_V": ca["Tissue_F_V_Meninges"][:],
            "MH_D": ca["Tissue_MH_D_Meninges"][:],
            "MH_V": ca["Tissue_MH_V_Meninges"][:],
        })
    meta["Forebrain_N"] = meta["F_D"] + meta["F_V"]
    meta["MidHind_N"] = meta["MH_D"] + meta["MH_V"]
    tot = meta["Forebrain_N"] + meta["MidHind_N"]
    meta["Forebrain_Frac"] = np.where(tot > 0, meta["Forebrain_N"] / tot, np.nan)

    col_sums = mat.sum(axis=0)
    cpm = np.divide(mat, col_sums[None, :], out=np.zeros_like(mat, dtype=float), where=col_sums[None, :] > 0) * 1e6
    df_cpm = pd.DataFrame(cpm, index=genes, columns=meta["Cluster"])
    if df_cpm.index.duplicated().any():
        df_cpm = df_cpm.groupby(level=0).sum()
    df_log = np.log2(df_cpm + 1.0)
    return df_log, meta


def load_yale_full_expression():
    """Parse ALL 31,253 unambiguous probes across ALL clinically linked GSE84263 arrays."""
    cache_path = OUT / "_cache_yale_gse84263_full_gene_matrix.pkl"
    meta = pd.read_csv(EXT_R / "GSE84263_corrected_sample_scores.csv")
    linked = meta[meta["clinical_joined"].astype(str).str.lower() == "true"].copy().reset_index(drop=True)
    if cache_path.exists():
        expr_med, expr_maxp = pd.read_pickle(cache_path)
        print(f"Loaded cached Yale full expression matrix: {expr_med.shape}")
        return expr_med, expr_maxp, linked

    print("Parsing GPL10558.annot.gz and full GSE84263_gsm_metadata.txt (all ~31k unambiguous probes)...", flush=True)
    probe_gene = {}
    with gzip.open(EXT_D / "GPL10558.annot.gz", "rt", errors="ignore") as f:
        in_tab = False
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tab = True
                next(f)
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_tab:
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 3 and parts[2].strip() and "///" not in parts[2]:
                    probe_gene[parts[0].strip()] = parts[2].strip()

    linked_gsms = set(linked["GSM"])
    data_by_gsm = {}
    gsm = None
    keep_gsm = False
    inside = False
    cur = {}
    with open(EXT_D / "GSE84263_gsm_metadata.txt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("^SAMPLE ="):
                if keep_gsm and cur:
                    data_by_gsm[gsm] = cur
                gsm = line.split("=", 1)[1].strip()
                keep_gsm = gsm in linked_gsms
                cur = {}
                inside = False
            elif keep_gsm:
                if line.startswith("!sample_table_begin"):
                    inside = True
                    next(f)  # header
                    continue
                elif line.startswith("!sample_table_end"):
                    inside = False
                    continue
                elif inside:
                    v = line.rstrip("\n").split("\t")
                    if len(v) >= 2 and v[0] in probe_gene:
                        try:
                            cur[v[0]] = float(v[1])
                        except ValueError:
                            pass
    if keep_gsm and cur:
        data_by_gsm[gsm] = cur

    pmat = pd.DataFrame(data_by_gsm)
    pmat = pmat[linked["GSM"].tolist()]
    pmat["Gene"] = [probe_gene[p] for p in pmat.index]

    # Method 1 (standard): median across probes per gene
    expr_med = pmat.groupby("Gene").median()
    # Method 2 (unsupervised probe selection): probe with highest mean signal across all 96 arrays
    p_means = pmat.drop(columns=["Gene"]).mean(axis=1)
    pmat["_mean"] = p_means
    best_probes = pmat.sort_values("_mean", ascending=False).drop_duplicates("Gene").drop(columns=["_mean"]).set_index("Gene")
    expr_maxp = best_probes.loc[expr_med.index]

    pd.to_pickle((expr_med, expr_maxp), cache_path)
    print(f"Extracted and cached Yale full gene matrix: {expr_med.shape}", flush=True)
    return expr_med, expr_maxp, linked


def load_baylor():
    b104 = pd.read_csv(R19 / "cranial_deep/Baylor104_survival_input.csv")
    b110 = pd.read_csv(BLK / "Baylor110_fresh_scores_metadata.csv")
    ant58 = pd.read_csv(R20 / "Baylor58_Anterior_Patient_Table.csv")
    cpm = pd.read_pickle(BLK / "Baylor110_fresh_CPM.pkl")
    if cpm.shape[0] == 110:
        cpm = cpm.T
    log_cpm = np.log2(cpm[b104["Sample"].tolist()] + 1.0)
    b104 = b104.merge(b110[["Sample", "Location_Clean", "Has_NF2_Mut", "Has_Chr22Loss"]], on="Sample", how="left")
    b104 = b104.merge(ant58[["Sample", "Eroded_Combined", "MenG"]].rename(columns={"MenG": "MenG_ant"}), on="Sample", how="left")
    return log_cpm, b104


def load_ucsf():
    u_meta = pd.read_csv(BLK / "UCSF185_fresh_scores_metadata.csv")
    tpm = pd.read_csv(DATA / "GSE183653_meningioma_tpm.csv.gz", index_col=0)
    if tpm.index.duplicated().any():
        tpm = tpm.groupby(level=0).sum()
    samp_col = "Sample" if "Sample" in u_meta.columns else u_meta.columns[0]
    avail = [s for s in u_meta[samp_col] if s in tpm.columns]
    u_meta = u_meta[u_meta[samp_col].isin(avail)].reset_index(drop=True)
    log_tpm = np.log2(tpm[u_meta[samp_col].tolist()] + 1.0)
    return log_tpm, u_meta, samp_col


def to_within_sample_percentile_ranks(mat: np.ndarray) -> np.ndarray:
    """Convert each column (sample) independently to percentile ranks in (0, 1].
    Zero cross-sample information! Completely invariant to monotonic platform transforms."""
    n_genes, n_samples = mat.shape
    out = np.empty_like(mat, dtype=float)
    for j in range(n_samples):
        out[:, j] = stats.rankdata(mat[:, j], method="average") / float(n_genes)
    return out


def fit_vinsland_models(V_log: np.ndarray, V_rank: np.ndarray, genes: list[str], idx_f: np.ndarray, idx_h: np.ndarray):
    """Fit ALL zero-shot classifiers strictly inside Vinsland fetal fibroblast clusters.
    Returns dict of frozen model objects (weights, gene indices, frozen Vinsland threshold)."""
    Xf = V_log[:, idx_f]
    Xh = V_log[:, idx_h]
    mean_f = Xf.mean(axis=1)
    mean_h = Xh.mean(axis=1)
    diff = mean_f - mean_h
    df_p = max(1, Xf.shape[1] + Xh.shape[1] - 2)
    var_p = ((Xf.shape[1] - 1) * Xf.var(axis=1, ddof=1) + (Xh.shape[1] - 1) * Xh.var(axis=1, ddof=1)) / df_p
    mod_t = diff / np.sqrt(var_p + 0.1)
    expr_ok = np.maximum(mean_f, mean_h) >= 1.0

    # Rank genes strictly by Vinsland mod_t among expressed genes
    ok_idx = np.where(expr_ok)[0]
    ord_f = ok_idx[np.argsort(-mod_t[ok_idx])]  # Forebrain-UP descending
    ord_h = ok_idx[np.argsort(mod_t[ok_idx])]   # Hindbrain-UP descending (most negative mod_t first)

    y_v = np.concatenate([np.ones(len(idx_f), dtype=int), np.zeros(len(idx_h), dtype=int)])
    V_sub_rank = np.hstack([V_rank[:, idx_f], V_rank[:, idx_h]])  # (G, n_F+n_H)
    V_sub_log = np.hstack([V_log[:, idx_f], V_log[:, idx_h]])

    models = {}

    # 1. Signed Top-K Within-Sample Rank Difference (K = 10, 20, 50, 100) — zero hyperparameters, balanced!
    for K in [10, 20, 50, 100]:
        gf = ord_f[:K]
        gh = ord_h[:K]
        # Exclude any accidental overlap
        gh = np.array([g for g in gh if g not in set(gf)][:K], dtype=int)
        # Weight vector in rank space: +1/K on gf, -1/K on gh
        w = np.zeros(len(genes), dtype=float)
        w[gf] = 1.0 / len(gf)
        w[gh] = -1.0 / len(gh)
        sv = w @ V_sub_rank
        # Frozen Vinsland threshold: midpoint between Forebrain mean and Hindbrain mean in Vinsland!
        tau_mid = 0.5 * (float(sv[: len(idx_f)].mean()) + float(sv[len(idx_f) :].mean()))
        # Check Vinsland training LOOCV accuracy just for sanity
        models[f"RankDiff_Top{K}"] = {
            "space": "rank", "w": w, "thresh": tau_mid, "thresh_zero": 0.0,
            "gf": [genes[i] for i in gf], "gh": [genes[i] for i in gh],
            "v_mean_F": float(sv[: len(idx_f)].mean()), "v_mean_H": float(sv[len(idx_f) :].mean()),
        }

        # Also equal-weight signed difference in direct log2 space (invariant to additive shift!)
        sv_log = w @ V_sub_log
        tau_log = 0.5 * (float(sv_log[: len(idx_f)].mean()) + float(sv_log[len(idx_f) :].mean()))
        models[f"LogDiff_Top{K}"] = {
            "space": "log", "w": w, "thresh": tau_log, "thresh_zero": 0.0,
            "gf": [genes[i] for i in gf], "gh": [genes[i] for i in gh],
            "v_mean_F": float(sv_log[: len(idx_f)].mean()), "v_mean_H": float(sv_log[len(idx_f) :].mean()),
        }

    # 2. Vinsland L2-Logistic Regression on Within-Sample Ranks (Top-50 per side = 100 genes, and Top-100 = 200 genes, and All expressed)
    for tag, feat_idx in [("Top50x2", np.concatenate([ord_f[:50], ord_h[:50]])), ("Top100x2", np.concatenate([ord_f[:100], ord_h[:100]])), ("AllExpr", ok_idx)]:
        feat_idx = np.unique(feat_idx)
        Xv = V_sub_rank[feat_idx].T  # (n_V, p)
        mu_v = Xv.mean(axis=0)
        sd_v = Xv.std(axis=0, ddof=0)
        sd_v = np.where(sd_v > 1e-8, sd_v, 1.0)
        Zv = (Xv - mu_v) / sd_v
        clf = LogisticRegression(C=0.1, class_weight="balanced", max_iter=5000, random_state=42)
        clf.fit(Zv, y_v)
        # Convert to linear score w^T r + b in raw rank space
        w_full = np.zeros(len(genes), dtype=float)
        w_sub = clf.coef_[0] / sd_v
        w_full[feat_idx] = w_sub
        b = float(clf.intercept_[0] - np.dot(w_sub, mu_v))
        # Decision rule: w_full @ r > -b  (i.e. logit > 0)
        models[f"RankLogitL2_{tag}"] = {
            "space": "rank", "w": w_full, "thresh": -b,
            "gf": [genes[i] for i in feat_idx[np.argsort(-clf.coef_[0])[:25]]],
            "gh": [genes[i] for i in feat_idx[np.argsort(clf.coef_[0])[:25]]],
            "v_mean_F": float((w_full @ V_sub_rank[:, : len(idx_f)]).mean()),
            "v_mean_H": float((w_full @ V_sub_rank[:, len(idx_f) :]).mean()),
        }

    # 3. Direct log2(CPM+1) L2-Logistic (for same-scale RNA-seq zero-shot: Baylor, UCSF)
    feat_idx = np.unique(np.concatenate([ord_f[:50], ord_h[:50]]))
    Xv_l = V_sub_log[feat_idx].T
    mu_vl = Xv_l.mean(axis=0)
    sd_vl = Xv_l.std(axis=0, ddof=0)
    sd_vl = np.where(sd_vl > 1e-8, sd_vl, 1.0)
    clf_l = LogisticRegression(C=0.1, class_weight="balanced", max_iter=5000, random_state=42).fit((Xv_l - mu_vl) / sd_vl, y_v)
    w_l = np.zeros(len(genes), dtype=float)
    w_l[feat_idx] = clf_l.coef_[0] / sd_vl
    b_l = float(clf_l.intercept_[0] - np.dot(w_l[feat_idx], mu_vl))
    models["LogLogitL2_Top50x2"] = {
        "space": "log", "w": w_l, "thresh": -b_l,
        "gf": [genes[i] for i in feat_idx[np.argsort(-clf_l.coef_[0])[:25]]],
        "gh": [genes[i] for i in feat_idx[np.argsort(clf_l.coef_[0])[:25]]],
        "v_mean_F": float((w_l @ V_sub_log[:, : len(idx_f)]).mean()),
        "v_mean_H": float((w_l @ V_sub_log[:, len(idx_f) :]).mean()),
    }

    # Save Vinsland DE table
    de_df = pd.DataFrame({
        "Gene": genes, "Vins_Mean_F": mean_f, "Vins_Mean_H": mean_h,
        "Vins_Log2FC_F_minus_H": diff, "Vins_Mod_t": mod_t, "Vins_Expr_ok": expr_ok,
    })
    return models, de_df


def main():
    rng = np.random.default_rng(20261121)

    V_df, v_meta = load_vinsland()
    B_df, b_meta = load_baylor()
    Y_med, Y_maxp, y_meta = load_yale_full_expression()
    U_df, u_meta, u_scol = load_ucsf()

    # Exact shared gene universe across Vinsland ∩ Baylor ∩ Yale (feature intersection ONLY!)
    shared_genes = sorted(set(V_df.index) & set(B_df.index) & set(Y_med.index))
    print(f"\nShared gene universe (Vinsland ∩ Baylor ∩ Yale): {len(shared_genes)} genes (in UCSF: {len(set(shared_genes) & set(U_df.index))})")

    V_log = V_df.loc[shared_genes].to_numpy(dtype=float)
    B_log = B_df.loc[shared_genes].to_numpy(dtype=float)
    Y_log = Y_med.loc[shared_genes].to_numpy(dtype=float)
    Y_log_maxp = Y_maxp.loc[shared_genes].to_numpy(dtype=float)

    # Strictly per-sample percentile rank normalization (ZERO cross-sample leakage!)
    V_rank = to_within_sample_percentile_ranks(V_log)
    B_rank = to_within_sample_percentile_ranks(B_log)
    Y_rank = to_within_sample_percentile_ranks(Y_log)
    Y_rank_maxp = to_within_sample_percentile_ranks(Y_log_maxp)

    # Define the 3 Vinsland fetal fibroblast reference definitions (PURELY from Vinsland metadata!)
    v_refs = {
        "V2_AuthorForebrain_vs_Hindbrain_9v4": (
            np.where(v_meta["CellType"].str.contains("forebrain|anterior", case=False, regex=True))[0],
            np.where(v_meta["CellType"].str.contains("hindbrain", case=False, regex=True))[0],
        ),
        "V3_MeningealNoChP_25v6": (
            np.where((~v_meta["ClassAnn"].isin(["ChP Fibroblast", "ChP Meningeal", "Chondrogenic", "Other"])) & (v_meta["Forebrain_Frac"] >= 0.70))[0],
            np.where((~v_meta["ClassAnn"].isin(["ChP Fibroblast", "ChP Meningeal", "Chondrogenic", "Other"])) & ((v_meta["Forebrain_Frac"] <= 0.30) | (v_meta["CellType"].str.contains("hindbrain", case=False))))[0],
        ),
        "V1_ManuscriptAllFib55_Frac70v30_33v8": (
            np.where(v_meta["Forebrain_Frac"] >= 0.70)[0],
            np.where(v_meta["Forebrain_Frac"] <= 0.30)[0],
        ),
    }

    # Masks for Baylor and Yale evaluation subsets
    b_ap_mask = b_meta["Op_Site_3tier"].isin(["Anterior", "Posterior"]).to_numpy()
    b_y_ap = (b_meta.loc[b_ap_mask, "Op_Site_3tier"] == "Anterior").astype(int).to_numpy()

    b_nf2m_mask = b_ap_mask & (b_meta["Has_NF2_Mut"].fillna(0).astype(int) == 1).to_numpy()
    b_y_nf2m = (b_meta.loc[b_nf2m_mask, "Op_Site_3tier"] == "Anterior").astype(int).to_numpy()

    b_nf222_mask = b_ap_mask & (b_meta["Driver_Cat"] == "NF2_22q").to_numpy()
    b_y_nf222 = (b_meta.loc[b_nf222_mask, "Op_Site_3tier"] == "Anterior").astype(int).to_numpy()

    y_strict_mask = y_meta["region"].isin(["forebrain", "posterior_fossa"]).to_numpy()
    y_y_strict = (y_meta.loc[y_strict_mask, "region"] == "forebrain").astype(int).to_numpy()

    y_dual_mask = y_strict_mask & y_meta["dual_identifier_agreement"].astype(str).str.lower().isin(["true", "1"]).to_numpy()
    y_y_dual = (y_meta.loc[y_dual_mask, "region"] == "forebrain").astype(int).to_numpy()

    print(f"Baylor subsets: All Ant/Post={b_ap_mask.sum()} ({b_y_ap.sum()} vs {(1-b_y_ap).sum()}), "
          f"NF2/22q={b_nf222_mask.sum()} ({b_y_nf222.sum()} vs {(1-b_y_nf222).sum()}), "
          f"Confirmed NF2-mut={b_nf2m_mask.sum()} ({b_y_nf2m.sum()} vs {(1-b_y_nf2m).sum()})")
    print(f"Yale subsets: Strict={y_strict_mask.sum()} ({y_y_strict.sum()} vs {(1-y_y_strict).sum()}), "
          f"DualID={y_dual_mask.sum()} ({y_y_dual.sum()} vs {(1-y_y_dual).sum()})")

    all_rows = []
    fitted_all = {}

    for ref_name, (idx_f, idx_h) in v_refs.items():
        models, de_df = fit_vinsland_models(V_log, V_rank, shared_genes, idx_f, idx_h)
        fitted_all[ref_name] = (models, de_df)
        if ref_name == "V2_AuthorForebrain_vs_Hindbrain_9v4":
            de_df.sort_values("Vins_Mod_t", ascending=False).to_csv(OUT / "Vinsland_V2_Forebrain_vs_Hindbrain_DE.csv", index=False)

        for mname, mobj in models.items():
            w = mobj["w"]
            tau = mobj["thresh"]
            is_rank = (mobj["space"] == "rank")

            b_sc = w @ (B_rank if is_rank else B_log)
            y_sc = w @ (Y_rank if is_rank else Y_log)
            y_sc_maxp = w @ (Y_rank_maxp if is_rank else Y_log_maxp)

            eval_targets = [
                ("Baylor_All_58v25", b_y_ap, b_sc[b_ap_mask]),
                ("Baylor_NF2_22q_30v16", b_y_nf222, b_sc[b_nf222_mask]),
                ("Baylor_NF2mut_19v8", b_y_nf2m, b_sc[b_nf2m_mask]),
                ("Yale_Strict_49v7", y_y_strict, y_sc[y_strict_mask]),
                ("Yale_DualID_47v5", y_y_dual, y_sc[y_dual_mask]),
                ("Yale_Strict_MaxProbe_49v7", y_y_strict, y_sc_maxp[y_strict_mask]),
            ]
            for tname, yt, sc in eval_targets:
                # Skip direct log2-scale L2-logistic on Yale microarray (incompatible absolute scale!)
                if (not is_rank) and ("LogLogit" in mname) and ("Yale" in tname):
                    continue
                met = eval_binary_classifier(yt, sc, tau, rng)
                met["Vinsland_Ref"] = ref_name
                met["Model"] = mname
                met["Target_Cohort"] = tname
                all_rows.append(met)

    res_df = pd.DataFrame(all_rows)
    res_df.to_csv(OUT / "Vinsland_ZeroShot_Baylor_Yale_Performance.csv", index=False)

    print("\n================ ZERO-SHOT PERFORMANCE: PRIMARY V2 (9 Forebrain vs 4 Hindbrain) ================")
    v2_sub = res_df[(res_df["Vinsland_Ref"] == "V2_AuthorForebrain_vs_Hindbrain_9v4") & (res_df["Target_Cohort"].isin(["Baylor_All_58v25", "Baylor_NF2mut_19v8", "Yale_Strict_49v7"]))]
    cols_p = ["Target_Cohort", "Model", "Accuracy", "Acc_CP95_lo", "Acc_CP95_hi", "Balanced_Acc", "BalAcc_Boot95_lo", "BalAcc_Boot95_hi", "Sensitivity_Ant", "Specificity_Post", "Spec_CP95_lo", "Spec_CP95_hi", "AUROC", "AUROC_Boot95_lo", "AUROC_Boot95_hi", "Fisher_P"]
    print(v2_sub[cols_p].round(3).to_string(index=False))

    print("\n================ SENSITIVITY ACROSS VINSLAND REFERENCE DEFINITIONS (RankDiff_Top20, RankDiff_Top50, RankLogitL2_Top50x2) ================")
    sens_sub = res_df[res_df["Model"].isin(["RankDiff_Top20", "RankDiff_Top50", "RankLogitL2_Top50x2"]) & res_df["Target_Cohort"].isin(["Baylor_All_58v25", "Yale_Strict_49v7"])]
    print(sens_sub[["Vinsland_Ref", "Target_Cohort", "Model", "Accuracy", "Balanced_Acc", "Sensitivity_Ant", "Specificity_Post", "AUROC", "Fisher_P"]].round(3).to_string(index=False))

    # ==========================================================================
    # DEEP DIVE ON PRIMARY ZERO-SHOT MODELS (V2 RankDiff_Top20, RankDiff_Top50, RankLogitL2_Top50x2)
    # 1. Per-tumor predictions & error breakdown (Baylor & Yale)
    # 2. Additive gene contribution decomposition (Baylor & Yale)
    # 3. ALX3 / chr1p13.3 ablation test (does non-ALX3 fetal signature still classify?)
    # 4. Empirical test on site-unannotated UCSF (n=185)
    # ==========================================================================
    v2_models, v2_de = fitted_all["V2_AuthorForebrain_vs_Hindbrain_9v4"]
    v2_de_idx = v2_de.set_index("Gene")

    for focus_model in ["RankDiff_Top20", "RankDiff_Top50", "RankLogitL2_Top50x2"]:
        mobj = v2_models[focus_model]
        w = mobj["w"]
        tau = mobj["thresh"]

        # Exact additive contribution per gene: Delta_g = w_g * (mean_Ant(r_g) - mean_Post(r_g))
        b_ant_m = (b_meta["Op_Site_3tier"] == "Anterior").to_numpy()
        b_post_m = (b_meta["Op_Site_3tier"] == "Posterior").to_numpy()
        y_ant_m = (y_meta["region"] == "forebrain").to_numpy()
        y_post_m = (y_meta["region"] == "posterior_fossa").to_numpy()

        nz = np.where(np.abs(w) > 1e-12)[0]
        b_gap_vec = B_rank[nz][:, b_ant_m].mean(axis=1) - B_rank[nz][:, b_post_m].mean(axis=1)
        y_gap_vec = Y_rank[nz][:, y_ant_m].mean(axis=1) - Y_rank[nz][:, y_post_m].mean(axis=1)
        b_contrib = w[nz] * b_gap_vec
        y_contrib = w[nz] * y_gap_vec

        g_df = pd.DataFrame({
            "Gene": [shared_genes[i] for i in nz],
            "Vinsland_Direction": ["Forebrain_UP" if w[i] > 0 else "Hindbrain_UP" for i in nz],
            "Vinsland_Weight": w[nz],
            "Vinsland_Log2FC": [float(v2_de_idx.loc[shared_genes[i], "Vins_Log2FC_F_minus_H"]) for i in nz],
            "Vinsland_Mod_t": [float(v2_de_idx.loc[shared_genes[i], "Vins_Mod_t"]) for i in nz],
            "Baylor_RankDiff_AntMinusPost": b_gap_vec,
            "Baylor_Contribution": b_contrib,
            "Baylor_Pct_of_TotalGap": 100.0 * b_contrib / np.sum(b_contrib),
            "Yale_RankDiff_AntMinusPost": y_gap_vec,
            "Yale_Contribution": y_contrib,
            "Yale_Pct_of_TotalGap": 100.0 * y_contrib / np.sum(y_contrib),
            "Mean_Combined_Pct": 0.5 * (100.0 * b_contrib / np.sum(b_contrib) + 100.0 * y_contrib / np.sum(y_contrib)),
        }).sort_values("Mean_Combined_Pct", ascending=False)
        g_df.to_csv(OUT / f"Vinsland_V2_{focus_model}_Gene_Contributions.csv", index=False)

        if focus_model in ["RankDiff_Top20", "RankDiff_Top50"]:
            print(f"\n=== TOP 20 GENE CONTRIBUTIONS TO REALIZED TUMOR SEPARATION ({focus_model}) ===")
            print(g_df.head(20)[["Gene", "Vinsland_Direction", "Vinsland_Log2FC", "Baylor_RankDiff_AntMinusPost", "Baylor_Pct_of_TotalGap", "Yale_RankDiff_AntMinusPost", "Yale_Pct_of_TotalGap"]].round(2).to_string(index=False))

    # Detailed per-tumor breakdown for RankDiff_Top20 and RankDiff_Top50 and RankLogitL2_Top50x2
    b_out = b_meta[["Sample", "Location_Clean", "Op_Site_3tier", "Op_Site_4sub", "Driver_Cat", "Has_NF2_Mut", "Grade_High", "Loss1p", "MenG", "Eroded_Combined", "RNA_ALX3", "HOX_Anterior_1_4_Z"]].copy()
    y_out = y_meta[["GSM", "Sample ID", "Location", "region", "Mutation", "NF2_or22q_reported", "reported_1p_loss_four_CNV_fields", "ALX3_rawlogsignal", "HOX_Anterior_1_4"]].copy()

    for mname in ["RankDiff_Top10", "RankDiff_Top20", "RankDiff_Top50", "RankLogitL2_Top50x2"]:
        mobj = v2_models[mname]
        w, tau = mobj["w"], mobj["thresh"]
        b_out[f"score_{mname}"] = w @ B_rank
        b_out[f"pred_{mname}"] = np.where(b_out[f"score_{mname}"] > tau, "Anterior", "Posterior")
        y_out[f"score_{mname}"] = w @ Y_rank
        y_out[f"pred_{mname}"] = np.where(y_out[f"score_{mname}"] > tau, "Anterior", "Posterior")

    b_out.to_csv(OUT / "Baylor104_Vinsland_ZeroShot_Predictions.csv", index=False)
    y_out.to_csv(OUT / "Yale96_Vinsland_ZeroShot_Predictions.csv", index=False)

    # Print subgroup breakdown for Baylor (Anterior Eroded vs Retained, Interface, Clival_FM vs Other_Posterior) & Yale (subsites)
    print("\n=== BAYLOR SUBGROUP ZERO-SHOT BREAKDOWN (V2 RankDiff_Top20 / RankDiff_Top50 / RankLogitL2_Top50x2) ===")
    for mname in ["RankDiff_Top20", "RankDiff_Top50", "RankLogitL2_Top50x2"]:
        pcol = f"pred_{mname}"
        print(f"\n--- Model: {mname} ---")
        print("By Op_Site_4sub:")
        print(pd.crosstab(b_out["Op_Site_4sub"], b_out[pcol], margins=True).to_string())
        print("Within Baylor Anterior (n=58) by ALX3 Eroded vs Retained:")
        b_ant58 = b_out[b_out["Op_Site_3tier"] == "Anterior"]
        print(pd.crosstab(b_ant58["Eroded_Combined"], b_ant58[pcol], margins=True).to_string())
        print("Within Baylor Posterior (n=25) by exact Location_Clean:")
        b_p25 = b_out[b_out["Op_Site_3tier"] == "Posterior"]
        print(pd.crosstab(b_p25["Location_Clean"], b_p25[pcol]).to_string())
        print("Yale by region & Location (selected):")
        print(pd.crosstab(y_out["region"], y_out[pcol], margins=True).to_string())

    # Print exact misclassified tumors in Baylor and Yale for RankDiff_Top20 & RankDiff_Top50
    for mname in ["RankDiff_Top20", "RankDiff_Top50"]:
        pcol = f"pred_{mname}"
        scol = f"score_{mname}"
        bmis = b_out[b_out["Op_Site_3tier"].isin(["Anterior", "Posterior"]) & (b_out["Op_Site_3tier"] != b_out[pcol])]
        print(f"\n--- Baylor Misclassified ({mname}, n={len(bmis)}/83) ---")
        print(bmis[["Sample", "Location_Clean", "Op_Site_3tier", "Driver_Cat", "Grade_High", "Loss1p", "Eroded_Combined", "RNA_ALX3", "HOX_Anterior_1_4_Z", scol, pcol]].round(3).to_string(index=False))
        ymis = y_out[y_out["region"].isin(["forebrain", "posterior_fossa"]) & (np.where(y_out["region"] == "forebrain", "Anterior", "Posterior") != y_out[pcol])]
        print(f"\n--- Yale Misclassified ({mname}, n={len(ymis)}/56) ---")
        print(ymis[["Sample ID", "Location", "region", "Mutation", "reported_1p_loss_four_CNV_fields", "ALX3_rawlogsignal", scol, pcol]].round(3).to_string(index=False))

    # ==========================================================================
    # ABLATION TEST: REMOVE ALX3 (and 1p13.3 cluster ALX3/UBL4B/SLC6A17)
    # ==========================================================================
    print("\n=== ABLATION TEST: REMOVING ALX3 / 1p13.3 CLUSTER FROM VINSLAND V2 MODELS ===")
    abl_rows = []
    idx_f, idx_h = v_refs["V2_AuthorForebrain_vs_Hindbrain_9v4"]
    V_sub_rank = np.hstack([V_rank[:, idx_f], V_rank[:, idx_h]])
    for mname in ["RankDiff_Top20", "RankDiff_Top50", "RankLogitL2_Top50x2"]:
        w_orig = v2_models[mname]["w"].copy()
        for abl_name, drop_genes in [
            ("Full_Model", set()),
            ("Drop_ALX3_only", {"ALX3"}),
            ("Drop_1p13_ALX3_UBL4B_SLC6A17", {"ALX3", "UBL4B", "SLC6A17"}),
            ("Drop_All_HOX_genes", {g for g in shared_genes if g.startswith("HOX")}),
        ]:
            w_a = w_orig.copy()
            for j, g in enumerate(shared_genes):
                if g in drop_genes:
                    w_a[j] = 0.0
            # Re-freeze midpoint threshold strictly in Vinsland!
            sv = w_a @ V_sub_rank
            tau_a = 0.5 * (float(sv[: len(idx_f)].mean()) + float(sv[len(idx_f) :].mean()))
            for tname, yt, sc in [
                ("Baylor_All_58v25", b_y_ap, (w_a @ B_rank)[b_ap_mask]),
                ("Yale_Strict_49v7", y_y_strict, (w_a @ Y_rank)[y_strict_mask]),
            ]:
                met = eval_binary_classifier(yt, sc, tau_a, rng, n_boot=2000)
                abl_rows.append({
                    "Model": mname, "Ablation": abl_name, "Cohort": tname,
                    "Accuracy": met["Accuracy"], "Balanced_Acc": met["Balanced_Acc"],
                    "Sens_Ant": met["Sensitivity_Ant"], "Spec_Post": met["Specificity_Post"],
                    "AUROC": met["AUROC"], "Fisher_P": met["Fisher_P"],
                })
    abl_df = pd.DataFrame(abl_rows)
    abl_df.to_csv(OUT / "Vinsland_V2_Ablation_Study.csv", index=False)
    print(abl_df.round(3).to_string(index=False))

    # ==========================================================================
    # EMPIRICAL FEASIBILITY TEST ON SITE-UNANNOTATED UCSF (GSE183653, n=185)
    # ==========================================================================
    print("\n=== EMPIRICAL TEST ON SITE-UNANNOTATED UCSF COHORT (GSE183653, n=185) ===")
    u_shared = [g for g in shared_genes if g in U_df.index]
    u_idx_in_sh = [shared_genes.index(g) for g in u_shared]
    U_mat = U_df.loc[u_shared].to_numpy(dtype=float)
    U_rank_sub = to_within_sample_percentile_ranks(U_mat)
    # Also compute Vinsland ranks on exact same u_shared universe so threshold is 100% matched!
    V_rank_u = to_within_sample_percentile_ranks(V_log[u_idx_in_sh])
    V_sub_rank_u = np.hstack([V_rank_u[:, idx_f], V_rank_u[:, idx_h]])

    u_out = u_meta.copy()
    u_out["ALX3_log2TPM1"] = U_df.loc["ALX3", u_out[u_scol].tolist()].values
    hox_u = [g for g in ["HOXA2", "HOXA3", "HOXB2", "HOXB3", "HOXB4", "HOXC4"] if g in U_df.index]
    u_out["HOX_Hindbrain_meanlog"] = U_df.loc[hox_u, u_out[u_scol].tolist()].mean(axis=0).values
    u_out["HOXB2_log2TPM1"] = U_df.loc["HOXB2", u_out[u_scol].tolist()].values
    u_out["TFAP2B_log2TPM1"] = U_df.loc["TFAP2B", u_out[u_scol].tolist()].values
    u_out["ALX1_log2TPM1"] = U_df.loc["ALX1", u_out[u_scol].tolist()].values
    u_out["ALX4_log2TPM1"] = U_df.loc["ALX4", u_out[u_scol].tolist()].values

    for mname in ["RankDiff_Top20", "RankDiff_Top50", "RankLogitL2_Top50x2"]:
        w_u = v2_models[mname]["w"][u_idx_in_sh]
        sv_u = w_u @ V_sub_rank_u
        tau_u = 0.5 * (float(sv_u[: len(idx_f)].mean()) + float(sv_u[len(idx_f) :].mean()))
        sc_u = w_u @ U_rank_sub
        u_out[f"score_{mname}"] = sc_u
        u_out[f"pred_{mname}"] = np.where(sc_u > tau_u, "Anterior", "Posterior")

    u_out.to_csv(OUT / "UCSF185_Vinsland_ZeroShot_Imputation_Audit.csv", index=False)

    for mname in ["RankDiff_Top20", "RankDiff_Top50"]:
        pcol = f"pred_{mname}"
        scol = f"score_{mname}"
        print(f"\n--- UCSF n=185 Imputed Site Distribution ({mname}) ---")
        print("Overall:", u_out[pcol].value_counts().to_dict(), f"({100*(u_out[pcol]=='Posterior').mean():.1f}% Posterior)")
        print("By Molecular Group:")
        print(pd.crosstab(u_out["Group"], u_out[pcol], margins=True).to_string())
        print("By WHO Grade:")
        print(pd.crosstab(u_out["WHO_Grade"], u_out[pcol], margins=True).to_string())
        # Check if predicted Posterior tumors have genuine HOX activation vs ALX3-low without HOX (aggressive 1p erosion!)
        post_u = u_out[u_out[pcol] == "Posterior"]
        ant_u = u_out[u_out[pcol] == "Anterior"]
        print(f"Predicted Posterior (n={len(post_u)}): median ALX3={post_u['ALX3_log2TPM1'].median():.2f}, median HOXB2={post_u['HOXB2_log2TPM1'].median():.2f}, median HOX_Hindbrain={post_u['HOX_Hindbrain_meanlog'].median():.2f}")
        print(f"Predicted Anterior  (n={len(ant_u)}):  median ALX3={ant_u['ALX3_log2TPM1'].median():.2f}, median HOXB2={ant_u['HOXB2_log2TPM1'].median():.2f}, median HOX_Hindbrain={ant_u['HOX_Hindbrain_meanlog'].median():.2f}")
        # Check Grade 3 vs Grade 1 Posterior call rate!
        g1 = u_out[u_out["WHO_Grade"].astype(str).str.contains("1")]
        g3 = u_out[u_out["WHO_Grade"].astype(str).str.contains("3")]
        p_g1 = (g1[pcol] == "Posterior").mean() * 100
        p_g3 = (g3[pcol] == "Posterior").mean() * 100
        _, fg_p = stats.fisher_exact([[int((g3[pcol] == "Posterior").sum()), int((g3[pcol] == "Anterior").sum())],
                                      [int((g1[pcol] == "Posterior").sum()), int((g1[pcol] == "Anterior").sum())]])
        print(f"Predicted Posterior rate: WHO Grade 1 = {p_g1:.1f}% ({(g1[pcol]=='Posterior').sum()}/{len(g1)}) vs WHO Grade 3 = {p_g3:.1f}% ({(g3[pcol]=='Posterior').sum()}/{len(g3)}), Fisher P={fg_p:.4g}")
        # Check how many UCSF ALX3<1 TPM tumors (log2(TPM+1)<1) are called Posterior vs Anterior!
        alx_lo = u_out[u_out["ALX3_log2TPM1"] < 1.0]
        print(f"Among UCSF ALX3<1 TPM tumors (n={len(alx_lo)}): called Anterior={(alx_lo[pcol]=='Anterior').sum()}, Posterior={(alx_lo[pcol]=='Posterior').sum()}; "
              f"in those called Posterior, HOX_Hindbrain>1.5 = {(alx_lo.loc[alx_lo[pcol]=='Posterior', 'HOX_Hindbrain_meanlog']>1.5).sum()}/{(alx_lo[pcol]=='Posterior').sum()}")


if __name__ == "__main__":
    main()
