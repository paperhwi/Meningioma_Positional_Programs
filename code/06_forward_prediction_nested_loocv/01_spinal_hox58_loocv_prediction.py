"""
Revision 2026-11-21 — Analysis 1:
Strict Leave-One-Out Cross-Validation (LOOCV) Prediction of Spinal Vertebral Level
from HOX5–8 DNA Methylation Alone (Molecular-Only, Zero Data Leakage).

Evaluates:
  - Cohort A: All NF2/22q-altered spinal meningiomas (n = 42, genetically unique QC-pass)
  - Cohort B: Confirmed NF2-mutant spinal meningiomas (n = 23)
  - Plus cross-platform zero-refit check (EPIC n=33 <-> HM450K n=9) and ALX3 negative control.
"""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.isotonic import IsotonicRegression
from sklearn.linear_model import ElasticNetCV, LinearRegression, Ridge, RidgeCV
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings("ignore")
sys.stdout.reconfigure(encoding="utf-8")

ROOT = Path(__import__("os").environ.get("MENINGIOMA_ROOT", Path(__file__).resolve().parents[2]))
AUDIT_SP = ROOT / "results/manuscript_audit_20261120_v2/spinal"
METH17 = ROOT / "results/revision_20261117/methylation"
OUT = ROOT / "results/revision_20261121"
OUT.mkdir(parents=True, exist_ok=True)

HOX5_8 = ["HOXA5", "HOXA6", "HOXA7", "HOXB5", "HOXB6", "HOXB7", "HOXB8", "HOXC5", "HOXC6", "HOXC8", "HOXD8"]
HOX5_8_ABC = ["HOXA5", "HOXA6", "HOXA7", "HOXB5", "HOXB6", "HOXB7", "HOXB8", "HOXC5", "HOXC6", "HOXC8"]
TSS_SET = {"TSS200", "TSS1500", "5'UTR", "1stExon"}


def load_spinal_data():
    P = pd.read_csv(AUDIT_SP / "fresh42_full_audit_table.csv")
    ann = pd.read_csv(AUDIT_SP / "fresh_aligned_HOX_ALX3_annotation.csv")
    ann["rset"] = ann["regions"].fillna("").map(lambda x: set(x.split(";")) if x else set())
    keep_df = pd.read_csv(AUDIT_SP / "fresh_filtered_target_probe_ids.csv")
    keep = set(keep_df["Probe_ID"])
    p94 = pd.read_csv(AUDIT_SP / "fresh94_probe_ids.csv")["Probe_ID"].tolist()

    b450 = pd.read_csv(METH17 / "GSE212449_HM450K_target_noob_beta.csv.gz", index_col=0)
    bepic = pd.read_csv(METH17 / "GSE212449_EPIC_target_noob_beta.csv.gz", index_col=0)
    shared = sorted(keep & set(b450.index) & set(bepic.index))
    B = pd.concat([b450.loc[shared], bepic.loc[shared]], axis=1)
    B = B[P["GSM"].tolist()]

    # Verify exact match to audited score94
    max_diff = float(np.max(np.abs(B.loc[p94].mean(axis=0).to_numpy() - P["score94"].to_numpy())))
    assert max_diff < 1e-10, f"Mismatch in score94: {max_diff}"

    def get_ids(genes, ctx):
        sub = ann[ann["Gene"].isin(genes) & ann["Probe_ID"].isin(B.index)]
        if ctx == "nonTSS":
            sub = sub[~sub["rset"].map(lambda s: bool(s & TSS_SET))]
        elif ctx == "TSS":
            sub = sub[sub["rset"].map(lambda s: bool(s & TSS_SET))]
        return sorted(sub["Probe_ID"].unique())

    p93_abc = get_ids(HOX5_8_ABC, "nonTSS")
    p284_all = get_ids(HOX5_8, "All")
    p_alx3 = get_ids(["ALX3"], "All")

    # Individual gene non-TSS means for all 11 HOX5-8 genes
    gene_mat = {}
    gene_probe_counts = {}
    for g in HOX5_8:
        ids_g = get_ids([g], "nonTSS")
        gene_probe_counts[g] = len(ids_g)
        if len(ids_g) > 0:
            gene_mat[g] = B.loc[ids_g].mean(axis=0).to_numpy()
    G11 = pd.DataFrame(gene_mat, index=P["GSM"])

    print(f"Loaded Spinal n={len(P)} (confirmed NF2-mut n={int(P['nf2_yes'].sum())}), score94 max_diff={max_diff:.2e}")
    print(f"Probe sets: HOX5-8 nonTSS={len(p94)}, ABC nonTSS={len(p93_abc)}, HOX5-8 All={len(p284_all)}, ALX3 All={len(p_alx3)}")
    print("Per-gene non-TSS probe counts:", gene_probe_counts)

    return P, B, p94, p93_abc, p284_all, p_alx3, G11, gene_probe_counts


def loocv_predict(y: np.ndarray, X: np.ndarray, model_type: str, clip_bounds: tuple[float, float] | None = None) -> np.ndarray:
    """Strictly leak-free LOOCV: all scaling, knots, and hyperparameters fitted inside each N-1 fold."""
    n = len(y)
    yhat = np.empty(n, dtype=float)
    alphas = np.logspace(-2, 4, 61)

    for i in range(n):
        tr = np.ones(n, dtype=bool)
        tr[i] = False
        X_tr, y_tr = X[tr], y[tr]
        X_te = X[i : i + 1]

        if model_type == "null_mean":
            pred = float(np.mean(y_tr))
        elif model_type == "null_median":
            pred = float(np.median(y_tr))
        elif model_type == "ols_1d":
            m = LinearRegression().fit(X_tr, y_tr)
            pred = float(m.predict(X_te)[0])
        elif model_type == "quad_1d":
            # Degree-2 polynomial in 1D with linear extrapolation beyond training min/max to prevent runaway edges
            xtr1 = X_tr[:, 0]
            xte1 = float(X_te[0, 0])
            xmin, xmax = float(xtr1.min()), float(xtr1.max())
            Z_tr = np.column_stack([np.ones_like(xtr1), xtr1, xtr1 ** 2])
            coef, _, _, _ = np.linalg.lstsq(Z_tr, y_tr, rcond=None)
            b0, b1, b2 = float(coef[0]), float(coef[1]), float(coef[2])
            if xte1 < xmin:
                slope_min = b1 + 2.0 * b2 * xmin
                pred = (b0 + b1 * xmin + b2 * xmin ** 2) + slope_min * (xte1 - xmin)
            elif xte1 > xmax:
                slope_max = b1 + 2.0 * b2 * xmax
                pred = (b0 + b1 * xmax + b2 * xmax ** 2) + slope_max * (xte1 - xmax)
            else:
                pred = b0 + b1 * xte1 + b2 * xte1 ** 2
        elif model_type == "hinge_1d":
            # 1D piecewise-linear hinge with knot chosen strictly inside training fold via training RSS grid
            xtr1 = X_tr[:, 0]
            xte1 = float(X_te[0, 0])
            qs = np.quantile(xtr1, np.linspace(0.20, 0.80, 13))
            best_rss = np.inf
            best_coef = None
            best_k = qs[0]
            ones = np.ones_like(xtr1)
            for k in qs:
                Z = np.column_stack([ones, xtr1, np.maximum(0.0, xtr1 - k)])
                coef, _, _, _ = np.linalg.lstsq(Z, y_tr, rcond=None)
                res = y_tr - Z @ coef
                rss = float(res @ res)
                if rss < best_rss:
                    best_rss = rss
                    best_coef = coef
                    best_k = k
            pred = float(best_coef[0] + best_coef[1] * xte1 + best_coef[2] * max(0.0, xte1 - best_k))
        elif model_type == "isotonic_dec":
            iso = IsotonicRegression(increasing=False, out_of_bounds="clip")
            iso.fit(X_tr[:, 0], y_tr)
            pred = float(iso.predict([X_te[0, 0]])[0])
        elif model_type == "ridge_cv":
            # Exact GCV/LOO inner alpha selection (also verified against vectorized batch)
            sc = StandardScaler()
            Z_tr = sc.fit_transform(X_tr)
            Z_te = sc.transform(X_te)
            m = RidgeCV(alphas=alphas, scoring="neg_mean_squared_error").fit(Z_tr, y_tr)
            pred = float(m.predict(Z_te)[0])
        elif model_type == "enet_cv":
            sc = StandardScaler()
            Z_tr = sc.fit_transform(X_tr)
            Z_te = sc.transform(X_te)
            cv_k = min(5, len(y_tr))
            m = ElasticNetCV(
                l1_ratio=[0.2, 0.5, 0.8, 1.0],
                alphas=np.logspace(-2, 1.5, 20),
                cv=cv_k,
                max_iter=3000,
                random_state=42,
                n_jobs=1,
            ).fit(Z_tr, y_tr)
            pred = float(m.predict(Z_te)[0])
        else:
            raise ValueError(model_type)

        if clip_bounds is not None:
            pred = float(np.clip(pred, clip_bounds[0], clip_bounds[1]))
        yhat[i] = pred
    return yhat


def compute_metrics(y: np.ndarray, yhat: np.ndarray, rng: np.random.Generator, n_boot: int = 10000) -> dict:
    err = yhat - y
    abs_err = np.abs(err)
    mae = float(np.mean(abs_err))
    medae = float(np.median(abs_err))
    q25, q75 = np.quantile(abs_err, [0.25, 0.75])
    rmse = float(np.sqrt(np.mean(err ** 2)))
    max_err = float(np.max(abs_err))
    bias = float(np.mean(err))

    ss_res = float(np.sum(err ** 2))
    ss_tot = float(np.sum((y - np.mean(y)) ** 2))
    r2_oof = float(1.0 - ss_res / ss_tot) if ss_tot > 0 else np.nan
    r_val, r_p = stats.pearsonr(y, yhat) if np.std(yhat) > 1e-12 else (np.nan, np.nan)
    rho_val, rho_p = stats.spearmanr(y, yhat) if np.std(yhat) > 1e-12 else (np.nan, np.nan)

    # Bootstrap 95% CIs on out-of-fold predictions
    n = len(y)
    idx = rng.integers(0, n, size=(n_boot, n))
    b_abs = abs_err[idx]
    b_sq = (err ** 2)[idx]
    mae_lo, mae_hi = np.quantile(b_abs.mean(axis=1), [0.025, 0.975])
    med_lo, med_hi = np.quantile(np.median(b_abs, axis=1), [0.025, 0.975])
    rmse_lo, rmse_hi = np.quantile(np.sqrt(b_sq.mean(axis=1)), [0.025, 0.975])

    # Clinical tolerance bands
    w1 = float(np.mean(abs_err <= 1.0))
    w2 = float(np.mean(abs_err <= 2.0))
    w3 = float(np.mean(abs_err <= 3.0))
    w4 = float(np.mean(abs_err <= 4.0))

    # Cervical (<=7) vs Thoracolumbar (>7)
    is_cerv = (y <= 7.0).astype(int)
    pred_cerv = (yhat <= 7.0).astype(int)
    cerv_acc = float(np.mean(is_cerv == pred_cerv))
    cerv_auc = float(roc_auc_score(is_cerv, -yhat)) if len(np.unique(is_cerv)) == 2 else np.nan

    return {
        "n": int(n),
        "MAE": mae,
        "MAE_CI95_lo": float(mae_lo),
        "MAE_CI95_hi": float(mae_hi),
        "MedAE": medae,
        "MedAE_CI95_lo": float(med_lo),
        "MedAE_CI95_hi": float(med_hi),
        "AbsErr_IQR_lo": float(q25),
        "AbsErr_IQR_hi": float(q75),
        "RMSE": rmse,
        "RMSE_CI95_lo": float(rmse_lo),
        "RMSE_CI95_hi": float(rmse_hi),
        "MaxAbsErr": max_err,
        "Bias": bias,
        "OOF_R2": r2_oof,
        "OOF_Pearson_r": float(r_val),
        "OOF_Pearson_P": float(r_p),
        "OOF_Spearman_rho": float(rho_val),
        "OOF_Spearman_P": float(rho_p),
        "Within_1v_pct": 100.0 * w1,
        "Within_2v_pct": 100.0 * w2,
        "Within_3v_pct": 100.0 * w3,
        "Within_4v_pct": 100.0 * w4,
        "Cerv_vs_TL_Acc_pct": 100.0 * cerv_acc,
        "Cerv_vs_TL_AUC": cerv_auc,
    }


def loocv_ridge_batch(Y_mat: np.ndarray, X: np.ndarray, alphas: np.ndarray) -> np.ndarray:
    """Exact leak-free LOOCV with inner-fold exact LOOCV (GCV/hat-matrix) alpha selection
    vectorized across all columns of Y_mat (n x B). Mathematically identical to sklearn RidgeCV
    with leave-one-out MSE inside each outer fold, but 1000x faster because SVD per outer fold
    is computed ONCE!"""
    n, B = Y_mat.shape
    Yhat = np.empty((n, B), dtype=float)
    for i in range(n):
        tr = np.ones(n, dtype=bool)
        tr[i] = False
        X_tr = X[tr]
        X_te = X[i : i + 1]
        mu_x = X_tr.mean(axis=0)
        sd_x = X_tr.std(axis=0, ddof=0)
        sd_x = np.where(sd_x > 1e-12, sd_x, 1.0)
        Z_tr = (X_tr - mu_x) / sd_x  # (n-1, p)
        Z_te = (X_te - mu_x) / sd_x  # (1, p)

        # Center Y_tr per column (intercept is unpenalized!)
        Y_tr = Y_mat[tr]  # (n-1, B)
        mu_y = Y_tr.mean(axis=0)  # (B,)
        Yc = Y_tr - mu_y[None, :]  # (n-1, B)

        # Thin SVD of Z_tr: Z_tr = U diag(s) Vt
        U, s, Vt = np.linalg.svd(Z_tr, full_matrices=False)
        s2 = s ** 2  # (k,)
        UtYc = U.T @ Yc  # (k, B)
        z_proj = (Vt @ Z_te[0])  # (k,)

        # Exact inner-fold LOOCV MSE for each alpha via shortcut formula:
        # residual_j(a) = (y_j - yhat_j(a)) / (1 - H_jj(a)), where H(a) = (1/m)11^T + U diag(s2/(s2+a)) U^T
        m_tr = Z_tr.shape[0]
        U2 = U ** 2  # (m_tr, k)
        best_mse = np.full(B, np.inf)
        best_pred = np.zeros(B)
        for a in alphas:
            shrink = s2 / (s2 + a)  # (k,)
            # Hat diagonal including intercept: 1/m + sum_r U_jr^2 * shrink_r
            h_diag = (1.0 / m_tr) + (U2 @ shrink)  # (m_tr,)
            # Fitted centered values: U @ (shrink[:, None] * UtYc)
            fit_c = U @ (shrink[:, None] * UtYc)
            loo_res = (Yc - fit_c) / np.maximum(1.0 - h_diag[:, None], 1e-12)
            mse_a = np.mean(loo_res ** 2, axis=0)  # (B,)
            # Prediction on held-out test point i: mu_y + sum_r (s_r / (s2_r + a)) * z_proj_r * UtYc_r
            w_te = (s / (s2 + a)) * z_proj  # (k,)
            pred_a = mu_y + (w_te @ UtYc)  # (B,)
            better = mse_a < best_mse
            best_mse = np.where(better, mse_a, best_mse)
            best_pred = np.where(better, pred_a, best_pred)
        Yhat[i] = best_pred
    return Yhat


def loocv_ols1d_batch(Y_mat: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Exact vectorized 1D OLS LOOCV across B columns of Y_mat."""
    n, B = Y_mat.shape
    Yhat = np.empty((n, B), dtype=float)
    for i in range(n):
        tr = np.ones(n, dtype=bool)
        tr[i] = False
        xtr = x[tr]
        xm = xtr.mean()
        dx = xtr - xm
        denom = float(np.dot(dx, dx))
        Ytr = Y_mat[tr]
        ym = Ytr.mean(axis=0)
        slope = (dx @ (Ytr - ym[None, :])) / denom
        Yhat[i] = ym + slope * (x[i] - xm)
    return Yhat


def perm_pvalue_loocv(y: np.ndarray, X: np.ndarray, model_type: str, obs_mae: float, n_perm: int, seed: int) -> float:
    rng = np.random.default_rng(seed)
    n = len(y)
    # Build permutation matrix (n x n_perm)
    Y_perm = np.column_stack([rng.permutation(y) for _ in range(n_perm)])
    if model_type == "ols_1d":
        Yhat = loocv_ols1d_batch(Y_perm, X[:, 0])
        maes = np.mean(np.abs(Yhat - Y_perm), axis=0)
        cnt = int(np.sum(maes <= obs_mae + 1e-12))
        return float((cnt + 1) / (n_perm + 1))
    elif model_type == "ridge_cv":
        alphas = np.logspace(-2, 4, 61)
        Yhat = loocv_ridge_batch(Y_perm, X, alphas)
        maes = np.mean(np.abs(Yhat - Y_perm), axis=0)
        cnt = int(np.sum(maes <= obs_mae + 1e-12))
        return float((cnt + 1) / (n_perm + 1))
    else:
        cnt = 0
        for b in range(n_perm):
            yp = Y_perm[:, b]
            yh = loocv_predict(yp, X, model_type)
            if float(np.mean(np.abs(yh - yp))) <= obs_mae + 1e-12:
                cnt += 1
        return float((cnt + 1) / (n_perm + 1))


def main():
    P, B, p94, p93_abc, p284_all, p_alx3, G11, gene_probe_counts = load_spinal_data()
    rng = np.random.default_rng(20261121)

    # Construct feature matrices aligned to P
    score94 = P["score94"].to_numpy()[:, None]
    score94_logit = P["logitMeanBeta"].to_numpy()[:, None]
    score94_meanM = P["meanCpGM"].to_numpy()[:, None]
    score93_abc = B.loc[p93_abc].mean(axis=0).to_numpy()[:, None]
    score_alx3 = B.loc[p_alx3].mean(axis=0).to_numpy()[:, None]
    X_g11 = G11.to_numpy()
    X_g10_abc = G11[HOX5_8_ABC].to_numpy()
    X_p94 = B.loc[p94].T.to_numpy()  # (42, 94)
    X_p94_M = np.log2(np.clip(X_p94, 1e-4, 1 - 1e-4) / (1.0 - np.clip(X_p94, 1e-4, 1 - 1e-4)))
    X_p284 = B.loc[p284_all].T.to_numpy()  # (42, 284)

    model_specs = [
        ("Null_Mean_Baseline", score94, "null_mean", 0),
        ("Null_Median_Baseline", score94, "null_median", 0),
        ("HOX5_8_94CpG_MeanBeta_Linear", score94, "ols_1d", 5000),
        ("HOX5_8_94CpG_LogitBeta_Linear", score94_logit, "ols_1d", 5000),
        ("HOX5_8_94CpG_MeanMval_Linear", score94_meanM, "ols_1d", 5000),
        ("HOX5_8_94CpG_MeanBeta_Quad1D", score94, "quad_1d", 500),
        ("HOX5_8_94CpG_MeanBeta_Hinge1D", score94, "hinge_1d", 200),
        ("HOX5_8_94CpG_MeanBeta_Isotonic", score94, "isotonic_dec", 200),
        ("HOX5_8_ABC_93CpG_MeanBeta_Linear", score93_abc, "ols_1d", 5000),
        ("HOX5_8_11Genes_nonTSS_RidgeCV", X_g11, "ridge_cv", 2000),
        ("HOX5_8_10ABCGenes_nonTSS_RidgeCV", X_g10_abc, "ridge_cv", 2000),
        ("HOX5_8_94CpG_IndividualBeta_RidgeCV", X_p94, "ridge_cv", 2000),
        ("HOX5_8_94CpG_IndividualMval_RidgeCV", X_p94_M, "ridge_cv", 2000),
        ("HOX5_8_94CpG_IndividualBeta_ElasticNetCV", X_p94, "enet_cv", 0),
        ("HOX5_8_All284CpG_Beta_RidgeCV", X_p284, "ridge_cv", 2000),
        ("NegCtrl_ALX3_20CpG_MeanBeta_Linear", score_alx3, "ols_1d", 5000),
    ]

    summary_rows = []
    pred_tables = {}

    for cohort_name, mask in [
        ("All_NF2_22q_n42", np.ones(len(P), dtype=bool)),
        ("Confirmed_NF2_mut_n23", P["nf2_yes"].to_numpy(dtype=bool)),
    ]:
        subP = P.loc[mask].reset_index(drop=True)
        y = subP["vertebra"].to_numpy(dtype=float)
        pred_df = subP[["GSM", "Sample_Title", "Array_Platform", "who_grade", "nf2_mut", "22q_loss", "vertebra", "score94"]].copy()

        print(f"\n================ {cohort_name} (n={len(y)}, vertebra range {y.min():.1f}–{y.max():.1f}) ================")
        for mname, X_full, mtype, n_perm in model_specs:
            X_sub = X_full[mask]
            yhat = loocv_predict(y, X_sub, mtype)
            met = compute_metrics(y, yhat, rng)
            perm_p = perm_pvalue_loocv(y, X_sub, mtype, met["MAE"], n_perm, seed=20261121) if n_perm > 0 else np.nan
            met["Cohort"] = cohort_name
            met["Model"] = mname
            met["Perm_MAE_P"] = perm_p
            met["Perm_N"] = n_perm
            summary_rows.append(met)
            pred_df[f"pred_{mname}"] = yhat
            pred_df[f"abserr_{mname}"] = np.abs(yhat - y)

        pred_tables[cohort_name] = pred_df
        pred_df.to_csv(OUT / f"Spinal_LOOCV_Predictions_{cohort_name}.csv", index=False)

        sub_sum = pd.DataFrame([r for r in summary_rows if r["Cohort"] == cohort_name])
        cols_show = ["Model", "MAE", "MAE_CI95_lo", "MAE_CI95_hi", "MedAE", "RMSE", "OOF_R2", "OOF_Spearman_rho", "Within_2v_pct", "Within_3v_pct", "Perm_MAE_P"]
        print(sub_sum[cols_show].round(3).to_string(index=False))

    sum_df = pd.DataFrame(summary_rows)
    sum_df.to_csv(OUT / "Spinal_HOX5_8_LOOCV_Summary.csv", index=False)

    # --------------------------------------------------------------------------
    # STRATIFIED ERROR DIAGNOSTICS (Segment, Platform, Grade) & LARGEST RESIDUALS
    # --------------------------------------------------------------------------
    diag_rows = []
    key_models = [
        "HOX5_8_94CpG_MeanBeta_Linear",
        "HOX5_8_94CpG_MeanBeta_Quad1D",
        "HOX5_8_94CpG_MeanBeta_Hinge1D",
        "HOX5_8_11Genes_nonTSS_RidgeCV",
        "HOX5_8_94CpG_IndividualBeta_RidgeCV",
    ]
    for cohort_name, dfp in pred_tables.items():
        dfp = dfp.copy()
        dfp["Segment"] = np.where(dfp["vertebra"] <= 7, "Cervical (<=7)",
                         np.where(dfp["vertebra"] <= 19, "Thoracic (7.5-19)", "Lumbar (>19)"))
        for mname in key_models:
            ecol = f"abserr_{mname}"
            pcol = f"pred_{mname}"
            for grp_col, grp_val in [
                ("Segment", "Cervical (<=7)"),
                ("Segment", "Thoracic (7.5-19)"),
                ("Segment", "Lumbar (>19)"),
                ("Array_Platform", "EPIC"),
                ("Array_Platform", "HM450K"),
                ("who_grade", 1),
                ("who_grade", 2),
            ]:
                sub = dfp[dfp[grp_col] == grp_val]
                if len(sub) == 0:
                    continue
                diag_rows.append({
                    "Cohort": cohort_name, "Model": mname,
                    "Stratum_Type": grp_col, "Stratum": str(grp_val), "n": len(sub),
                    "MAE": float(sub[ecol].mean()),
                    "MedAE": float(sub[ecol].median()),
                    "RMSE": float(np.sqrt(np.mean((sub[pcol] - sub["vertebra"]) ** 2))),
                    "Mean_Bias": float((sub[pcol] - sub["vertebra"]).mean()),
                })
    diag_df = pd.DataFrame(diag_rows)
    diag_df.to_csv(OUT / "Spinal_LOOCV_Stratified_Error_Diagnostics.csv", index=False)
    print("\n=== Stratified Error Diagnostics (All NF2/22q n=42) ===")
    print(diag_df[(diag_df["Cohort"] == "All_NF2_22q_n42") & (diag_df["Model"].isin(["HOX5_8_94CpG_MeanBeta_Linear", "HOX5_8_94CpG_IndividualBeta_RidgeCV"]))].round(3).to_string(index=False))

    # Print worst 8 residuals in n=42 for Linear 94CpG mean and Individual 94CpG Ridge
    df42 = pred_tables["All_NF2_22q_n42"]
    print("\n=== Top 8 Largest Residuals (n=42, 94-CpG Mean Beta Linear) ===")
    print(df42.sort_values("abserr_HOX5_8_94CpG_MeanBeta_Linear", ascending=False)[
        ["Sample_Title", "Array_Platform", "nf2_mut", "who_grade", "vertebra", "score94",
         "pred_HOX5_8_94CpG_MeanBeta_Linear", "abserr_HOX5_8_94CpG_MeanBeta_Linear",
         "pred_HOX5_8_94CpG_IndividualBeta_RidgeCV", "abserr_HOX5_8_94CpG_IndividualBeta_RidgeCV"]
    ].head(8).round(3).to_string(index=False))

    # --------------------------------------------------------------------------
    # CROSS-PLATFORM ZERO-REFIT TEST (EPIC n=33 <-> HM450K n=9)
    # --------------------------------------------------------------------------
    print("\n=== Cross-Platform Zero-Refit Transfer (EPIC n=33 <-> HM450K n=9) ===")
    cp_rows = []
    epic_m = (P["Array_Platform"] == "EPIC").to_numpy()
    h450_m = (P["Array_Platform"] == "HM450K").to_numpy()
    y42 = P["vertebra"].to_numpy(dtype=float)

    for direction, tr_m, te_m in [("Train_EPIC33_Test_HM450K9", epic_m, h450_m), ("Train_HM450K9_Test_EPIC33", h450_m, epic_m)]:
        for mname, X_full, mtype in [
            ("HOX5_8_94CpG_MeanBeta_Linear", score94, "ols_1d"),
            ("HOX5_8_94CpG_IndividualBeta_RidgeCV", X_p94, "ridge_cv"),
            ("HOX5_8_11Genes_nonTSS_RidgeCV", X_g11, "ridge_cv"),
        ]:
            X_tr, y_tr = X_full[tr_m], y42[tr_m]
            X_te, y_te = X_full[te_m], y42[te_m]
            if mtype == "ols_1d":
                m = LinearRegression().fit(X_tr, y_tr)
                yh = m.predict(X_te)
            else:
                sc = StandardScaler()
                Z_tr = sc.fit_transform(X_tr)
                Z_te = sc.transform(X_te)
                m = RidgeCV(alphas=np.logspace(-2, 4, 61)).fit(Z_tr, y_tr)
                yh = m.predict(Z_te)
            met = compute_metrics(y_te, yh, rng)
            met["Direction"] = direction
            met["Model"] = mname
            cp_rows.append(met)
    cp_df = pd.DataFrame(cp_rows)
    cp_df.to_csv(OUT / "Spinal_CrossPlatform_ZeroRefit_Transfer.csv", index=False)
    print(cp_df[["Direction", "Model", "n", "MAE", "MAE_CI95_lo", "MAE_CI95_hi", "MedAE", "RMSE", "OOF_R2", "OOF_Spearman_rho"]].round(3).to_string(index=False))

    # --------------------------------------------------------------------------
    # FEATURE IMPORTANCE FOR 11-GENE & 94-CpG RIDGE (fitted on n=42)
    # --------------------------------------------------------------------------
    sc11 = StandardScaler().fit(X_g11)
    m11 = RidgeCV(alphas=np.logspace(-2, 4, 61)).fit(sc11.transform(X_g11), y42)
    imp11 = pd.DataFrame({
        "Gene": list(G11.columns),
        "N_nonTSS_CpGs": [int(gene_probe_counts[g]) for g in G11.columns],
        "Std_Ridge_Coef": m11.coef_,
        "Spearman_rho_with_vertebra": [float(stats.spearmanr(G11[g], y42).statistic) for g in G11.columns],
    }).sort_values("Std_Ridge_Coef")
    imp11.to_csv(OUT / "Spinal_HOX5_8_11Gene_Ridge_Weights.csv", index=False)
    print("\n=== 11-Gene HOX5-8 Ridge Standardized Weights (All n=42, alpha=%.2f) ===" % m11.alpha_)
    print(imp11.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
