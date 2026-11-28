# Strict Nested Within-Fold LOOCV Audit for Spinal Meningioma (GSE212449)
# Complete run across BOTH All_NF2_22q (n=42) and Confirmed_NF2_mut (n=23),
# plus 10,000-replicate bootstrap 95% CIs and covariate-adjusted forward hinge knot selection.

suppressPackageStartupMessages({
  library(Matrix)
})

root <- Sys.getenv("MENINGIOMA_ROOT", unset = normalizePath(".", winslash = "/"))
sp_dir <- file.path(root, "results/manuscript_audit_20261120_v2/spinal")
m17_dir <- file.path(root, "results/revision_20261117/methylation")
out_dir <- file.path(root, "results/revision_20261124_review")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

P <- read.csv(file.path(sp_dir, "fresh42_full_audit_table.csv"), stringsAsFactors = FALSE)
ann <- read.csv(file.path(sp_dir, "fresh_aligned_HOX_ALX3_annotation.csv"), stringsAsFactors = FALSE)
p94_locked <- read.csv(file.path(sp_dir, "fresh94_probe_ids.csv"), stringsAsFactors = FALSE)$Probe_ID
fdec <- read.csv(gzfile(file.path(m17_dir, "GSE212449_common_probe_filter_decisions.csv.gz")), stringsAsFactors = FALSE)

b450 <- as.matrix(read.csv(gzfile(file.path(m17_dir, "GSE212449_HM450K_target_noob_beta.csv.gz")), row.names = 1, check.names = FALSE))
bepic <- as.matrix(read.csv(gzfile(file.path(m17_dir, "GSE212449_EPIC_target_noob_beta.csv.gz")), row.names = 1, check.names = FALSE))
dp450 <- as.matrix(read.csv(gzfile(file.path(m17_dir, "GSE212449_HM450K_target_detectionP.csv.gz")), row.names = 1, check.names = FALSE))
dpepic <- as.matrix(read.csv(gzfile(file.path(m17_dir, "GSE212449_EPIC_target_detectionP.csv.gz")), row.names = 1, check.names = FALSE))
bd450 <- as.matrix(read.csv(gzfile(file.path(m17_dir, "GSE212449_HM450K_target_beads.csv.gz")), row.names = 1, check.names = FALSE))
bdepic <- as.matrix(read.csv(gzfile(file.path(m17_dir, "GSE212449_EPIC_target_beads.csv.gz")), row.names = 1, check.names = FALSE))

shared_targ <- intersect(rownames(b450), rownames(bepic))
B_all <- cbind(b450[shared_targ, , drop = FALSE], bepic[shared_targ, , drop = FALSE])
DP_all <- cbind(dp450[shared_targ, , drop = FALSE], dpepic[shared_targ, , drop = FALSE])
BD_all <- cbind(bd450[shared_targ, , drop = FALSE], bdepic[shared_targ, , drop = FALSE])

# Pure manifest-only static filter (autosomal, CpG, non-SNP MAF<0.05, non-cross-reactive; ZERO sample data used!)
static_probes <- intersect(shared_targ, fdec$Probe_ID[as.character(fdec$static_pass) %in% c("True", "TRUE", "1")])
cat("Static-passing target probes (pure manifest, zero sample lookahead):", length(static_probes), "\n")

B_full <- readRDS(file.path(sp_dir, "fresh_spinal42_391574_Noob_beta.rds"))
B_full <- as.matrix(B_full[, P$GSM, drop = FALSE])

tss_terms <- c("TSS200", "TSS1500", "5'UTR", "1stExon")
ann$is_tss <- sapply(strsplit(ifelse(is.na(ann$regions), "", ann$regions), ";"), function(v) any(v %in% tss_terms))

HOX1_4 <- c("HOXA1","HOXA2","HOXA3","HOXA4","HOXB1","HOXB2","HOXB3","HOXB4","HOXC4","HOXD1","HOXD3","HOXD4")
HOX5_8 <- c("HOXA5","HOXA6","HOXA7","HOXB5","HOXB6","HOXB7","HOXB8","HOXC5","HOXC6","HOXC8","HOXD8")
HOX5_8_ABC <- c("HOXA5","HOXA6","HOXA7","HOXB5","HOXB6","HOXB7","HOXB8","HOXC5","HOXC6","HOXC8")
HOX9_13 <- c("HOXA9","HOXA10","HOXA11","HOXA13","HOXB9","HOXB13","HOXC9","HOXC10","HOXC11","HOXC12","HOXC13","HOXD9","HOXD10","HOXD11","HOXD12","HOXD13")
ALL_HOX <- unique(c(HOX1_4, HOX5_8, HOX9_13))

cand_defs <- list(
  HOX1_4_All = list(g = HOX1_4, ctx = "All"),
  HOX1_4_TSS = list(g = HOX1_4, ctx = "TSS"),
  HOX1_4_nonTSS = list(g = HOX1_4, ctx = "nonTSS"),
  HOX5_8_All = list(g = HOX5_8, ctx = "All"),
  HOX5_8_TSS = list(g = HOX5_8, ctx = "TSS"),
  HOX5_8_nonTSS = list(g = HOX5_8, ctx = "nonTSS"),
  HOX5_8_ABC_All = list(g = HOX5_8_ABC, ctx = "All"),
  HOX5_8_ABC_TSS = list(g = HOX5_8_ABC, ctx = "TSS"),
  HOX5_8_ABC_nonTSS = list(g = HOX5_8_ABC, ctx = "nonTSS"),
  HOX9_13_All = list(g = HOX9_13, ctx = "All"),
  HOX9_13_TSS = list(g = HOX9_13, ctx = "TSS"),
  HOX9_13_nonTSS = list(g = HOX9_13, ctx = "nonTSS"),
  All39HOX_All = list(g = ALL_HOX, ctx = "All"),
  All39HOX_TSS = list(g = ALL_HOX, ctx = "TSS"),
  All39HOX_nonTSS = list(g = ALL_HOX, ctx = "nonTSS"),
  ALX3_All = list(g = c("ALX3"), ctx = "All")
)

get_mod_probes <- function(valid_probes, g, ctx) {
  sub <- ann[ann$Gene %in% g & ann$Probe_ID %in% valid_probes, ]
  if (ctx == "nonTSS") sub <- sub[!sub$is_tss, ]
  if (ctx == "TSS") sub <- sub[sub$is_tss, ]
  sort(unique(sub$Probe_ID))
}

loo_1d_mae_mse <- function(x, y) {
  m <- length(y)
  xm <- mean(x); ym <- mean(y)
  dx <- x - xm; dy <- y - ym
  sxx <- sum(dx^2)
  if (sxx < 1e-12) return(c(mae = mean(abs(y - ym)), mse = mean(dy^2)))
  b1 <- sum(dx * dy) / sxx
  b0 <- ym - b1 * xm
  fit <- b0 + b1 * x
  h <- (1 / m) + (dx^2 / sxx)
  loo_err <- (y - fit) / pmax(1 - h, 1e-8)
  c(mae = mean(abs(loo_err)), mse = mean(loo_err^2))
}

ridge_cv_predict_1 <- function(X_tr, y_tr, x_te, alphas = 10^seq(-2, 4, length.out = 61)) {
  m <- nrow(X_tr)
  mu_x <- colMeans(X_tr)
  sd_x <- apply(X_tr, 2, function(v) sqrt(mean((v - mean(v))^2)))
  sd_x[sd_x < 1e-12] <- 1.0
  Z_tr <- sweep(sweep(X_tr, 2, mu_x, "-"), 2, sd_x, "/")
  z_te <- (x_te - mu_x) / sd_x
  mu_y <- mean(y_tr)
  yc <- y_tr - mu_y
  sv <- svd(Z_tr)
  U <- sv$u; s <- sv$d; V <- sv$v
  s2 <- s^2
  Uty <- as.numeric(t(U) %*% yc)
  z_proj <- as.numeric(t(V) %*% z_te)
  U2 <- U^2
  best_mse <- Inf
  best_pred <- mu_y
  for (a in alphas) {
    sh <- s2 / (s2 + a)
    h_diag <- (1 / m) + as.numeric(U2 %*% sh)
    fit_c <- as.numeric(U %*% (sh * Uty))
    loo_res <- (yc - fit_c) / pmax(1 - h_diag, 1e-12)
    mse_a <- mean(loo_res^2)
    if (mse_a < best_mse) {
      best_mse <- mse_a
      w_te <- (s / (s2 + a)) * z_proj
      best_pred <- mu_y + sum(w_te * Uty)
    }
  }
  best_pred
}

run_nested_suite <- function(sub_idx, cohort_name) {
  gsms <- P$GSM[sub_idx]
  y <- P$vertebra[sub_idx]
  n <- length(y)
  B_sub_targ <- B_all[static_probes, gsms, drop = FALSE]
  DP_sub <- DP_all[static_probes, gsms, drop = FALSE]
  BD_sub <- BD_all[static_probes, gsms, drop = FALSE]
  plat_sub <- P$Array_Platform[sub_idx]
  epic_sub <- P$Plat_EPIC[sub_idx]
  grade_sub <- P$Grade_High[sub_idx]
  age_sub <- P$age[sub_idx]
  sex_sub <- P$Sex_M[sub_idx]
  B_sub_full <- B_full[, gsms, drop = FALSE]
  M_sub_full <- log2(pmax(B_sub_full, 1e-6) / pmax(1 - B_sub_full, 1e-6))

  beta94_vec <- colMeans(B_all[p94_locked, gsms, drop = FALSE])

  pred_locked94 <- numeric(n)
  pred_within_qc_hox58 <- numeric(n)
  n_probes_within_qc <- integer(n)
  pred_nested_16mod_mae <- numeric(n)
  chosen_mod_mae <- character(n)
  pred_nested_16mod_mse <- numeric(n)
  chosen_mod_mse <- character(n)
  pred_ewas_top50_mean <- numeric(n)
  pred_ewas_top50_ridge <- numeric(n)
  pred_ewas_top100_ridge <- numeric(n)
  pred_ewas_fdr05_ridge <- numeric(n)
  ewas_fdr05_count <- integer(n)
  pred_ewas_nestedK_ridge <- numeric(n)
  chosen_ewas_K <- integer(n)
  pred_v_direct_betaknot <- numeric(n)

  # Forward beta ~ vertebra (+ covariates vs unadjusted)
  oof_beta_lin_unadj <- numeric(n)
  oof_beta_hinge_fixedT3_unadj <- numeric(n)
  oof_beta_hinge_nested_unadj <- numeric(n)
  chosen_vknot_unadj <- numeric(n)

  oof_beta_lin_cov <- numeric(n)
  oof_beta_hinge_fixedT3_cov <- numeric(n)
  oof_beta_hinge_nested_cov <- numeric(n)
  chosen_vknot_cov <- numeric(n)

  for (i in seq_len(n)) {
    tr <- setdiff(seq_len(n), i)
    y_tr <- y[tr]

    # (A) Locked 94-CpG linear
    x_tr94 <- beta94_vec[tr]
    fit94 <- lm(y_tr ~ x_tr94)
    pred_locked94[i] <- coef(fit94)[1] + coef(fit94)[2] * beta94_vec[i]

    # (B) STRICT Within-Fold Technical Probe QC (pure static manifest + detP<=0.01 & beads>=3 in >=95% of N-1 fold per platform)
    tr_epic <- tr[grepl("EPIC|21145", plat_sub[tr], ignore.case = TRUE)]
    tr_450 <- setdiff(tr, tr_epic)
    if (length(tr_epic) > 0 && length(tr_450) > 0) {
      ok_e <- (rowMeans(DP_sub[, tr_epic, drop = FALSE] <= 0.01, na.rm = TRUE) >= 0.95) &
              (rowMeans(BD_sub[, tr_epic, drop = FALSE] >= 3, na.rm = TRUE) >= 0.95)
      ok_4 <- (rowMeans(DP_sub[, tr_450, drop = FALSE] <= 0.01, na.rm = TRUE) >= 0.95) &
              (rowMeans(BD_sub[, tr_450, drop = FALSE] >= 3, na.rm = TRUE) >= 0.95)
      fold_probes <- static_probes[ok_e & ok_4]
    } else {
      ok_all <- (rowMeans(DP_sub[, tr, drop = FALSE] <= 0.01, na.rm = TRUE) >= 0.95) &
                (rowMeans(BD_sub[, tr, drop = FALSE] >= 3, na.rm = TRUE) >= 0.95)
      fold_probes <- static_probes[ok_all]
    }
    p_h58_fold <- get_mod_probes(fold_probes, HOX5_8, "nonTSS")
    n_probes_within_qc[i] <- length(p_h58_fold)
    x_fold <- colMeans(B_sub_targ[p_h58_fold, , drop = FALSE])
    fit_f <- lm(y_tr ~ x_fold[tr])
    pred_within_qc_hox58[i] <- coef(fit_f)[1] + coef(fit_f)[2] * x_fold[i]

    # (C) STRICT Within-Fold Selection Across All 16 Candidate (Module x Context) Definitions!
    best_mae <- Inf; best_nm_mae <- ""
    best_mse <- Inf; best_nm_mse <- ""
    mod_vecs <- list()
    for (nm in names(cand_defs)) {
      pr <- get_mod_probes(fold_probes, cand_defs[[nm]]$g, cand_defs[[nm]]$ctx)
      if (length(pr) == 0) next
      xv <- colMeans(B_sub_targ[pr, , drop = FALSE])
      mod_vecs[[nm]] <- xv
      sc_in <- loo_1d_mae_mse(xv[tr], y_tr)
      if (sc_in["mae"] < best_mae) { best_mae <- sc_in["mae"]; best_nm_mae <- nm }
      if (sc_in["mse"] < best_mse) { best_mse <- sc_in["mse"]; best_nm_mse <- nm }
    }
    chosen_mod_mae[i] <- best_nm_mae
    xv_m <- mod_vecs[[best_nm_mae]]
    fm <- lm(y_tr ~ xv_m[tr])
    pred_nested_16mod_mae[i] <- coef(fm)[1] + coef(fm)[2] * xv_m[i]

    chosen_mod_mse[i] <- best_nm_mse
    xv_s <- mod_vecs[[best_nm_mse]]
    fs <- lm(y_tr ~ xv_s[tr])
    pred_nested_16mod_mse[i] <- coef(fs)[1] + coef(fs)[2] * xv_s[i]

    # (D) Unbiased Genome-Wide 391,574-CpG EWAS inside N-1 training fold!
    yc_tr <- y_tr - mean(y_tr)
    M_tr <- M_sub_full[, tr, drop = FALSE]
    Mc <- M_tr - rowMeans(M_tr)
    denom <- sqrt(rowSums(Mc^2) * sum(yc_tr^2))
    r_tr <- as.numeric((Mc %*% yc_tr) / pmax(denom, 1e-12))
    df_tr <- length(tr) - 2
    t_tr <- r_tr * sqrt(df_tr / pmax(1 - r_tr^2, 1e-12))
    p_tr <- 2 * pt(-abs(t_tr), df = df_tr)
    q_tr <- p.adjust(p_tr, method = "BH")
    ord_p <- order(p_tr)

    top50 <- ord_p[1:50]
    B50_tr <- t(B_sub_full[top50, tr, drop = FALSE])
    b50_te <- B_sub_full[top50, i]
    sgn50 <- sign(r_tr[top50])
    mu50 <- colMeans(B50_tr); sd50 <- apply(B50_tr, 2, sd); sd50[sd50 < 1e-12] <- 1
    s50_tr <- rowMeans(sweep(sweep(B50_tr, 2, mu50, "-"), 2, sd50, "/") %*% diag(sgn50))
    s50_te <- mean(((b50_te - mu50) / sd50) * sgn50)
    f50 <- lm(y_tr ~ s50_tr)
    pred_ewas_top50_mean[i] <- coef(f50)[1] + coef(f50)[2] * s50_te

    pred_ewas_top50_ridge[i] <- ridge_cv_predict_1(B50_tr, y_tr, b50_te)
    top100 <- ord_p[1:100]
    pred_ewas_top100_ridge[i] <- ridge_cv_predict_1(t(B_sub_full[top100, tr, drop = FALSE]), y_tr, B_sub_full[top100, i])

    fdr_idx <- which(q_tr < 0.05)
    ewas_fdr05_count[i] <- length(fdr_idx)
    use_idx <- if (length(fdr_idx) >= 5) fdr_idx else ord_p[1:20]
    pred_ewas_fdr05_ridge[i] <- ridge_cv_predict_1(t(B_sub_full[use_idx, tr, drop = FALSE]), y_tr, B_sub_full[use_idx, i])

    Ks <- c(25L, 50L, 100L, 250L)
    best_k_mse <- Inf; best_k <- 50L; best_k_pred <- mean(y_tr)
    for (K in Ks) {
      tk <- ord_p[1:K]
      X_k <- t(B_sub_full[tk, tr, drop = FALSE])
      x_kte <- B_sub_full[tk, i]
      m_tr <- nrow(X_k)
      mux <- colMeans(X_k); sdx <- apply(X_k, 2, function(v) sqrt(mean((v - mean(v))^2))); sdx[sdx < 1e-12] <- 1
      Zk <- sweep(sweep(X_k, 2, mux, "-"), 2, sdx, "/")
      zk_te <- (x_kte - mux) / sdx
      sv <- svd(Zk); s2 <- sv$d^2; Uty <- as.numeric(t(sv$u) %*% yc_tr); z_proj <- as.numeric(t(sv$v) %*% zk_te); U2 <- sv$u^2
      for (a in 10^seq(-2, 4, length.out = 41)) {
        sh <- s2 / (s2 + a)
        h_diag <- (1 / m_tr) + as.numeric(U2 %*% sh)
        fit_c <- as.numeric(sv$u %*% (sh * Uty))
        mse_a <- mean(((yc_tr - fit_c) / pmax(1 - h_diag, 1e-12))^2)
        if (mse_a < best_k_mse) {
          best_k_mse <- mse_a
          best_k <- K
          best_k_pred <- mean(y_tr) + sum(((sv$d / (s2 + a)) * z_proj) * Uty)
        }
      }
    }
    chosen_ewas_K[i] <- best_k
    pred_ewas_nestedK_ridge[i] <- best_k_pred

    # (E) Hinge Breakpoint Audit
    # E1: Unadjusted forward beta ~ vertebra
    fl_b <- lm(x_tr94 ~ y_tr)
    oof_beta_lin_unadj[i] <- coef(fl_b)[1] + coef(fl_b)[2] * y[i]
    h10_tr <- pmax(0, y_tr - 10)
    fh10 <- lm(x_tr94 ~ y_tr + h10_tr)
    oof_beta_hinge_fixedT3_unadj[i] <- coef(fh10)[1] + coef(fh10)[2] * y[i] + coef(fh10)[3] * max(0, y[i] - 10)

    cand_vk <- seq(5.0, 16.0, by = 0.5)
    best_vrss <- Inf; best_vk <- 10.0; best_fvk <- NULL
    for (vk in cand_vk) {
      if (sum(y_tr <= vk) < 4 || sum(y_tr > vk) < 4) next
      hk <- pmax(0, y_tr - vk)
      fvk <- lm(x_tr94 ~ y_tr + hk)
      rss <- sum(residuals(fvk)^2)
      if (rss < best_vrss) { best_vrss <- rss; best_vk <- vk; best_fvk <- fvk }
    }
    chosen_vknot_unadj[i] <- best_vk
    oof_beta_hinge_nested_unadj[i] <- coef(best_fvk)[1] + coef(best_fvk)[2] * y[i] + coef(best_fvk)[3] * max(0, y[i] - best_vk)

    # E2: Covariate-adjusted forward beta ~ vertebra + grade + epic + age + sex (exact Section 1 specification!)
    df_cov <- data.frame(b = beta94_vec, v = y, g = grade_sub, ep = epic_sub, ag = age_sub, sx = sex_sub)
    fl_c <- lm(b ~ v + g + ep + ag + sx, data = df_cov[tr, ])
    oof_beta_lin_cov[i] <- predict(fl_c, newdata = df_cov[i, ])

    df_cov$h10 <- pmax(0, df_cov$v - 10)
    fh10_c <- lm(b ~ v + h10 + g + ep + ag + sx, data = df_cov[tr, ])
    oof_beta_hinge_fixedT3_cov[i] <- predict(fh10_c, newdata = df_cov[i, ])

    best_crss <- Inf; best_cvk <- 10.0; best_cfvk <- NULL
    for (vk in cand_vk) {
      if (sum(y_tr <= vk) < 4 || sum(y_tr > vk) < 4) next
      df_cov$hk <- pmax(0, df_cov$v - vk)
      fvk_c <- lm(b ~ v + hk + g + ep + ag + sx, data = df_cov[tr, ])
      rss <- sum(residuals(fvk_c)^2)
      if (rss < best_crss) { best_crss <- rss; best_cvk <- vk; best_cfvk <- fvk_c }
    }
    chosen_vknot_cov[i] <- best_cvk
    df_cov$hk <- pmax(0, df_cov$v - best_cvk)
    oof_beta_hinge_nested_cov[i] <- predict(best_cfvk, newdata = df_cov[i, ])

    # E3: Direct inverse hinge v ~ beta (beta-knot selected inside N-1 fold)
    qs <- quantile(x_tr94, probs = seq(0.20, 0.80, length.out = 13))
    best_irss <- Inf; best_bk <- qs[1]; best_ifit <- NULL
    for (bk in qs) {
      hb <- pmax(0, x_tr94 - bk)
      ifit <- lm(y_tr ~ x_tr94 + hb)
      rss <- sum(residuals(ifit)^2)
      if (rss < best_irss) { best_irss <- rss; best_bk <- bk; best_ifit <- ifit }
    }
    pred_v_direct_betaknot[i] <- coef(best_ifit)[1] + coef(best_ifit)[2] * beta94_vec[i] + coef(best_ifit)[3] * max(0, beta94_vec[i] - best_bk)
  }

  ss_tot_b <- sum((beta94_vec - mean(beta94_vec))^2)
  mk_fwd <- function(lbl, yh, ks) {
    data.frame(
      Cohort = cohort_name, Model = lbl,
      OOF_MAE_beta = mean(abs(yh - beta94_vec)),
      OOF_RMSE_beta = sqrt(mean((yh - beta94_vec)^2)),
      OOF_R2_beta = 1 - sum((yh - beta94_vec)^2) / ss_tot_b,
      Chosen_Knot_Summary = ks, stringsAsFactors = FALSE
    )
  }
  fwd_df <- rbind(
    mk_fwd("Unadj_Forward_Linear", oof_beta_lin_unadj, "None"),
    mk_fwd("Unadj_Forward_FixedT3_v10", oof_beta_hinge_fixedT3_unadj, "Fixed v=10"),
    mk_fwd("Unadj_Forward_NestedKnot", oof_beta_hinge_nested_unadj,
           paste0("mode=", names(sort(table(chosen_vknot_unadj), decreasing=TRUE))[1], " (", min(chosen_vknot_unadj), "-", max(chosen_vknot_unadj), ")")),
    mk_fwd("CovAdj_Forward_Linear", oof_beta_lin_cov, "None"),
    mk_fwd("CovAdj_Forward_FixedT3_v10", oof_beta_hinge_fixedT3_cov, "Fixed v=10"),
    mk_fwd("CovAdj_Forward_NestedKnot", oof_beta_hinge_nested_cov,
           paste0("mode=", names(sort(table(chosen_vknot_cov), decreasing=TRUE))[1], " (", min(chosen_vknot_cov), "-", max(chosen_vknot_cov), ")"))
  )

  pred_df <- data.frame(
    GSM = gsms, vertebra = y,
    pred_Locked94_Linear = pred_locked94,
    pred_WithinFoldQC_HOX58_Linear = pred_within_qc_hox58,
    n_probes_WithinFoldQC = n_probes_within_qc,
    pred_Nested16Modules_byInnerMAE = pred_nested_16mod_mae,
    chosen_Module_byInnerMAE = chosen_mod_mae,
    pred_Nested16Modules_byInnerMSE = pred_nested_16mod_mse,
    chosen_Module_byInnerMSE = chosen_mod_mse,
    pred_NestedEWAS391k_Top50_MeanOLS = pred_ewas_top50_mean,
    pred_NestedEWAS391k_Top50_RidgeCV = pred_ewas_top50_ridge,
    pred_NestedEWAS391k_Top100_RidgeCV = pred_ewas_top100_ridge,
    pred_NestedEWAS391k_FDR05_RidgeCV = pred_ewas_fdr05_ridge,
    n_EWAS_FDR05_inFold = ewas_fdr05_count,
    pred_NestedEWAS391k_InnerSelectedK_RidgeCV = pred_ewas_nestedK_ridge,
    chosen_EWAS_K = chosen_ewas_K,
    pred_InverseHinge_NestedBetaKnot = pred_v_direct_betaknot,
    chosen_Unadj_vKnot = chosen_vknot_unadj,
    chosen_CovAdj_vKnot = chosen_vknot_cov,
    stringsAsFactors = FALSE
  )
  list(pred = pred_df, fwd = fwd_df)
}

nf2_mask <- as.character(P$nf2_yes) %in% c("True", "TRUE", "1")
cat("Confirmed NF2-mut count:", sum(nf2_mask), "\n")
res42 <- run_nested_suite(seq_len(nrow(P)), "All_NF2_22q_n42")
res23 <- run_nested_suite(which(nf2_mask), "Confirmed_NF2_mut_n23")

write.csv(res42$pred, file.path(out_dir, "Spinal_Nested_LOOCV_Predictions_n42.csv"), row.names = FALSE)
write.csv(res23$pred, file.path(out_dir, "Spinal_Nested_LOOCV_Predictions_n23.csv"), row.names = FALSE)
fwd_all <- rbind(res42$fwd, res23$fwd)
write.csv(fwd_all, file.path(out_dir, "Spinal_Forward_Beta_Hinge_Nested_LOOCV.csv"), row.names = FALSE)

# Compute 10,000-replicate bootstrap 95% CIs (fixed seed=20261124)
set.seed(20261124)
summarize_boot <- function(df, cohort_lbl, B = 10000L) {
  y <- df$vertebra
  n <- length(y)
  b_idx <- matrix(sample.int(n, n * B, replace = TRUE), nrow = B, ncol = n)
  pcols <- grep("^pred_", colnames(df), value = TRUE)
  rows <- lapply(pcols, function(cn) {
    yh <- df[[cn]]
    err <- yh - y
    ae <- abs(err)
    sq <- err^2
    b_mae <- rowMeans(matrix(ae[b_idx], nrow = B, ncol = n))
    b_med <- apply(matrix(ae[b_idx], nrow = B, ncol = n), 1, median)
    b_rmse <- sqrt(rowMeans(matrix(sq[b_idx], nrow = B, ncol = n)))
    ci_mae <- quantile(b_mae, c(0.025, 0.975))
    ci_med <- quantile(b_med, c(0.025, 0.975))
    ci_rmse <- quantile(b_rmse, c(0.025, 0.975))
    data.frame(
      Cohort = cohort_lbl,
      Model = sub("^pred_", "", cn),
      n = n,
      MAE = mean(ae),
      MAE_CI95_lo = as.numeric(ci_mae[1]),
      MAE_CI95_hi = as.numeric(ci_mae[2]),
      MedAE = median(ae),
      MedAE_CI95_lo = as.numeric(ci_med[1]),
      MedAE_CI95_hi = as.numeric(ci_med[2]),
      RMSE = sqrt(mean(sq)),
      RMSE_CI95_lo = as.numeric(ci_rmse[1]),
      RMSE_CI95_hi = as.numeric(ci_rmse[2]),
      OOF_R2 = 1 - sum(sq) / sum((y - mean(y))^2),
      OOF_Pearson_r = cor(y, yh, method = "pearson"),
      OOF_Spearman_rho = cor(y, yh, method = "spearman"),
      Within_2v_pct = 100 * mean(ae <= 2.0),
      Within_3v_pct = 100 * mean(ae <= 3.0),
      Within_4v_pct = 100 * mean(ae <= 4.0),
      Cerv_vs_TL_Acc_pct = 100 * mean((y <= 7) == (yh <= 7)),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

sum_boot <- rbind(summarize_boot(res42$pred, "All_NF2_22q_n42"), summarize_boot(res23$pred, "Confirmed_NF2_mut_n23"))
write.csv(sum_boot, file.path(out_dir, "TableS11d_Spinal_Nested_Selection_LOOCV.csv"), row.names = FALSE)

cat("\n=== FORWARD BETA ~ VERTEBRA NESTED KNOT LOOCV ===\n")
print(fwd_all)
cat("\n=== COMPLETE NESTED LOOCV SUMMARY (n=42 & n=23) ===\n")
print(sum_boot[, c("Cohort", "Model", "MAE", "MAE_CI95_lo", "MAE_CI95_hi", "MedAE", "OOF_R2", "OOF_Spearman_rho", "Within_3v_pct", "Cerv_vs_TL_Acc_pct")])
cat("\n=== n=42 WithinFoldQC probe counts ===\n")
print(table(res42$pred$n_probes_WithinFoldQC))
cat("\n=== n=23 WithinFoldQC probe counts ===\n")
print(table(res23$pred$n_probes_WithinFoldQC))
cat("\n=== n=23 CHOSEN MODULES (INNER MAE) ===\n")
print(table(res23$pred$chosen_Module_byInnerMAE))
cat("\n=== n=23 CHOSEN MODULES (INNER MSE) ===\n")
print(table(res23$pred$chosen_Module_byInnerMSE))
cat("\n=== n=42 CovAdj CHOSEN V-KNOT ===\n")
print(table(res42$pred$chosen_CovAdj_vKnot))
