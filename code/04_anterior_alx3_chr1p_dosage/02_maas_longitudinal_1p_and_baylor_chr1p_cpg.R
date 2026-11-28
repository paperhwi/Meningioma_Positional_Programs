# ==============================================================================
# Script 02:
#   A) Maas et al. (GSE313693) 5 longitudinal patients (TLGXWA, MPYEXU, MZCK3P,
#      4CHH4R, RS58XZ) + all 26 specimens:
#      - Per-specimen neoplastic vs paired non-neoplastic (macrophage+lymphocyte+
#        endothelial+mast) chromosomal arm RNA expression ratios (chr1p, chr1p13.3,
#        chr1q, chr22q, chr14q, chr6q, chr10q) AND direct tumor2/tumor1 neoplastic
#        ratios + gene-level chr1p background median shift vs ALX3, UBL4B, SLC6A17,
#        MKI67, TOP2A!
#      - Also single-nucleus chr1p and chr22q UMI-fraction Wilcoxon tests comparing
#        tumor2 vs tumor1 within each of the 5 longitudinal patients!
#   B) Baylor raw-IDAT chr1p background CpG methylation across all 58 anterior
#      tumors (from saved Noob batch_001_010..batch_101_110.rds checkpoints):
#      - Compare ALX3 CpG beta shift against ALL clean chr1p CpGs (overall,
#        Island, Shore, TSS, non-TSS) and chr1p13.3 CpGs (excluding ALX3),
#        plus UBL4B and SLC6A17 CpGs!
# ==============================================================================
suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
  library(data.table)
})

root <- Sys.getenv("MENINGIOMA_ROOT", unset = normalizePath(".", winslash = "/"))
out  <- file.path(root, "results/revision_20261121_dosage")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# PART A: MAAS GSE313693 ALL 26 SPECIMENS & 5 LONGITUDINAL PAIRS CHR1P ANALYSIS
# ------------------------------------------------------------------------------
cat("=== PART A: MAAS GSE313693 LONGITUDINAL & COHORT CHR1P ARM PROXY ===\n")
coords <- fread(file.path(out, "hg38_gene_coords.csv"))
obj <- readRDS(file.path(root, "data/followup_2_3_20261116/Maas2026_seurat_single_cell.rds"))
md <- obj@meta.data
cts <- GetAssayData(obj, assay = "RNA", slot = "counts")
stopifnot(identical(colnames(cts), rownames(md)))
md$patient <- sub("_tumor[0-9]+$", "", md$orig.ident)
md$tot_umi <- as.numeric(Matrix::colSums(cts))

genes_rds <- rownames(cts)
cm <- coords[match(genes_rds, coords$Gene), ]
chr_vec <- cm$Chr
pos_vec <- cm$Start

# Define chromosomal arms (hg38 centromeres)
# Diploid reference autosomes: chr2-21 excluding chr6q, chr10q, chr14q (common meningioma losses)
is_chr1p    <- !is.na(chr_vec) & chr_vec == "1"  & pos_vec < 121700000
is_chr1p13  <- !is.na(chr_vec) & chr_vec == "1"  & pos_vec >= 107000000 & pos_vec <= 111000000
is_chr1q    <- !is.na(chr_vec) & chr_vec == "1"  & pos_vec >= 125000000
is_chr22q   <- !is.na(chr_vec) & chr_vec == "22" & pos_vec >= 15000000
is_chr14q   <- !is.na(chr_vec) & chr_vec == "14" & pos_vec >= 18200000
is_chr6q    <- !is.na(chr_vec) & chr_vec == "6"  & pos_vec >= 60000000
is_chr10q   <- !is.na(chr_vec) & chr_vec == "10" & pos_vec >= 41500000
is_chr2_21_clean <- !is.na(chr_vec) & chr_vec %in% as.character(c(2,3,4,5,7,8,9,11,12,13,15,16,17,18,19,20,21))
is_all_auto_2_21 <- !is.na(chr_vec) & chr_vec %in% as.character(2:21)

# Expressed genes (>=2% of cells across cohort) for clean arm ratios & gene-level chr1p median
cell_expr_rate <- Matrix::rowMeans(cts > 0)
expr_ok <- cell_expr_rate >= 0.02
cat(sprintf("Maas RDS genes=%d, expressed>=2%%=%d; chr1p_expr=%d, chr1p13.3_expr=%d, chr22q_expr=%d, chr14q_expr=%d\n",
            nrow(cts), sum(expr_ok), sum(is_chr1p & expr_ok), sum(is_chr1p13 & expr_ok),
            sum(is_chr22q & expr_ok), sum(is_chr14q & expr_ok)))

arms <- list(
  chr1p    = which(is_chr1p & expr_ok),
  chr1p13  = which(is_chr1p13 & expr_ok),
  chr1q    = which(is_chr1q & expr_ok),
  chr22q   = which(is_chr22q & expr_ok),
  chr14q   = which(is_chr14q & expr_ok),
  chr6q    = which(is_chr6q & expr_ok),
  chr10q   = which(is_chr10q & expr_ok)
)
ref_idx <- which(is_chr2_21_clean & expr_ok)

# Per-cell UMI fractions for single-nucleus Wilcoxon tests
tot_ref_cell <- as.numeric(Matrix::colSums(cts[ref_idx, , drop = FALSE]))
f_1p_cell    <- as.numeric(Matrix::colSums(cts[arms$chr1p, , drop = FALSE])) / pmax(tot_ref_cell, 1)
f_1q_cell    <- as.numeric(Matrix::colSums(cts[arms$chr1q, , drop = FALSE])) / pmax(tot_ref_cell, 1)
f_22q_cell   <- as.numeric(Matrix::colSums(cts[arms$chr22q, , drop = FALSE])) / pmax(tot_ref_cell, 1)
f_14q_cell   <- as.numeric(Matrix::colSums(cts[arms$chr14q, , drop = FALSE])) / pmax(tot_ref_cell, 1)

# Cohort-wide diploid reference (all non-neoplastic nuclei pooled across 26 specimens, AND within-specimen non-neoplastic!)
non_neo_all <- which(md$merged_annot != "neoplastic")
cohort_ref_cpm <- 1e6 * Matrix::rowSums(cts[, non_neo_all, drop = FALSE]) / sum(md$tot_umi[non_neo_all])
cohort_arm_frac <- sapply(arms, function(ix) sum(cts[ix, non_neo_all]) / sum(cts[ref_idx, non_neo_all]))

# Per-specimen summary across ALL 26 specimens
key_genes <- c("ALX3", "UBL4B", "SLC6A17", "ALX4", "TFAP2B", "MKI67", "TOP2A", "FOXM1", "BIRC5", "NF2", "HOXB2", "HOXB3")
key_genes <- intersect(key_genes, genes_rds)
chr1p_bg_idx <- setdiff(arms$chr1p, which(genes_rds %in% c("ALX3", "UBL4B", "SLC6A17")))

# Also compute per-specimen neoplastic pseudobulk CPM for all chr1p expressed genes
spec_list <- sort(unique(md$orig.ident))
spec_rows <- list()
neo_cpm_mat <- matrix(NA_real_, nrow = nrow(cts), ncol = length(spec_list), dimnames = list(genes_rds, spec_list))

for (si in seq_along(spec_list)) {
  s <- spec_list[si]
  ix_neo <- which(md$orig.ident == s & md$merged_annot == "neoplastic")
  ix_ref <- which(md$orig.ident == s & md$merged_annot != "neoplastic")
  tot_neo <- sum(md$tot_umi[ix_neo])
  tot_non <- sum(md$tot_umi[ix_ref])
  rs_neo <- as.numeric(Matrix::rowSums(cts[, ix_neo, drop = FALSE]))
  neo_cpm_mat[, si] <- 1e6 * rs_neo / tot_neo

  # Method 1: Neoplastic arm UMI fraction vs SAME-SPECIMEN non-neoplastic (if >=30 non-neoplastic nuclei), plus vs cohort non-neoplastic
  neo_ref_sum <- sum(rs_neo[ref_idx])
  non_rs <- if (length(ix_ref) > 0) as.numeric(Matrix::rowSums(cts[, ix_ref, drop = FALSE])) else rep(NA_real_, nrow(cts))
  non_ref_sum <- if (length(ix_ref) > 0) sum(non_rs[ref_idx]) else NA_real_

  # Method 2: Gene-level median log2(neo_CPM+1 / ref_CPM+1) centered by median across diploid ref_idx genes!
  non_cpm <- if (length(ix_ref) >= 20) (1e6 * non_rs / tot_non) else cohort_ref_cpm
  # Keep genes expressed >=10 CPM in ref for clean gene-level median log2 ratio
  ok_g <- non_cpm >= 10
  l2r_g <- log2((neo_cpm_mat[, si] + 1) / (non_cpm + 1))
  med_ref_shift <- median(l2r_g[intersect(ref_idx, which(ok_g))], na.rm = TRUE)
  l2r_centered <- l2r_g - med_ref_shift

  arm_vals <- list()
  for (an in names(arms)) {
    f_neo <- sum(rs_neo[arms[[an]]]) / neo_ref_sum
    f_non <- if (length(ix_ref) >= 20 && non_ref_sum > 0) sum(non_rs[arms[[an]]]) / non_ref_sum else NA_real_
    arm_vals[[paste0("umi_log2_vs_ownNonNeo_", an)]] <- if (!is.na(f_non) && f_non > 0) log2(f_neo / f_non) else NA_real_
    arm_vals[[paste0("umi_log2_vs_cohortNonNeo_", an)]] <- log2(f_neo / cohort_arm_frac[[an]])
    g_use <- intersect(arms[[an]], which(ok_g))
    arm_vals[[paste0("geneMed_log2_", an)]] <- if (length(g_use) >= 5) median(l2r_centered[g_use], na.rm = TRUE) else NA_real_
  }

  # Cell-level median 1p and 22q fraction in neoplastic cells
  c1p_med <- median(f_1p_cell[ix_neo], na.rm = TRUE)
  c22_med <- median(f_22q_cell[ix_neo], na.rm = TRUE)

  # Key gene CPMs
  kg <- setNames(neo_cpm_mat[key_genes, si], paste0("CPM_", key_genes))

  spec_rows[[si]] <- c(
    list(
      sample = s,
      patient = unique(md$patient[ix_neo])[1],
      MC_rds = paste(unique(md$MC[ix_neo]), collapse = ";"),
      WHO_rds = paste(unique(md$WHO[ix_neo]), collapse = ";"),
      n_neo = length(ix_neo),
      n_nonNeo = length(ix_ref),
      neo_tot_umi = tot_neo,
      cell_med_f1p = c1p_med,
      cell_med_f22q = c22_med
    ),
    arm_vals,
    as.list(kg)
  )
}
spec_df <- rbindlist(spec_rows, fill = TRUE)
fwrite(spec_df, file.path(out, "Maas26_all_specimens_chr1p_arm_proxy.csv"))

# Print 5 longitudinal patients in FULL detail + direct tumor2 vs tumor1 comparison!
long_pats <- c("TLGXWA", "MPYEXU", "MZCK3P", "4CHH4R", "RS58XZ")
cat("\n--- 5 LONGITUDINAL PATIENTS: SPECIMEN-BY-SPECIMEN ARM RATIOS & KEY GENES ---\n")
print(spec_df[patient %in% long_pats, .(
  sample, MC_rds, WHO_rds, n_neo, n_nonNeo,
  chr1p_own = round(umi_log2_vs_ownNonNeo_chr1p, 3),
  chr1p_coh = round(umi_log2_vs_cohortNonNeo_chr1p, 3),
  chr1p_gMed = round(geneMed_log2_chr1p, 3),
  chr1q_coh = round(umi_log2_vs_cohortNonNeo_chr1q, 3),
  chr22q_coh = round(umi_log2_vs_cohortNonNeo_chr22q, 3),
  chr14q_coh = round(umi_log2_vs_cohortNonNeo_chr14q, 3),
  ALX3 = round(CPM_ALX3, 2),
  UBL4B = round(CPM_UBL4B, 2),
  SLC6A17 = round(CPM_SLC6A17, 2),
  MKI67 = round(CPM_MKI67, 2)
)])

# Direct tumor2 vs tumor1 comparison for each of the 5 longitudinal patients!
cat("\n--- DIRECT TUMOR2 vs TUMOR1 NEOPLASTIC COMPARISON (5 LONGITUDINAL PAIRS) ---\n")
pair_rows <- list()
for (pi in seq_along(long_pats)) {
  p <- long_pats[pi]
  samps <- sort(unique(md$orig.ident[md$patient == p]))
  stopifnot(length(samps) == 2)
  s1 <- samps[1]; s2 <- samps[2]
  ix1 <- which(md$orig.ident == s1 & md$merged_annot == "neoplastic")
  ix2 <- which(md$orig.ident == s2 & md$merged_annot == "neoplastic")

  c1 <- neo_cpm_mat[, s1]; c2 <- neo_cpm_mat[, s2]
  # Direct gene-level log2FC (tumor2 / tumor1) centered by diploid ref_idx genes (expressed >=10 CPM in either)
  ok2 <- (c1 >= 10) | (c2 >= 10)
  d_raw <- log2((c2 + 0.5) / (c1 + 0.5))
  ref_shift <- median(d_raw[intersect(ref_idx, which(ok2))], na.rm = TRUE)
  d_cent <- d_raw - ref_shift

  bg1p_use <- intersect(chr1p_bg_idx, which(ok2))
  bg1p_med <- median(d_cent[bg1p_use], na.rm = TRUE)
  bg1p_q25 <- quantile(d_cent[bg1p_use], 0.25, na.rm = TRUE)
  bg1p_q75 <- quantile(d_cent[bg1p_use], 0.75, na.rm = TRUE)

  # Direct UMI-fraction log2 ratio (tumor2 / tumor1) in neoplastic cells
  neo_f1p_1 <- sum(cts[arms$chr1p, ix1]) / sum(cts[ref_idx, ix1])
  neo_f1p_2 <- sum(cts[arms$chr1p, ix2]) / sum(cts[ref_idx, ix2])
  neo_f1q_1 <- sum(cts[arms$chr1q, ix1]) / sum(cts[ref_idx, ix1])
  neo_f1q_2 <- sum(cts[arms$chr1q, ix2]) / sum(cts[ref_idx, ix2])
  neo_f22_1 <- sum(cts[arms$chr22q, ix1]) / sum(cts[ref_idx, ix1])
  neo_f22_2 <- sum(cts[arms$chr22q, ix2]) / sum(cts[ref_idx, ix2])
  neo_f14_1 <- sum(cts[arms$chr14q, ix1]) / sum(cts[ref_idx, ix1])
  neo_f14_2 <- sum(cts[arms$chr14q, ix2]) / sum(cts[ref_idx, ix2])

  # Single-nucleus Wilcoxon test of chr1p fraction in tumor2 vs tumor1
  wt_1p <- wilcox.test(f_1p_cell[ix2], f_1p_cell[ix1])
  wt_22 <- wilcox.test(f_22q_cell[ix2], f_22q_cell[ix1])
  wt_14 <- wilcox.test(f_14q_cell[ix2], f_14q_cell[ix1])

  # Also ALX3 log2FC (exact CPM+1 and exact ratio) and percentile among chr1p bg genes!
  alx3_dlog1 <- log2((c2["ALX3"] + 1) / (c1["ALX3"] + 1))
  ubl_dlog1  <- log2((c2["UBL4B"] + 1) / (c1["UBL4B"] + 1))
  slc_dlog1  <- log2((c2["SLC6A17"] + 1) / (c1["SLC6A17"] + 1))
  alx3_dcent <- d_cent["ALX3"]
  alx3_pct_1p <- 100 * mean(d_cent[bg1p_use] <= alx3_dcent, na.rm = TRUE)

  pair_rows[[pi]] <- data.table(
    patient = p, s1 = s1, s2 = s2,
    MC1 = paste(unique(md$MC[ix1]), collapse=";"), MC2 = paste(unique(md$MC[ix2]), collapse=";"),
    WHO1 = paste(unique(md$WHO[ix1]), collapse=";"), WHO2 = paste(unique(md$WHO[ix2]), collapse=";"),
    n_neo1 = length(ix1), n_neo2 = length(ix2),
    t2_vs_t1_umiLog2_chr1p = log2(neo_f1p_2 / neo_f1p_1),
    t2_vs_t1_geneMed_chr1p = bg1p_med,
    t2_vs_t1_chr1p_IQR = sprintf("[%.3f, %.3f]", bg1p_q25, bg1p_q75),
    t2_vs_t1_cellWilcox_1p_P = wt_1p$p.value,
    t2_vs_t1_umiLog2_chr1q = log2(neo_f1q_2 / neo_f1q_1),
    t2_vs_t1_umiLog2_chr22q = log2(neo_f22_2 / neo_f22_1),
    t2_vs_t1_umiLog2_chr14q = log2(neo_f14_2 / neo_f14_1),
    ALX3_CPM1 = c1["ALX3"], ALX3_CPM2 = c2["ALX3"],
    ALX3_log2FC_cpm1 = alx3_dlog1,
    ALX3_centered_dlog = alx3_dcent,
    ALX3_pct_in_chr1p = alx3_pct_1p,
    UBL4B_CPM1 = c1["UBL4B"], UBL4B_CPM2 = c2["UBL4B"], UBL4B_log2FC_cpm1 = ubl_dlog1,
    SLC6A17_CPM1 = c1["SLC6A17"], SLC6A17_CPM2 = c2["SLC6A17"], SLC6A17_log2FC_cpm1 = slc_dlog1,
    MKI67_CPM1 = c1["MKI67"], MKI67_CPM2 = c2["MKI67"],
    t1_chr1p_vs_cohNonNeo = spec_df[sample == s1, umi_log2_vs_cohortNonNeo_chr1p],
    t2_chr1p_vs_cohNonNeo = spec_df[sample == s2, umi_log2_vs_cohortNonNeo_chr1p],
    t1_chr1p_gMed = spec_df[sample == s1, geneMed_log2_chr1p],
    t2_chr1p_gMed = spec_df[sample == s2, geneMed_log2_chr1p],
    t1_chr22q_vs_cohNonNeo = spec_df[sample == s1, umi_log2_vs_cohortNonNeo_chr22q],
    t2_chr22q_vs_cohNonNeo = spec_df[sample == s2, umi_log2_vs_cohortNonNeo_chr22q]
  )
}
pair_dt <- rbindlist(pair_rows)
fwrite(pair_dt, file.path(out, "Maas5_longitudinal_paired_chr1p_and_ALX3.csv"))
print(pair_dt[, .(
  patient, MC = paste0(MC1, "->", MC2),
  chr1p_t1 = round(t1_chr1p_vs_cohNonNeo, 3),
  chr1p_t2 = round(t2_chr1p_vs_cohNonNeo, 3),
  d_chr1p_umi = round(t2_vs_t1_umiLog2_chr1p, 3),
  d_chr1p_gMed = round(t2_vs_t1_geneMed_chr1p, 3),
  d_chr1q = round(t2_vs_t1_umiLog2_chr1q, 3),
  d_chr14q = round(t2_vs_t1_umiLog2_chr14q, 3),
  ALX3 = sprintf("%.2f->%.2f (%.2f)", ALX3_CPM1, ALX3_CPM2, ALX3_log2FC_cpm1),
  UBL4B = sprintf("%.1f->%.1f (%.2f)", UBL4B_CPM1, UBL4B_CPM2, UBL4B_log2FC_cpm1),
  SLC6A17 = sprintf("%.1f->%.1f (%.2f)", SLC6A17_CPM1, SLC6A17_CPM2, SLC6A17_log2FC_cpm1),
  ALX3_pct1p = round(ALX3_pct_in_chr1p, 1)
)])

# Also print all 26 specimens ranked by chr1p_gMed so we see cohort calibration (ben-1/ben-2 diploid vs mal 1p-loss!)
cat("\n--- COHORT CALIBRATION (ALL 26 MAAS SPECIMENS BY MC) ---\n")
print(spec_df[, .(
  n = .N,
  med_chr1p_gMed = round(median(geneMed_log2_chr1p, na.rm=TRUE), 3),
  med_chr1p_coh = round(median(umi_log2_vs_cohortNonNeo_chr1p, na.rm=TRUE), 3),
  med_chr22q_coh = round(median(umi_log2_vs_cohortNonNeo_chr22q, na.rm=TRUE), 3),
  med_ALX3 = round(median(CPM_ALX3, na.rm=TRUE), 2)
), by = MC_rds])

# Free Seurat object before Part B
rm(obj, cts, neo_cpm_mat); gc(verbose = FALSE)

# ------------------------------------------------------------------------------
# PART B: BAYLOR RAW-IDAT CHR1P BACKGROUND CpG METHYLATION (ALL 58 ANTERIOR!)
# ------------------------------------------------------------------------------
cat("\n=== PART B: BAYLOR RAW-IDAT CHR1P BACKGROUND CpG METHYLATION ===\n")
# Load clean 782,798 probe annotations from AllCranial83_all782798_CpGs.csv.gz
ann <- fread(file.path(root, "results/manuscript_audit_20261120_v2/bulk/full_Baylor_EWAS/AllCranial83_all782798_CpGs.csv.gz"),
             select = c("CpG", "chr", "pos", "UCSC_RefGene_Name", "UCSC_RefGene_Group", "Relation_to_Island"))
cat("Loaded clean EPIC CpG annotations:", nrow(ann), "CpGs\n")

# hg19 centromere of chr1: ~121.5 Mb (chr1p < 121.5 Mb; chr1p13.3 in hg19: ~107.6-111.6 Mb; ALX3 hg19 ~110.60 Mb)
alx3_ann <- ann[grepl("(^|;)ALX3($|;)", UCSC_RefGene_Name)]
ubl_ann  <- ann[grepl("(^|;)UBL4B($|;)", UCSC_RefGene_Name)]
slc_ann  <- ann[grepl("(^|;)SLC6A17($|;)", UCSC_RefGene_Name)]
cat(sprintf("ALX3 CpGs: n=%d, pos range=%d..%d\n", nrow(alx3_ann), min(alx3_ann$pos), max(alx3_ann$pos)))
cat(sprintf("UBL4B CpGs: n=%d; SLC6A17 CpGs: n=%d\n", nrow(ubl_ann), nrow(slc_ann)))

cpg_sets <- list(
  ALX3_all     = alx3_ann$CpG,
  UBL4B_all    = ubl_ann$CpG,
  SLC6A17_all  = slc_ann$CpG,
  chr1p_all_exclALX3    = ann[chr == "chr1" & pos < 121500000 & !(CpG %in% alx3_ann$CpG), CpG],
  chr1p_Island_exclALX3 = ann[chr == "chr1" & pos < 121500000 & Relation_to_Island == "Island" & !(CpG %in% alx3_ann$CpG), CpG],
  chr1p_Shore_exclALX3  = ann[chr == "chr1" & pos < 121500000 & grepl("Shore", Relation_to_Island) & !(CpG %in% alx3_ann$CpG), CpG],
  chr1p13_3_exclALX3    = ann[chr == "chr1" & pos >= 107600000 & pos <= 111600000 & !(CpG %in% alx3_ann$CpG), CpG],
  chr1p13_3_Island_exclALX3 = ann[chr == "chr1" & pos >= 107600000 & pos <= 111600000 & Relation_to_Island == "Island" & !(CpG %in% alx3_ann$CpG), CpG],
  chr1q_all             = ann[chr == "chr1" & pos >= 125000000, CpG]
)
cat("CpG set sizes:\n")
print(sapply(cpg_sets, length))

# Stream through the 11 saved Noob batch checkpoints and compute exact sample means for each CpG set!
chk_dir <- file.path(root, "results/manuscript_audit_20261120_v2/bulk/full_Baylor_EWAS/checkpoints")
chk_files <- sort(list.files(chk_dir, pattern = "^batch_.*\\.rds$", full.names = TRUE))
res_list <- list()
for (cf in chk_files) {
  b <- readRDS(cf)
  bm <- b$beta
  samp_ids <- colnames(bm)
  mat_means <- sapply(cpg_sets, function(cpgs) {
    ix <- intersect(cpgs, rownames(bm))
    colMeans(bm[ix, , drop = FALSE], na.rm = TRUE)
  })
  dt_b <- as.data.table(mat_means)
  dt_b[, GSM_or_Basename := samp_ids]
  res_list[[cf]] <- dt_b
}
cpg_bg_dt <- rbindlist(res_list)
# Extract GSM ID from basename (e.g., GSM5703001_...)
cpg_bg_dt[, GSM := sub("_.*$", "", GSM_or_Basename)]
cnv_map <- fread(file.path(root, "results/revision_20261119/idat_genomics/Baylor110_rawIDAT_CNV_and_purity.csv"), select = c("GSM", "Sample_Title"))
cpg_bg_dt <- merge(cpg_bg_dt, cnv_map, by = "GSM", all.x = TRUE)
fwrite(cpg_bg_dt, file.path(out, "Baylor110_chr1p_background_CpG_betas.csv"))
cat("Saved Baylor110_chr1p_background_CpG_betas.csv:", nrow(cpg_bg_dt), "samples\n")
cat("=== DONE SCRIPT 02 ===\n")
