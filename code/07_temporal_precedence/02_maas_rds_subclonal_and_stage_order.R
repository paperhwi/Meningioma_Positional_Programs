# ==============================================================================
# Temporal Order & Subclonal Precedence Analysis (2026-11-24) — Script 02:
# Maas et al. 2026 (GSE313693: 44,266 nuclei, 26 specimens / 21 unique patients):
#   1) Stage-by-stage progression trajectory across index patients:
#      ben-1 (WHO 1) -> int-A (early intermediate) -> int-B (late intermediate) -> mal (WHO 3)
#      quantifying exact onset order of: chr22q loss -> chr1p loss -> CellCycle rise
#      -> Topic 17/30 dural loss -> ALX3 attenuation -> Ectopic neoplastic HOX gain!
#   2) Oncogenetic Event Precedence / McNemar Asymmetry across the 18 NF2-lineage index patients
#   3) Complete 5-pair longitudinal trajectory (including neoplastic HOXA2/A3/B2/B3/C4,
#      HOX9-13, CellCycle-10, Forebrain-17, Topic 17/30, chr1p, chr14q)
#   4) Within-specimen single-nucleus subclonal (chr1p-low vs high) and cell-cycle
#      (Cycling+ vs Cycling-) tests controlling for total UMI depth!
# ==============================================================================
suppressPackageStartupMessages({
  library(SeuratObject)
  library(Matrix)
  library(data.table)
})

root <- Sys.getenv("MENINGIOMA_ROOT", unset = normalizePath(".", winslash = "/"))
out  <- file.path(root, "results/temporal_order_20261124")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

coords <- fread(file.path(root, "results/revision_20261121_dosage/hg38_gene_coords.csv"))
obj <- readRDS(file.path(root, "data/followup_2_3_20261116/Maas2026_seurat_single_cell.rds"))
md <- obj@meta.data
cts <- GetAssayData(obj, assay = "RNA", slot = "counts")
md$patient <- sub("_tumor[0-9]+$", "", md$orig.ident)
md$tot_umi <- as.numeric(Matrix::colSums(cts))

genes_rds <- rownames(cts)
cm <- coords[match(genes_rds, coords$Gene), ]
chr_vec <- as.character(cm$Chr)
pos_vec <- as.numeric(cm$Start)

expr_ok <- Matrix::rowMeans(cts > 0) >= 0.02
idx_1p   <- which(!is.na(chr_vec) & chr_vec == "1"  & pos_vec < 121700000 & expr_ok & !(genes_rds %in% c("ALX3", "UBL4B", "SLC6A17")))
idx_22q  <- which(!is.na(chr_vec) & chr_vec == "22" & pos_vec >= 15000000 & expr_ok)
idx_14q  <- which(!is.na(chr_vec) & chr_vec == "14" & pos_vec >= 18200000 & expr_ok)
idx_10q  <- which(!is.na(chr_vec) & chr_vec == "10" & pos_vec >= 41500000 & expr_ok)
idx_ref  <- which(!is.na(chr_vec) & chr_vec %in% as.character(c(2,3,4,5,7,8,9,11,12,13,15,16,17,18,19,20,21)) & expr_ok)

cc_genes    <- intersect(c("MKI67", "TOP2A", "BIRC5", "CCNB1", "CCNB2", "CDC20", "AURKA", "AURKB", "FOXM1", "PCNA"), genes_rds)
fb17_genes  <- intersect(c("ALX3", "UBL4B", "ALX4", "EMX2", "SIX2", "TFAP2B", "MAB21L1", "ALX1", "TUBB2B", "PLXNC1", "CACNA2D3", "PPP1R36", "LDHC", "TKTL1", "PRKCG", "BTK", "KLHL13"), genes_rds)
fb_no1p     <- setdiff(fb17_genes, c("ALX3", "UBL4B"))
neohox_genes <- intersect(c("HOXA2", "HOXA3", "HOXB2", "HOXB3", "HOXC4"), genes_rds)
hox913_genes <- intersect(c("HOXA9", "HOXA10", "HOXA11", "HOXA13", "HOXB9", "HOXB13", "HOXC9", "HOXC10", "HOXC11", "HOXC12", "HOXC13", "HOXD9", "HOXD10", "HOXD11", "HOXD12", "HOXD13"), genes_rds)
t17_genes   <- intersect(c("MGP", "ATP1B1", "COL8A1", "SLC26A7", "BMPER", "NPPC", "FXYD5", "MRLN", "SAMD11", "ADAMTSL3", "MFAP5", "KCNJ2", "FXYD7"), genes_rds)
t30_genes   <- intersect(c("SLC4A4", "KCNMA1", "SLC26A2", "EFEMP1", "SLC47A1", "ADAMTSL1", "LINGO2", "FGL2", "TLL1", "DNASE1L3", "SLC26A7", "PLXNA4", "PPDPFL", "NPNT", "DIRAS2"), genes_rds)

# Cohort non-neoplastic reference arm fractions
non_neo_all <- which(md$merged_annot != "neoplastic")
ref_sum_non <- sum(cts[idx_ref, non_neo_all])
f0_1p  <- sum(cts[idx_1p,  non_neo_all]) / ref_sum_non
f0_22q <- sum(cts[idx_22q, non_neo_all]) / ref_sum_non
f0_14q <- sum(cts[idx_14q, non_neo_all]) / ref_sum_non
f0_10q <- sum(cts[idx_10q, non_neo_all]) / ref_sum_non

# Per-cell sums for fast subclonal slicing
u_ref_c    <- as.numeric(Matrix::colSums(cts[idx_ref, , drop = FALSE]))
u_1p_c     <- as.numeric(Matrix::colSums(cts[idx_1p,  , drop = FALSE]))
u_22q_c    <- as.numeric(Matrix::colSums(cts[idx_22q, , drop = FALSE]))
u_14q_c    <- as.numeric(Matrix::colSums(cts[idx_14q, , drop = FALSE]))
u_10q_c    <- as.numeric(Matrix::colSums(cts[idx_10q, , drop = FALSE]))
u_alx3_c   <- as.numeric(cts["ALX3", ])
u_alx4_c   <- as.numeric(cts["ALX4", ])
u_fb17_c   <- as.numeric(Matrix::colSums(cts[fb17_genes, , drop = FALSE]))
u_fbno1p_c <- as.numeric(Matrix::colSums(cts[fb_no1p, , drop = FALSE]))
u_nhox_c   <- as.numeric(Matrix::colSums(cts[neohox_genes, , drop = FALSE]))
u_hox913_c <- as.numeric(Matrix::colSums(cts[hox913_genes, , drop = FALSE]))
u_cc_c     <- as.numeric(Matrix::colSums(cts[cc_genes, , drop = FALSE]))
u_t17_c    <- as.numeric(Matrix::colSums(cts[t17_genes, , drop = FALSE]))
u_t30_c    <- as.numeric(Matrix::colSums(cts[t30_genes, , drop = FALSE]))

spec_list <- sort(unique(md$orig.ident))
spec_dt_list <- list()
subc_dt_list <- list()

for (s in spec_list) {
  ix <- which(md$orig.ident == s & md$merged_annot == "neoplastic")
  tu <- sum(md$tot_umi[ix])
  ru <- sum(u_ref_c[ix])
  t_num <- as.integer(sub("^.*_tumor", "", s))
  pat <- unique(md$patient[ix])[1]
  mc  <- unique(as.character(md$MC[ix]))[1]
  who <- unique(as.character(md$WHO[ix]))[1]

  spec_dt_list[[s]] <- data.table(
    sample = s, patient = pat, tumor_num = t_num, MC = mc, WHO = who,
    n_neo = length(ix), tot_umi = tu,
    log2_22q = log2((sum(u_22q_c[ix]) / ru) / f0_22q),
    log2_1p  = log2((sum(u_1p_c[ix])  / ru) / f0_1p),
    log2_14q = log2((sum(u_14q_c[ix]) / ru) / f0_14q),
    log2_10q = log2((sum(u_10q_c[ix]) / ru) / f0_10q),
    ALX3_CPM   = 1e6 * sum(u_alx3_c[ix])   / tu,
    ALX4_CPM   = 1e6 * sum(u_alx4_c[ix])   / tu,
    FB17_CPM   = 1e6 * sum(u_fb17_c[ix])   / tu,
    FBno1p_CPM = 1e6 * sum(u_fbno1p_c[ix]) / tu,
    NeoHOX14_CPM = 1e6 * sum(u_nhox_c[ix]) / tu,
    HOX913_CPM = 1e6 * sum(u_hox913_c[ix]) / tu,
    CC10_CPM   = 1e6 * sum(u_cc_c[ix])     / tu,
    Pct_Cyc_ge2 = 100.0 * mean(u_cc_c[ix] >= 2),
    Topic17_CPM = 1e6 * sum(u_t17_c[ix])   / tu,
    Topic30_CPM = 1e6 * sum(u_t30_c[ix])   / tu
  )

  # Within-tumor subclonal analysis among QC>=1000 UMI neoplastic nuclei
  ix_q <- ix[md$tot_umi[ix] >= 1000 & u_ref_c[ix] >= 200]
  if (length(ix_q) >= 80) {
    f1p_q <- u_1p_c[ix_q] / u_ref_c[ix_q]
    qs <- quantile(f1p_q, probs = c(1/3, 2/3), na.rm = TRUE)
    lo <- ix_q[f1p_q <= qs[1]]
    hi <- ix_q[f1p_q >= qs[2]]
    cp <- ix_q[u_cc_c[ix_q] >= 2]
    cn <- ix_q[u_cc_c[ix_q] == 0]

    pcpm <- function(v, idx_sub) if (length(idx_sub) >= 10) 1e6 * sum(v[idx_sub]) / sum(md$tot_umi[idx_sub]) else NA_real_

    subc_dt_list[[s]] <- data.table(
      sample = s, patient = pat, MC = mc, WHO = who, n_q1000 = length(ix_q),
      ALX3_1pLow = pcpm(u_alx3_c, lo), ALX3_1pHigh = pcpm(u_alx3_c, hi),
      FBno1p_1pLow = pcpm(u_fbno1p_c, lo), FBno1p_1pHigh = pcpm(u_fbno1p_c, hi),
      NeoHOX14_1pLow = pcpm(u_nhox_c, lo), NeoHOX14_1pHigh = pcpm(u_nhox_c, hi),
      HOX913_1pLow = pcpm(u_hox913_c, lo), HOX913_1pHigh = pcpm(u_hox913_c, hi),
      CC10_1pLow = pcpm(u_cc_c, lo), CC10_1pHigh = pcpm(u_cc_c, hi),
      n_CycPos = length(cp), n_CycNeg = length(cn),
      ALX3_CycPos = pcpm(u_alx3_c, cp), ALX3_CycNeg = pcpm(u_alx3_c, cn),
      NeoHOX14_CycPos = pcpm(u_nhox_c, cp), NeoHOX14_CycNeg = pcpm(u_nhox_c, cn),
      HOX913_CycPos = pcpm(u_hox913_c, cp), HOX913_CycNeg = pcpm(u_hox913_c, cn),
      log2_1p_CycPos = if (length(cp) >= 10) log2((sum(u_1p_c[cp]) / sum(u_ref_c[cp])) / f0_1p) else NA_real_,
      log2_1p_CycNeg = if (length(cn) >= 10) log2((sum(u_1p_c[cn]) / sum(u_ref_c[cn])) / f0_1p) else NA_real_
    )
  }
}

spec_dt <- rbindlist(spec_dt_list)
subc_dt <- rbindlist(subc_dt_list)
fwrite(spec_dt, file.path(out, "Maas_GSE313693_26specimens_full_programs.csv"))
fwrite(subc_dt, file.path(out, "Maas_GSE313693_within_specimen_subclonal.csv"))

# 1. Index specimen per unique patient (strictly earliest tumor_num per patient, n=21)
setorder(spec_dt, patient, tumor_num)
idx_dt <- spec_dt[, .SD[1], by = patient]
fwrite(idx_dt, file.path(out, "Maas_GSE313693_21index_patients_programs.csv"))

cat("\n=== 1. MAAS INDEX SPECIMENS STAGE PROGRESSION (ben-1 -> int-A -> int-B -> mal; n=18 NF2-lineage + ben-2) ===\n")
stage_order <- c("ben-1", "int-A", "int-B", "mal", "ben-2")
idx_dt[, MC := factor(MC, levels = stage_order)]
stg_sum <- idx_dt[order(MC), .(
  n = .N,
  med_22q = round(median(log2_22q), 2),
  pct_1pLoss = round(100 * mean(log2_1p < -0.45), 1),
  med_1p = round(median(log2_1p), 2),
  pct_14qLoss = round(100 * mean(log2_14q < -0.45), 1),
  med_CC10_CPM = round(median(CC10_CPM), 1),
  pct_CC_gt40 = round(100 * mean(CC10_CPM > 40), 1),
  med_Topic30_CPM = round(median(Topic30_CPM), 1),
  med_ALX3_CPM = round(median(ALX3_CPM), 2),
  pct_ALX3_lt5 = round(100 * mean(ALX3_CPM < 5.0), 1),
  med_NeoHOX14_CPM = round(median(NeoHOX14_CPM), 2),
  pct_NeoHOX14_gt15 = round(100 * mean(NeoHOX14_CPM > 15.0), 1),
  med_HOX913_CPM = round(median(HOX913_CPM), 2),
  pct_HOX913_gt15 = round(100 * mean(HOX913_CPM > 15.0), 1)
), by = MC]
print(stg_sum)
fwrite(stg_sum, file.path(out, "Maas_GSE313693_Stage_Progression_Summary.csv"))

cat("\n=== 2. INDIVIDUAL NF2-LINEAGE INDEX PATIENTS (n=18: ben-1, int-A, int-B, mal) ===\n")
nf2_idx <- idx_dt[MC %in% c("ben-1", "int-A", "int-B", "mal")][order(MC, log2_1p)]
print(nf2_idx[, .(patient, MC, WHO, log2_22q = round(log2_22q, 2), log2_1p = round(log2_1p, 2),
                  log2_14q = round(log2_14q, 2), CC10_CPM = round(CC10_CPM, 1),
                  ALX3_CPM = round(ALX3_CPM, 2), FBno1p_CPM = round(FBno1p_CPM, 1),
                  NeoHOX14_CPM = round(NeoHOX14_CPM, 2), HOX913_CPM = round(HOX913_CPM, 2))])

# Precedence test across the 18 NF2-lineage index patients (and all 23 NF2-lineage specimens!)
cat("\n=== 3. ONCOGENETIC PRECEDENCE IN MAAS NF2-LINEAGE INDEX PATIENTS (n=18) ===\n")
ev_m <- data.table(
  Chr22q_Loss = as.integer(nf2_idx$log2_22q < -0.35),
  Int_or_Mal_Class = as.integer(nf2_idx$MC %in% c("int-A", "int-B", "mal")),
  Chr1p_Loss = as.integer(nf2_idx$log2_1p < -0.45),
  CC10_High_gt40 = as.integer(nf2_idx$CC10_CPM > 40),
  ALX3_Loss_lt5 = as.integer(nf2_idx$ALX3_CPM < 5.0),
  NeoHOX14_Gain_gt15 = as.integer(nf2_idx$NeoHOX14_CPM > 15.0),
  HOX913_Gain_gt15 = as.integer(nf2_idx$HOX913_CPM > 15.0)
)
for (mcol in c("Int_or_Mal_Class", "Chr1p_Loss", "CC10_High_gt40")) {
  for (pcol in c("ALX3_Loss_lt5", "NeoHOX14_Gain_gt15", "HOX913_Gain_gt15")) {
    a <- ev_m[[mcol]]; b <- ev_m[[pcol]]
    n11 <- sum(a == 1 & b == 1); n10 <- sum(a == 1 & b == 0); n01 <- sum(a == 0 & b == 1); n00 <- sum(a == 0 & b == 0)
    mp <- if ((n10 + n01) > 0) binom.test(n10, n10 + n01)$p.value else 1.0
    cat(sprintf("  %-18s vs %-18s : Both=%2d, MalOnly(1,0)=%2d, PosOnly(0,1)=%2d, Neither=%2d | McNemar P=%.4g\n",
                mcol, pcol, n11, n10, n01, n00, mp))
  }
}

cat("\n=== 4. COMPLETE 5 LONGITUDINAL PATIENT PAIRS IN MAAS GSE313693 ===\n")
multi_p <- spec_dt[, .N, by = patient][N >= 2]$patient
long_dt <- spec_dt[patient %in% multi_p][order(patient, tumor_num)]
print(long_dt[, .(sample, MC, WHO, n_neo, log2_1p = round(log2_1p, 2), log2_14q = round(log2_14q, 2),
                  CC10_CPM = round(CC10_CPM, 1), Topic30_CPM = round(Topic30_CPM, 1),
                  ALX3_CPM = round(ALX3_CPM, 2), FBno1p_CPM = round(FBno1p_CPM, 1),
                  NeoHOX14_CPM = round(NeoHOX14_CPM, 2), HOX913_CPM = round(HOX913_CPM, 2))])
fwrite(long_dt, file.path(out, "Maas_GSE313693_5Longitudinal_FullPrograms.csv"))

cat("\n=== 5. WITHIN-SPECIMEN SUBCLONAL SUMMARY ACROSS MAAS SPECIMENS ===\n")
alx_sub <- subc_dt[(ALX3_1pLow + ALX3_1pHigh) >= 5.0]
cat(sprintf("Specimens with ALX3 >= 2.5 avg CPM & >=80 QC nuclei: n=%d\n", nrow(alx_sub)))
print(alx_sub[, .(sample, MC, n_q1000,
                  ALX3_1pLow = round(ALX3_1pLow, 2), ALX3_1pHigh = round(ALX3_1pHigh, 2),
                  CC10_1pLow = round(CC10_1pLow, 1), CC10_1pHigh = round(CC10_1pHigh, 1),
                  ALX3_CycPos = round(ALX3_CycPos, 2), ALX3_CycNeg = round(ALX3_CycNeg, 2),
                  NeoHOX14_CycPos = round(NeoHOX14_CycPos, 2), NeoHOX14_CycNeg = round(NeoHOX14_CycNeg, 2))])
if (nrow(alx_sub) >= 5) {
  d_1p <- log2(alx_sub$ALX3_1pLow + 1) - log2(alx_sub$ALX3_1pHigh + 1)
  cat(sprintf("  Paired Wilcoxon ALX3 (1pLow vs 1pHigh within tumor, n=%d): med dlog2=%+.3f, P=%.4g\n",
              nrow(alx_sub), median(d_1p, na.rm = TRUE), wilcox.test(d_1p)$p.value))
  ok_c <- !is.na(alx_sub$ALX3_CycPos) & !is.na(alx_sub$ALX3_CycNeg)
  if (sum(ok_c) >= 5) {
    d_cy <- log2(alx_sub$ALX3_CycPos[ok_c] + 1) - log2(alx_sub$ALX3_CycNeg[ok_c] + 1)
    cat(sprintf("  Paired Wilcoxon ALX3 (Cycling+ vs Cycling- within tumor, n=%d): med dlog2=%+.3f, P=%.4g\n",
                sum(ok_c), median(d_cy, na.rm = TRUE), wilcox.test(d_cy)$p.value))
  }
}
cat("\nDONE Script 02.\n")
