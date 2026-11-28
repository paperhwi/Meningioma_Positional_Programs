suppressPackageStartupMessages(library(data.table))
root <- Sys.getenv("MENINGIOMA_ROOT", unset = normalizePath(".", winslash = "/"))
out  <- file.path(root, "results/revision_20261121_dosage")

cpg_col <- "Probe_ID"
cat("Using probe ID column:", cpg_col, "\n")

ann <- fread(file.path(root, "results/manuscript_audit_20261120_v2/bulk/full_Baylor_EWAS/AllCranial83_all782798_CpGs.csv.gz"),
             select = c(cpg_col, "chr", "pos", "UCSC_RefGene_Name", "UCSC_RefGene_Group", "Relation_to_Island"))
setnames(ann, cpg_col, "CpG")

alx3_ann  <- ann[grepl("(^|;)ALX3($|;)", UCSC_RefGene_Name)]
ubl_ann   <- ann[grepl("(^|;)UBL4B($|;)", UCSC_RefGene_Name)]
slc_ann   <- ann[grepl("(^|;)SLC6A17($|;)", UCSC_RefGene_Name)]
strip_ann <- ann[grepl("(^|;)STRIP1($|;)", UCSC_RefGene_Name)]
ahcyl_ann <- ann[grepl("(^|;)AHCYL1($|;)", UCSC_RefGene_Name)]

cpg_sets <- list(
  ALX3_all                  = alx3_ann$CpG,
  UBL4B_all                 = ubl_ann$CpG,
  SLC6A17_all               = slc_ann$CpG,
  STRIP1_all                = strip_ann$CpG,
  AHCYL1_all                = ahcyl_ann$CpG,
  chr1p_all_exclALX3        = ann[chr == "chr1" & pos < 121500000 & !(CpG %in% alx3_ann$CpG), CpG],
  chr1p_Island_exclALX3     = ann[chr == "chr1" & pos < 121500000 & Relation_to_Island == "Island" & !(CpG %in% alx3_ann$CpG), CpG],
  chr1p_Shore_exclALX3      = ann[chr == "chr1" & pos < 121500000 & grepl("Shore", Relation_to_Island) & !(CpG %in% alx3_ann$CpG), CpG],
  chr1p13_3_exclALX3        = ann[chr == "chr1" & pos >= 107600000 & pos <= 111600000 & !(CpG %in% alx3_ann$CpG), CpG],
  chr1p13_3_Island_exclALX3 = ann[chr == "chr1" & pos >= 107600000 & pos <= 111600000 & Relation_to_Island == "Island" & !(CpG %in% alx3_ann$CpG), CpG],
  chr1q_all                 = ann[chr == "chr1" & pos >= 125000000, CpG]
)
print(sapply(cpg_sets, length))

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
cpg_bg_dt[, GSM := sub("_.*$", "", GSM_or_Basename)]
cnv_map <- fread(file.path(root, "results/revision_20261119/idat_genomics/Baylor110_rawIDAT_CNV_and_purity.csv"),
                 select = c("GSM", "Sample_Title"))
cpg_bg_dt <- merge(cpg_bg_dt, cnv_map, by = "GSM", all.x = TRUE)
fwrite(cpg_bg_dt, file.path(out, "Baylor110_chr1p_background_CpG_betas.csv"))
cat("Saved Baylor110_chr1p_background_CpG_betas.csv:", nrow(cpg_bg_dt), "rows\n")
