# Path roots: override via environment variables RGC_BASE / PUBDATA_ROOT,
# e.g. Sys.setenv(RGC_BASE = "/path/to/RGC") before sourcing.
root    <- Sys.getenv("RGC_BASE",    unset = "E:/retina_tools/aging_rgc_axon/RGC")
pubdata <- Sys.getenv("PUBDATA_ROOT", unset = "E:/retina_tools/pubdata")

#!/usr/bin/env Rscript
# ============================================================
# 03b_promoter_rna_correlation.R  (v3)
# Purpose: OXPHOS promoter accessibility, RNA change, and
#          promoter-RNA correlation in GSE184547.
#
# v3 change vs v2:
#   - Writes gene-level table (gene_level_rna_atac.csv) for 03e,
#     which needs per-gene RNA_Day1 and ATAC_Day3 to test whether
#     promoter closure lags the transcriptional decline.
#
# Inputs:
#   - GSE184547_promoterATAC.RNA.correlations.tsv.gz
#   - Human.MitoCarta3.0.xls (C MitoPathways)
# Outputs: results/03b_promoter_rna_correlation/{tables,figures,data,logs}
# ============================================================

suppressPackageStartupMessages({
  library(logger)
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readxl)
  library(babelgene)
})

# ---------- 1. Paths ----------
opt <- list(
  raw_dir   = file.path(root, "raw/GSE184547"),
  mitocarta = file.path(pubdata, "MitoCarta/Human.MitoCarta3.0.xls"),
  out_dir   = file.path(root, "results/03b_promoter_rna_correlation"),
  log_level = "INFO"
)
if (!file.exists(file.path(opt$raw_dir,
                           "GSE184547_promoterATAC.RNA.correlations.tsv.gz"))) {
  stop("promoterATAC.RNA.correlations file not found")
}

# ---------- 2. Output dirs + logger ----------
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
tab_dir <- file.path(opt$out_dir, "tables")
fig_dir <- file.path(opt$out_dir, "figures")
dat_dir <- file.path(opt$out_dir, "data")
log_dir <- file.path(opt$out_dir, "logs")
for (d in c(tab_dir, fig_dir, dat_dir, log_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
log_file <- file.path(log_dir, paste0("03b_promoter_rna_correlation_",
                                       format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))
logger::log_threshold(opt$log_level)
logger::log_appender(logger::appender_tee(log_file))
logger::log_info("Script started: 03b_promoter_rna_correlation.R (v3)")
logger::log_info(paste0("raw_dir = ", opt$raw_dir))
logger::log_info(paste0("out_dir = ", opt$out_dir))

# ---------- 3. OXPHOS gene sets ----------
pathways <- readxl::read_excel(opt$mitocarta, sheet = "C MitoPathways")
complex_map <- c("Complex I" = "CI", "Complex II" = "CII",
                 "Complex III" = "CIII", "Complex IV" = "CIV",
                 "Complex V" = "CV")
oxphos_full <- lapply(names(complex_map), function(cx) {
  row <- pathways[pathways$MitoPathway == cx, ]
  if (nrow(row) == 0) return(character(0))
  genes <- strsplit(row$Genes, "[,\\s]+")[[1]]
  genes <- trimws(genes); genes <- genes[genes != ""]
  mouse_df <- babelgene::orthologs(genes = genes, species = "mouse", human = TRUE)
  sym <- unique(mouse_df$symbol)
  sym[!is.na(sym) & sym != ""]
})
names(oxphos_full) <- unname(complex_map)
logger::log_info(paste0("OXPHOS gene counts: ",
                        paste(names(oxphos_full), sapply(oxphos_full, length),
                              sep = "=", collapse = ", ")))

# ---------- 4. Read promoter-RNA table ----------
logger::log_info("Reading promoterATAC.RNA.correlations.")
cor_df <- data.table::fread(
  file.path(opt$raw_dir, "GSE184547_promoterATAC.RNA.correlations.tsv.gz"),
  data.table = FALSE)
logger::log_info(paste0("Rows: ", nrow(cor_df), ", columns: ", ncol(cor_df)))

atac_cols <- grep("^atac\\.", colnames(cor_df), value = TRUE)
rna_cols  <- grep("^rna\\.",  colnames(cor_df), value = TRUE)

# ---------- 5. Compute ATAC / RNA log2FC per promoter ----------
for (cc in c(atac_cols, rna_cols)) {
  cor_df[[cc]] <- suppressWarnings(as.numeric(cor_df[[cc]]))
}

atac_nc <- grep("atac\\.no\\.crush", atac_cols, value = TRUE)
atac_1d <- grep("atac\\.1dpc",       atac_cols, value = TRUE)
atac_3d <- grep("atac\\.3dpc",       atac_cols, value = TRUE)
rna_nc  <- grep("rna\\.no\\.crush",  rna_cols,  value = TRUE)
rna_1d  <- grep("rna\\.1dpc",        rna_cols,  value = TRUE)
rna_3d  <- grep("rna\\.3dpc",        rna_cols,  value = TRUE)

if (length(atac_nc) == 0 || length(atac_1d) == 0 || length(atac_3d) == 0) {
  stop("Missing ATAC no.crush / 1dpc / 3dpc columns. Found: ",
       paste(atac_cols, collapse = ", "), call. = FALSE)
}
if (length(rna_nc) == 0 || length(rna_1d) == 0 || length(rna_3d) == 0) {
  stop("Missing RNA no.crush / 1dpc / 3dpc columns. Found: ",
       paste(rna_cols, collapse = ", "), call. = FALSE)
}
if (length(atac_nc) != length(atac_1d) ||
    length(atac_nc) != length(atac_3d)) {
  stop("ATAC replicate column counts differ; mean-of-differences ",
       "assumes paired replicate columns.", call. = FALSE)
}
if (length(rna_nc) != length(rna_1d) ||
    length(rna_nc) != length(rna_3d)) {
  stop("RNA replicate column counts differ; mean-of-differences ",
       "assumes paired replicate columns.", call. = FALSE)
}

atac_min <- min(as.matrix(cor_df[, c(atac_nc, atac_1d, atac_3d)]), na.rm = TRUE)
rna_min  <- min(as.matrix(cor_df[, c(rna_nc, rna_1d, rna_3d)]), na.rm = TRUE)
atac_max <- max(as.matrix(cor_df[, c(atac_nc, atac_1d, atac_3d)]), na.rm = TRUE)
rna_max  <- max(as.matrix(cor_df[, c(rna_nc, rna_1d, rna_3d)]), na.rm = TRUE)
logger::log_info("ATAC range: [", round(atac_min, 2), ", ", round(atac_max, 2),
                 "]; RNA range: [", round(rna_min, 2), ", ", round(rna_max, 2), "]")
if (atac_min < 0) {
  stop("ATAC minimum is negative; expected log-scale positive values.",
       call. = FALSE)
}
if (rna_max > 30) {
  stop("RNA maximum is ", rna_max, "; expected log-scale values.",
       call. = FALSE)
}

logger::log_info("ATAC replicate columns: no.crush = ", length(atac_nc),
                 ", 1dpc = ", length(atac_1d), ", 3dpc = ", length(atac_3d))
logger::log_info("RNA  replicate columns: no.crush = ", length(rna_nc),
                 ", 1dpc = ", length(rna_1d), ", 3dpc = ", length(rna_3d))

cor_df$ATAC_Day1_log2FC <- rowMeans(
  as.matrix(cor_df[, atac_1d]) - as.matrix(cor_df[, atac_nc]), na.rm = TRUE)
cor_df$ATAC_Day3_log2FC <- rowMeans(
  as.matrix(cor_df[, atac_3d]) - as.matrix(cor_df[, atac_nc]), na.rm = TRUE)
cor_df$RNA_Day1_log2FC <- rowMeans(
  as.matrix(cor_df[, rna_1d]) - as.matrix(cor_df[, rna_nc]), na.rm = TRUE)
cor_df$RNA_Day3_log2FC <- rowMeans(
  as.matrix(cor_df[, rna_3d]) - as.matrix(cor_df[, rna_nc]), na.rm = TRUE)

n_nan <- sum(is.nan(cor_df$ATAC_Day1_log2FC)) +
         sum(is.nan(cor_df$ATAC_Day3_log2FC)) +
         sum(is.nan(cor_df$RNA_Day1_log2FC)) +
         sum(is.nan(cor_df$RNA_Day3_log2FC))
if (n_nan > 0) {
  logger::log_warn("After direct-difference log2FC, ", n_nan,
                   " NaN values remain; check for NA or Inf in input.")
} else {
  logger::log_info("No NaN after direct-difference log2FC.")
}

# ---------- 6. Gene-level aggregation ----------
cor_df <- as.data.frame(cor_df)
gene_summary <- cor_df %>%
  group_by(Gene_Name) %>%
  summarise(n_promoters = n(),
            PGcorr = mean(PGcorr, na.rm = TRUE),
            PGpval = mean(PGpval, na.rm = TRUE),
            ATAC_Day1_log2FC = mean(ATAC_Day1_log2FC, na.rm = TRUE),
            ATAC_Day3_log2FC = mean(ATAC_Day3_log2FC, na.rm = TRUE),
            RNA_Day1_log2FC  = mean(RNA_Day1_log2FC,  na.rm = TRUE),
            RNA_Day3_log2FC  = mean(RNA_Day3_log2FC,  na.rm = TRUE),
            .groups = "drop")
gene_summary <- as.data.frame(gene_summary)

# v3: write gene-level table for 03e
write.csv(gene_summary, file.path(tab_dir, "gene_level_rna_atac.csv"),
          row.names = FALSE)
logger::log_info("Wrote gene_level_rna_atac.csv (", nrow(gene_summary), " genes)")

rownames(gene_summary) <- gene_summary$Gene_Name

complex_summary <- lapply(names(oxphos_full), function(cx) {
  genes <- intersect(oxphos_full[[cx]], rownames(gene_summary))
  if (length(genes) < 3) return(NULL)
  sub <- gene_summary[genes, ]
  data.frame(
    complex = cx,
    n_genes = length(genes),
    ATAC_Day1 = median(sub$ATAC_Day1_log2FC, na.rm = TRUE),
    ATAC_Day3 = median(sub$ATAC_Day3_log2FC, na.rm = TRUE),
    RNA_Day1  = median(sub$RNA_Day1_log2FC,  na.rm = TRUE),
    RNA_Day3  = median(sub$RNA_Day3_log2FC,  na.rm = TRUE),
    PGcorr_median = median(sub$PGcorr, na.rm = TRUE)
  )
})
complex_summary <- do.call(rbind, complex_summary)
write.csv(complex_summary, file.path(tab_dir, "complex_promoter_rna_summary.csv"),
          row.names = FALSE)
print(complex_summary)

# ---------- 7. Wilcoxon tests ----------
wilcox_res <- lapply(names(oxphos_full), function(cx) {
  genes <- intersect(oxphos_full[[cx]], rownames(gene_summary))
  if (length(genes) < 3) return(NULL)
  sub <- gene_summary[genes, ]
  data.frame(
    complex = cx,
    n_genes = length(genes),
    PGcorr_wilcox_p    = wilcox.test(sub$PGcorr, mu = 0)$p.value,
    RNA_Day1_wilcox_p  = wilcox.test(sub$RNA_Day1_log2FC, mu = 0)$p.value,
    RNA_Day3_wilcox_p  = wilcox.test(sub$RNA_Day3_log2FC, mu = 0)$p.value,
    ATAC_Day1_wilcox_p = wilcox.test(sub$ATAC_Day1_log2FC, mu = 0)$p.value,
    ATAC_Day3_wilcox_p = wilcox.test(sub$ATAC_Day3_log2FC, mu = 0)$p.value
  )
})
wilcox_res <- do.call(rbind, wilcox_res)
wilcox_res$RNA_Day1_FDR  <- p.adjust(wilcox_res$RNA_Day1_wilcox_p,  "BH")
wilcox_res$RNA_Day3_FDR  <- p.adjust(wilcox_res$RNA_Day3_wilcox_p,  "BH")
wilcox_res$ATAC_Day1_FDR <- p.adjust(wilcox_res$ATAC_Day1_wilcox_p, "BH")
wilcox_res$ATAC_Day3_FDR <- p.adjust(wilcox_res$ATAC_Day3_wilcox_p, "BH")
write.csv(wilcox_res, file.path(tab_dir, "complex_promoter_rna_wilcox.csv"),
          row.names = FALSE)
print(wilcox_res)

# ---------- 8. Plot ----------
long <- complex_summary %>%
  select(complex, RNA_Day1, RNA_Day3, ATAC_Day1, ATAC_Day3) %>%
  pivot_longer(cols = -complex, names_to = "metric", values_to = "log2FC")

p <- ggplot(long, aes(x = complex, y = log2FC, fill = metric)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "OXPHOS complex",
       y = "Median log2FC (ONC vs no crush)",
       fill = "Metric",
       title = "RNA and promoter ATAC changes in GSE184547") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())
ggsave(file.path(fig_dir, "complex_promoter_rna_changes.pdf"), p,
       width = 8, height = 5)

logger::log_info("Script finished successfully.")

