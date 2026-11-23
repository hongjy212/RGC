# Path roots: override via environment variables RGC_BASE / PUBDATA_ROOT,
# e.g. Sys.setenv(RGC_BASE = "/path/to/RGC") before sourcing.
root    <- Sys.getenv("RGC_BASE",    unset = "E:/retina_tools/aging_rgc_axon/RGC")
pubdata <- Sys.getenv("PUBDATA_ROOT", unset = "E:/retina_tools/pubdata")

#!/usr/bin/env Rscript
# ============================================================
# 03a_atac_validation.R
# Purpose: Bulk ATAC-seq validation of OXPHOS promoter accessibility
#          in GSE184547 (Tian 2022).
# Inputs:
#   - GSE184547_atac.DAR.tsv.gz (differential accessibility regions)
#   - GSE184547_atac.peakAnno.tsv.gz (peak-to-gene annotation)
#   - Human.MitoCarta3.0.xls (C MitoPathways)
# Outputs: results/03a_atac_validation/{tables,figures,data,logs}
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
  out_dir   = file.path(root, "results/03a_atac_validation"),
  log_level = "INFO"
)
if (!dir.exists(opt$raw_dir)) stop("raw_dir not found: ", opt$raw_dir)
if (!file.exists(opt$mitocarta)) stop("mitocarta not found: ", opt$mitocarta)

# ---------- 2. Output dirs + logger ----------
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
tab_dir <- file.path(opt$out_dir, "tables")
fig_dir <- file.path(opt$out_dir, "figures")
dat_dir <- file.path(opt$out_dir, "data")
log_dir <- file.path(opt$out_dir, "logs")
for (d in c(tab_dir, fig_dir, dat_dir, log_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}
log_file <- file.path(log_dir, paste0("03a_atac_validation_",
                                       format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))
logger::log_threshold(opt$log_level)
logger::log_appender(logger::appender_tee(log_file))
logger::log_info("Script started: 03a_atac_validation.R")
logger::log_info(paste0("raw_dir  = ", opt$raw_dir))
logger::log_info(paste0("out_dir  = ", opt$out_dir))

# ---------- 3. OXPHOS gene sets (same as 01/02) ----------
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
logger::log_info(paste0("OXPHOS gene counts (mouse symbols): ",
                        paste(names(oxphos_full), sapply(oxphos_full, length),
                              sep = "=", collapse = ", ")))

# ---------- 4. Read DAR and peakAnno ----------
logger::log_info("Reading DAR table.")
dar <- data.table::fread(file.path(opt$raw_dir, "GSE184547_atac.DAR.tsv.gz"),
                         data.table = FALSE)
colnames(dar)[1] <- "peak_id"
logger::log_info(paste0("DAR: ", nrow(dar), " rows."))

peak_ids <- dar$peak_id
coords <- do.call(rbind, strsplit(peak_ids, ".", fixed = TRUE))
dar$seqnames <- coords[, 1]
dar$start    <- as.integer(coords[, 2])
dar$end      <- as.integer(coords[, 3])

logger::log_info("Reading peakAnno table.")
anno <- data.table::fread(file.path(opt$raw_dir, "GSE184547_atac.peakAnno.tsv.gz"),
                          data.table = FALSE)
anno_prom <- anno[grepl("^Promoter", anno$annotation), ]
logger::log_info(paste0("Promoter peaks: ", nrow(anno_prom), "/", nrow(anno), " (",
                        round(100 * nrow(anno_prom) / nrow(anno), 1), "%)"))

# ---------- 5. Merge DAR with peakAnno by coordinates ----------
dar_key  <- paste(dar$seqnames, dar$start, dar$end, sep = "_")
anno_key <- paste(anno_prom$seqnames, anno_prom$start, anno_prom$end, sep = "_")
m <- match(dar_key, anno_key)
logger::log_info(paste0("Exact coordinate match: ", sum(!is.na(m)), "/", nrow(dar)))

dar$SYMBOL     <- anno_prom$SYMBOL[m]
dar$annotation <- anno_prom$annotation[m]
dar <- dar[!is.na(dar$SYMBOL), ]
logger::log_info(paste0("DAR rows with promoter + gene annotation: ", nrow(dar)))

# ---------- 6. Aggregate to gene level ----------
lfc_cols <- grep("logFC", colnames(dar), value = TRUE)
logger::log_info(paste0("logFC columns: ", paste(lfc_cols, collapse = ", ")))

gene_lfc <- dar %>%
  group_by(SYMBOL) %>%
  summarise(across(all_of(lfc_cols), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
write.csv(gene_lfc, file.path(tab_dir, "gene_promoter_logFC.csv"), row.names = FALSE)

# ---------- 7. Complex-level aggregation ----------
gene_lfc <- as.data.frame(gene_lfc)
rownames(gene_lfc) <- gene_lfc$SYMBOL

complex_lfc <- lapply(names(oxphos_full), function(cx) {
  genes <- intersect(oxphos_full[[cx]], rownames(gene_lfc))
  if (length(genes) < 3) return(NULL)
  sub <- gene_lfc[genes, lfc_cols, drop = FALSE]
  data.frame(
    complex = cx,
    n_genes = length(genes),
    Day1 = median(sub[[grep("Day1", lfc_cols)]], na.rm = TRUE),
    Day3 = median(sub[[grep("Day3", lfc_cols)]], na.rm = TRUE)
  )
})
complex_lfc <- do.call(rbind, complex_lfc)
write.csv(complex_lfc, file.path(tab_dir, "complex_promoter_logFC.csv"),
          row.names = FALSE)
print(complex_lfc)

# ---------- 8. Wilcoxon and permutation tests ----------
set.seed(42)
wilcox_res <- lapply(names(oxphos_full), function(cx) {
  genes <- intersect(oxphos_full[[cx]], rownames(gene_lfc))
  if (length(genes) < 3) return(NULL)
  sub <- gene_lfc[genes, lfc_cols, drop = FALSE]
  bg  <- gene_lfc[!rownames(gene_lfc) %in% unlist(oxphos_full), lfc_cols, drop = FALSE]
  res <- data.frame(complex = cx, n_genes = length(genes),
                    Day1_wilcox_p = NA, Day3_wilcox_p = NA,
                    Day1_perm_p = NA, Day3_perm_p = NA)
  for (j in seq_along(lfc_cols)) {
    lc <- lfc_cols[j]
    comp_vals <- sub[[lc]]; bg_vals <- bg[[lc]]
    comp_vals <- comp_vals[!is.na(comp_vals)]; bg_vals <- bg_vals[!is.na(bg_vals)]
    if (length(comp_vals) < 3) next
    wp <- wilcox.test(comp_vals, mu = 0)$p.value
    obs <- median(comp_vals, na.rm = TRUE)
    null <- replicate(1000, median(sample(bg_vals, length(comp_vals)), na.rm = TRUE))
    perm_p <- mean(abs(null) >= abs(obs), na.rm = TRUE)
    if (grepl("Day1", lc)) { res$Day1_wilcox_p <- wp; res$Day1_perm_p <- perm_p }
    if (grepl("Day3", lc)) { res$Day3_wilcox_p <- wp; res$Day3_perm_p <- perm_p }
  }
  res
})
wilcox_res <- do.call(rbind, wilcox_res)
wilcox_res$Day1_FDR <- p.adjust(wilcox_res$Day1_wilcox_p, "BH")
wilcox_res$Day3_FDR <- p.adjust(wilcox_res$Day3_wilcox_p, "BH")
write.csv(wilcox_res, file.path(tab_dir, "complex_wilcox_perm.csv"), row.names = FALSE)
print(wilcox_res)

# ---------- 9. Plot: complex-level promoter logFC ----------
long <- complex_lfc %>%
  pivot_longer(cols = c(Day1, Day3), names_to = "comparison", values_to = "logFC") %>%
  mutate(comparison = factor(comparison, levels = c("Day1", "Day3")))
p <- ggplot(long, aes(x = complex, y = logFC, fill = comparison)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(x = "OXPHOS complex", y = "Median promoter logFC (ONC vs no crush)",
       fill = "Comparison",
       title = "Promoter accessibility of OXPHOS complexes after ONC") +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())
ggsave(file.path(fig_dir, "complex_promoter_logFC.pdf"), p, width = 7, height = 5)

# ---------- 10. ATAC vs RNA directional concordance ----------
rna_file <- file.path(root, "results/01_oxphos_trajectory/tables/median_ucell_by_timepoint.csv")
if (file.exists(rna_file)) {
  rna <- read.csv(rna_file)
  rna_ci   <- rna$CI_UCell[rna$timepoint == "12h"]   - rna$CI_UCell[rna$timepoint == "control"]
  rna_ciii <- rna$CIII_UCell[rna$timepoint == "12h"] - rna$CIII_UCell[rna$timepoint == "control"]
  rna_civ  <- rna$CIV_UCell[rna$timepoint == "12h"]  - rna$CIV_UCell[rna$timepoint == "control"]
  rna_cv   <- rna$CV_UCell[rna$timepoint == "12h"]   - rna$CV_UCell[rna$timepoint == "control"]

  conc <- data.frame(
    complex = c("CI", "CIII", "CIV", "CV"),
    RNA_12h_change = c(rna_ci, rna_ciii, rna_civ, rna_cv),
    ATAC_Day1_logFC = complex_lfc$Day1[match(c("CI", "CIII", "CIV", "CV"),
                                               complex_lfc$complex)]
  )
  conc$concordant <- sign(conc$RNA_12h_change) == sign(conc$ATAC_Day1_logFC)
  write.csv(conc, file.path(tab_dir, "ATAC_RNA_concordance.csv"), row.names = FALSE)
  print(conc)
}

logger::log_info("Script finished successfully.")

