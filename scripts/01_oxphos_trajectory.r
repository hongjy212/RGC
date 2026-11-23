# Path roots: override via environment variables RGC_BASE / PUBDATA_ROOT,
# e.g. Sys.setenv(RGC_BASE = "/path/to/RGC") before sourcing.
root    <- Sys.getenv("RGC_BASE",    unset = "E:/retina_tools/aging_rgc_axon/RGC")
pubdata <- Sys.getenv("PUBDATA_ROOT", unset = "E:/retina_tools/pubdata")

#!/usr/bin/env Rscript
# ============================================================
# 01_oxphos_trajectory.R  (v2)
# Purpose: OXPHOS complex-level trajectory across ONC time points
#          in GSE137398 (Tran 2019), with mouse gene sets derived
#          from MitoCarta 3.0 (C MitoPathways) via babelgene.
#
# v2 change vs v1:
#   - UCell::AddModuleScore_UCell() now called with maxRank = Inf
#     instead of the UCell default (1500). This makes GSE137398
#     consistent with 02b (GSE201254) and 02 (GSE206626), both of
#     which already use maxRank = Inf, and with the Methods
#     statement "For all UCell scoring, maxRank was set to Inf".
#     The default 1500 only considers the top 1500 genes per cell;
#     for the small CII set (8 genes) this can attenuate or zero
#     out scores, affecting Figure 1 and Figure 4A (CII).
#
# Inputs:
#   - GSE137398 count matrices (7 files)
#   - Human.MitoCarta3.0.xls (sheet "C MitoPathways")
# Outputs: out_dir/{tables,figures,data,logs}
#   - data/seurat_obj_merged.rds  (full Seurat object, for downstream)
#   - data/seurat_obj_with_ucell.rds (scored object)
#   - data/meta_with_oxphos_ucell.rds (meta.data only)
# ============================================================

suppressPackageStartupMessages({
  library(logger)
  library(data.table)
  library(Seurat)
  library(UCell)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readxl)
  library(babelgene)
})

# ---------- 1. Paths (edit here only) ----------
opt <- list(
  raw_dir   = file.path(root, "raw/GSE137400/GSE137398"),
  mitocarta = file.path(pubdata, "MitoCarta/Human.MitoCarta3.0.xls"),
  out_dir   = file.path(root, "results/01_oxphos_trajectory"),
  log_level = "INFO"
)

if (!dir.exists(opt$raw_dir))   stop("raw_dir does not exist: ", opt$raw_dir)
if (!file.exists(opt$mitocarta)) stop("mitocarta file not found: ", opt$mitocarta)

# ---------- 2. Output dirs + logger ----------
dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
tab_dir <- file.path(opt$out_dir, "tables")
fig_dir <- file.path(opt$out_dir, "figures")
dat_dir <- file.path(opt$out_dir, "data")
log_dir <- file.path(opt$out_dir, "logs")
for (d in c(tab_dir, fig_dir, dat_dir, log_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

log_file <- file.path(log_dir, paste0("01_oxphos_trajectory_",
                                       format(Sys.time(), "%Y%m%d_%H%M%S"),
                                       ".log"))
logger::log_threshold(opt$log_level)
logger::log_appender(logger::appender_tee(log_file))
logger::log_info("Script started: 01_oxphos_trajectory.R (v2)")
logger::log_info(paste0("raw_dir   = ", opt$raw_dir))
logger::log_info(paste0("mitocarta = ", opt$mitocarta))
logger::log_info(paste0("out_dir   = ", opt$out_dir))

# ---------- 3. Load OXPHOS gene sets from MitoCarta 3.0 ----------
logger::log_info(paste0("Reading MitoCarta 3.0 (C MitoPathways): ", opt$mitocarta))
pathways <- readxl::read_excel(opt$mitocarta, sheet = "C MitoPathways")

complex_map <- c(
  "Complex I"   = "CI",
  "Complex II"  = "CII",
  "Complex III" = "CIII",
  "Complex IV"  = "CIV",
  "Complex V"   = "CV"
)

oxphos_full <- lapply(names(complex_map), function(cx) {
  row <- pathways[pathways$MitoPathway == cx, ]
  if (nrow(row) == 0) {
    logger::log_warn(paste0("No genes found for ", cx))
    return(character(0))
  }
  genes <- strsplit(row$Genes, "[,\\s]+")[[1]]
  genes <- trimws(genes)
  genes <- genes[genes != ""]
  mouse_df <- babelgene::orthologs(genes = genes, species = "mouse", human = TRUE)
  mouse_symbols <- unique(mouse_df$symbol)
  mouse_symbols[!is.na(mouse_symbols) & mouse_symbols != ""]
})
names(oxphos_full) <- unname(complex_map)

logger::log_info(paste0("OXPHOS gene counts from MitoCarta (mouse symbols): ",
                        paste(names(oxphos_full),
                              sapply(oxphos_full, length),
                              sep = "=", collapse = ", ")))

# ---------- 4. Input file definitions ----------
files <- c(
  control = "GSE137398_ONCRGCs_control_count_mat.csv.gz",
  `12h`   = "GSE137398_ONCRGCs_12h_afterCrush_count_mat.csv.gz",
  `1d`    = "GSE137398_ONCRGCs_1d_afterCrush_count_mat.csv.gz",
  `2d`    = "GSE137398_ONCRGCs_2d_afterCrush_count_mat.csv.gz",
  `4d`    = "GSE137398_ONCRGCs_4d_afterCrush_count_mat.csv.gz",
  `1w`    = "GSE137398_ONCRGCs_1w_afterCrush_count_mat.csv.gz",
  `2w`    = "GSE137398_ONCRGCs_2w_afterCrush_count_mat.csv.gz"
)
missing <- files[!file.exists(file.path(opt$raw_dir, files))]
if (length(missing) > 0) {
  stop("Missing input files: ", paste(missing, collapse = ", "))
}
logger::log_info("All seven input matrices found.")

# ---------- 5. Read, merge ----------
obj_list <- list()
for (tp in names(files)) {
  f <- file.path(opt$raw_dir, files[tp])
  logger::log_info(paste0("Reading ", tp, ": ", basename(f)))
  m <- data.table::fread(f, data.table = FALSE)
  rownames(m) <- m[[1]]
  m <- m[, -1]
  colnames(m) <- paste(tp, colnames(m), sep = "_")
  obj_list[[tp]] <- Seurat::CreateSeuratObject(
    counts = Matrix::Matrix(as.matrix(m), sparse = TRUE),
    project = tp
  )
  message("Read ", tp, ": ", ncol(obj_list[[tp]]), " cells")
  rm(m); gc()
}

obj <- Reduce(function(a, b) merge(a, b), obj_list)
obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
obj[["percent.mt"]] <- Seurat::PercentageFeatureSet(obj, pattern = "^mt-")
logger::log_info(paste0("Merged object: ", ncol(obj), " cells x ",
                        nrow(obj), " genes."))

# 保存完整 Seurat 对象，供后续亚型分层使用
saveRDS(obj, file.path(dat_dir, "seurat_obj_merged.rds"))
logger::log_info("Saved full Seurat object to seurat_obj_merged.rds")

# ---------- 6. Match genes, clean old score columns, score ----------
oxphos_use <- lapply(oxphos_full, function(g) intersect(g, rownames(obj)))
names(oxphos_use) <- names(oxphos_full)
logger::log_info(paste0("OXPHOS genes present in GSE137398: ",
                        paste(names(oxphos_use),
                              sapply(oxphos_use, length),
                              sep = "=", collapse = ", ")))
stopifnot(all(sapply(oxphos_use, length) > 0))

old_cols <- grep("_UCell$", colnames(obj@meta.data), value = TRUE)
if (length(old_cols) > 0) {
  obj@meta.data <- obj@meta.data[, !colnames(obj@meta.data) %in% old_cols]
  logger::log_info(paste0("Removed ", length(old_cols),
                          " pre-existing *_UCell columns."))
}

# v2: maxRank = Inf, consistent with 02b (GSE201254) and 02 (GSE206626)
ucell_maxrank <- Inf
logger::log_info(paste0("Scoring with UCell (maxRank = ", ucell_maxrank,
                        "; total genes in object = ", nrow(obj), ")."))
obj <- UCell::AddModuleScore_UCell(obj, features = oxphos_use, name = "_UCell",
                                   maxRank = ucell_maxrank)
score_cols <- grep("_UCell$", colnames(obj@meta.data), value = TRUE)
logger::log_info(paste0("Score columns: ", paste(score_cols, collapse = ", ")))
logger::log_info(paste0("Column means: ",
                        paste(names(colMeans(obj@meta.data[, score_cols],
                                            na.rm = TRUE)),
                              round(colMeans(obj@meta.data[, score_cols],
                                             na.rm = TRUE), 3),
                              sep = "=", collapse = ", ")))

# 保存带评分的 Seurat 对象（供后续亚型分层）
saveRDS(obj, file.path(dat_dir, "seurat_obj_with_ucell.rds"))
saveRDS(obj@meta.data, file.path(dat_dir, "meta_with_oxphos_ucell.rds"))
logger::log_info("Saved scored Seurat object and meta.data.")

# ---------- 7. Median trajectory + zero fraction ----------
tp_order <- c("control", "12h", "1d", "2d", "4d", "1w", "2w")
meta <- obj@meta.data

agg <- aggregate(meta[, score_cols],
                 by = list(timepoint = factor(meta$orig.ident, levels = tp_order)),
                 FUN = median)
write.csv(agg, file.path(tab_dir, "median_ucell_by_timepoint.csv"),
          row.names = FALSE)

zero_frac <- aggregate(meta[, score_cols],
                       by = list(timepoint = factor(meta$orig.ident, levels = tp_order)),
                       FUN = function(x) mean(x == 0) * 100)
write.csv(zero_frac, file.path(tab_dir, "zero_fraction_by_timepoint.csv"),
          row.names = FALSE)

long <- agg %>%
  pivot_longer(cols = all_of(score_cols), names_to = "complex",
               values_to = "median_score") %>%
  mutate(complex = sub("_UCell$", "", complex))

p <- ggplot(long, aes(x = timepoint, y = median_score,
                      color = complex, group = complex)) +
  geom_line(linewidth = 0.9) + geom_point(size = 2.5) +
  scale_x_discrete(limits = tp_order) +
  labs(x = "Time after optic nerve crush",
       y = "Median UCell score",
       color = "OXPHOS complex",
       title = "OXPHOS complex-level response to ONC (MitoCarta 3.0)") +
  theme_bw(base_size = 12) + theme(panel.grid.minor = element_blank())
ggsave(file.path(fig_dir, "OXPHOS_complex_trajectory.pdf"), p,
       width = 7, height = 5)

# ---------- 8. Quality summary ----------
qc <- data.frame(
  timepoint = obj$orig.ident,
  nFeature  = obj$nFeature_RNA,
  nCount    = obj$nCount_RNA,
  percent.mt = obj$percent.mt
)
agg_qc <- aggregate(cbind(nFeature, nCount, percent.mt) ~ timepoint,
                    data = qc, FUN = median)
agg_qc$n_cells <- as.vector(table(obj$orig.ident)[agg_qc$timepoint])
write.csv(agg_qc, file.path(tab_dir, "qc_summary_by_timepoint.csv"),
          row.names = FALSE)

# ---------- 9. Sensitivity analysis: filtered cells ----------
obj_filt <- subset(obj, subset = nFeature_RNA > 1500 & percent.mt < 10)
meta_f <- obj_filt@meta.data
agg_f <- aggregate(meta_f[, score_cols],
                   by = list(timepoint = factor(meta_f$orig.ident,
                                                levels = tp_order)),
                   FUN = median)
write.csv(agg_f, file.path(tab_dir, "median_ucell_by_timepoint_filtered.csv"),
          row.names = FALSE)

long_f <- agg_f %>%
  pivot_longer(cols = all_of(score_cols), names_to = "complex",
               values_to = "median_score") %>%
  mutate(complex = sub("_UCell$", "", complex))
p_f <- ggplot(long_f, aes(x = timepoint, y = median_score,
                          color = complex, group = complex)) +
  geom_line(linewidth = 0.9) + geom_point(size = 2.5) +
  scale_x_discrete(limits = tp_order) +
  labs(x = "Time after ONC", y = "Median UCell score",
       color = "OXPHOS complex",
       title = "OXPHOS trajectory (nFeature > 1500, mt < 10%; MitoCarta 3.0)") +
  theme_bw(base_size = 12) + theme(panel.grid.minor = element_blank())
ggsave(file.path(fig_dir, "OXPHOS_complex_trajectory_filtered.pdf"), p_f,
       width = 7, height = 5)

logger::log_info("Script finished successfully.")

