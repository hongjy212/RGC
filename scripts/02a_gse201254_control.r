#!/usr/bin/env Rscript
# ============================================================
# 02a_gse201254_control.r  (v2)
# Purpose: Score 13 features (5 OXPHOS + 7 metabolic + 1 RAG)
#          in GSE201254 Control RGCs across NoCrush, ONC2D,
#          ONC7d. This is the Control-only trajectory used for
#          Figure S1.
#
# Split from 02_perturbation_metabolic.r PART A so that each
# script produces exactly one output directory whose name
# matches the script name.
#
# v2 change vs v1:
#   - After load_gene_sets(), ref_* sets are dropped from
#     gs$sets before scoring. load_gene_sets() resolves the
#     entire metabolic block, which now includes four ref_*
#     entries used only by 09's Q3 analysis. Without this
#     filter, 02a scores 17 features instead of 13 and
#     Figure S1 would plot the ref_* axes as if they were part
#     of the Control trajectory.
#
# Inputs:
#   raw/GSE201254/GSE201254_count_mat_Control-*.csv.gz
#   config/gene_sets.yaml
#   Human.MitoCarta3.0.xls
# Outputs: results/02a_gse201254_control/{tables,logs}
#   - GSE201254_median_ucell.csv   (3 conditions x 13 features)
# ============================================================

root_dir <- "E:/retina_tools/aging_rgc_axon/RGC"
env_base <- Sys.getenv("RGC_BASE", unset = "")
if (nzchar(env_base)) root_dir <- env_base
root_dir <- normalizePath(root_dir, mustWork = TRUE)
source(file.path(root_dir, "config", "paths.r"))
source(file.path(root_dir, "config", "load_gene_sets.r"))

suppressPackageStartupMessages({
  library(logger); library(data.table); library(Seurat)
  library(UCell); library(yaml)
})

out_dir <- out_dir_for("02a_gse201254_control")
log_file <- file.path(out_dir, "logs",
                      paste0("02a_gse201254_control_",
                             format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))
logger::log_threshold("INFO")
logger::log_appender(logger::appender_tee(log_file))
logger::log_info("Script started: 02a_gse201254_control.r (v2)")

need_dir(DIR_GSE201254); need_file(MITOCARTA); need_file(GENE_SET_CFG)

manifest  <- yaml::read_yaml(GENE_SET_CFG)$datasets
csv_files <- manifest$GSE201254$conditions

# ---------- Read and merge Control conditions ----------
obj_list <- list()
for (nm in names(csv_files)) {
  f <- file.path(DIR_GSE201254, csv_files[[nm]]); need_file(f)
  logger::log_info("Reading GSE201254 ", nm, ": ", basename(f))
  m <- data.table::fread(f, data.table = FALSE)
  rownames(m) <- m[[1]]; m <- m[, -1]
  colnames(m) <- paste(nm, colnames(m), sep = "_")
  obj_list[[nm]] <- Seurat::CreateSeuratObject(
    counts = Matrix::Matrix(as.matrix(m), sparse = TRUE), project = nm)
  rm(m); gc()
}
obj <- Reduce(function(a, b) merge(a, b), obj_list)
obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
logger::log_info("GSE201254 merged: ", ncol(obj), " cells x ", nrow(obj), " genes")

# ---------- Resolve gene sets and score ----------
gs <- load_gene_sets(GENE_SET_CFG, "Li", MITOCARTA, rownames(obj), GMT_DIR)
# 02a only needs the 13 canonical features (5 OXPHOS + 7 metabolic
# + 1 RAG). ref_* sets are for 09's Q3 analysis and are not part of
# the Control trajectory shown in Figure S1.
ref_dropped <- grep("^ref_", names(gs$sets), value = TRUE)
if (length(ref_dropped) > 0) {
  logger::log_info("Dropping ref_* sets from 02a scoring: ",
                   paste(ref_dropped, collapse = ", "))
  gs$sets <- gs$sets[!grepl("^ref_", names(gs$sets))]
}
logger::log_info("Features to score (", length(gs$sets), "): ",
                 paste(names(gs$sets), collapse = ", "))

logger::log_info("GSE201254: UCell maxRank = Inf")
obj <- UCell::AddModuleScore_UCell(obj, features = gs$sets, name = "_UCell",
                                   maxRank = Inf)
score_cols <- grep("_UCell$", colnames(obj@meta.data), value = TRUE)
if (length(score_cols) != 13)
  stop("Expected 13 score columns, got ", length(score_cols), ": ",
       paste(score_cols, collapse = ", "))

tp_order <- c("NoCrush", "ONC2D", "ONC7d")
meta <- obj@meta.data
agg <- aggregate(meta[, score_cols],
                 by = list(condition = factor(meta$orig.ident,
                                              levels = tp_order)),
                 FUN = median)
write.csv(agg, file.path(out_dir, "tables", "GSE201254_median_ucell.csv"),
          row.names = FALSE)
logger::log_info("Wrote GSE201254_median_ucell.csv (",
                 nrow(agg), " conditions x ", length(score_cols),
                 " features)")

logger::log_info("Script finished. Outputs in ", out_dir)

