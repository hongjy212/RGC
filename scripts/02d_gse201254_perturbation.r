#!/usr/bin/env Rscript
# ============================================================
# 02d_gse201254_perturbation.r  (v3)
# Purpose: OXPHOS trajectory across genotypes and time points
#          in GSE201254 (Jacobi et al., Neuron 2022), to ask
#          whether pro-regenerative interventions (Pten KO,
#          Pten+CNTF, Pten/Socs3+CNTF) attenuate the injury-
#          induced OXPHOS decline relative to Control.
#          Produces Figure S4A-C.
#
# v3 change vs v2:
#   - Removed in-figure titles from Figure S4A/B/C
#     (labs title dropped; theme(plot.title = element_blank())
#     added) so that titles live only in the figure legends.
#
# v2 change vs v1:
#   - No logic change. Added a "Features to score (5)" log line
#     for consistency with 02a/02b/02c, and an assertion that
#     exactly five complexes are scored.
#
# Inputs:
#   raw/GSE201254/GSE201254_count_mat_*.csv.gz  (12 conditions)
#   config/gene_sets.yaml
#   Human.MitoCarta3.0.xls
# Outputs:
#   results/02d_gse201254_perturbation/{tables,figures,logs}
# ============================================================

root_dir <- "E:/retina_tools/aging_rgc_axon/RGC"
env_base <- Sys.getenv("RGC_BASE", unset = "")
if (nzchar(env_base)) root_dir <- env_base
root_dir <- normalizePath(root_dir, mustWork = TRUE)
source(file.path(root_dir, "config", "paths.r"))
source(file.path(root_dir, "config", "load_gene_sets.r"))

suppressPackageStartupMessages({
  library(logger); library(data.table); library(Seurat)
  library(UCell); library(dplyr); library(tidyr); library(ggplot2)
})

out_dir <- out_dir_for("02d_gse201254_perturbation")
log_file <- file.path(out_dir, "logs",
                      paste0("02d_gse201254_perturbation_",
                             format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))
logger::log_threshold("INFO")
logger::log_appender(logger::appender_tee(log_file))
logger::log_info("Script started: 02d_gse201254_perturbation.r (v3)")
logger::log_info("out_dir = ", out_dir)

need_dir(DIR_GSE201254); need_file(MITOCARTA); need_file(GENE_SET_CFG)

cond_files <- list(
  Control_NoCrush       = list(f = "GSE201254_count_mat_Control-NoCrush.csv.gz",
                               genotype = "Control",         timepoint = "NoCrush"),
  Control_ONC2D         = list(f = "GSE201254_count_mat_Control-ONC2D.csv.gz",
                               genotype = "Control",         timepoint = "ONC2D"),
  Control_ONC7d         = list(f = "GSE201254_count_mat_Control-ONC7d.csv.gz",
                               genotype = "Control",         timepoint = "ONC7d"),
  Pten_NoCrush          = list(f = "GSE201254_count_mat_Pten-NoCrush.csv.gz",
                               genotype = "Pten",            timepoint = "NoCrush"),
  Pten_ONC2D            = list(f = "GSE201254_count_mat_Pten-ONC2D.csv.gz",
                               genotype = "Pten",            timepoint = "ONC2D"),
  Pten_ONC7d            = list(f = "GSE201254_count_mat_Pten-ONC7d.csv.gz",
                               genotype = "Pten",            timepoint = "ONC7d"),
  PtenCNTF_NoCrush      = list(f = "GSE201254_count_mat_Pten-CNTF-NoCrush.csv.gz",
                               genotype = "Pten+CNTF",       timepoint = "NoCrush"),
  PtenCNTF_ONC7d        = list(f = "GSE201254_count_mat_Pten-CNTF-ONC7d.csv.gz",
                               genotype = "Pten+CNTF",       timepoint = "ONC7d"),
  PtenSocs3CNTF_NoCrush = list(f = "GSE201254_count_mat_PtenSocs3-CNTF-NoCrush.csv.gz",
                               genotype = "Pten/Socs3+CNTF", timepoint = "NoCrush"),
  PtenSocs3CNTF_ONC2D   = list(f = "GSE201254_count_mat_PtenSocs3-CNTF-ONC2D.csv.gz",
                               genotype = "Pten/Socs3+CNTF", timepoint = "ONC2D"),
  PtenSocs3CNTF_ONC7d   = list(f = "GSE201254_count_mat_PtenSocs3-CNTF-ONC7d.csv.gz",
                               genotype = "Pten/Socs3+CNTF", timepoint = "ONC7d"),
  PtenSocs3CNTF_ONC21d  = list(f = "GSE201254_count_mat_PtenScos3-CNTF-ONC21d.csv.gz",
                               genotype = "Pten/Socs3+CNTF", timepoint = "ONC21d")
)

present <- sapply(cond_files, function(x) file.exists(file.path(DIR_GSE201254, x$f)))
logger::log_info("Conditions present: ", sum(present), "/", length(present))
if (any(!present)) {
  logger::log_warn("Missing: ", paste(names(cond_files)[!present], collapse = ", "))
}
cond_use <- cond_files[present]
if (length(cond_use) == 0) stop("No input files found.", call. = FALSE)

obj_list <- list()
for (nm in names(cond_use)) {
  f <- file.path(DIR_GSE201254, cond_use[[nm]]$f)
  logger::log_info("Reading ", nm, ": ", basename(f))
  m <- data.table::fread(f, data.table = FALSE)
  rownames(m) <- m[[1]]; m <- m[, -1]
  colnames(m) <- paste(nm, colnames(m), sep = "_")
  obj_list[[nm]] <- Seurat::CreateSeuratObject(
    counts = Matrix::Matrix(as.matrix(m), sparse = TRUE), project = nm)
  obj_list[[nm]]$genotype  <- cond_use[[nm]]$genotype
  obj_list[[nm]]$timepoint <- cond_use[[nm]]$timepoint
  message("Read ", nm, ": ", ncol(obj_list[[nm]]), " cells")
  rm(m); gc()
}
obj <- Reduce(function(a, b) merge(a, b), obj_list)
obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
obj[["percent.mt"]] <- Seurat::PercentageFeatureSet(obj, pattern = "^mt-")
logger::log_info("Merged: ", ncol(obj), " cells x ", nrow(obj), " genes")

gs <- load_gene_sets(GENE_SET_CFG, "Li", MITOCARTA, rownames(obj), GMT_DIR)
oxphos_sets <- gs$sets[names(gs$sets) %in% c("CI","CII","CIII","CIV","CV")]
if (length(oxphos_sets) != 5) {
  stop("Expected exactly five OXPHOS complexes, got: ",
       paste(names(oxphos_sets), collapse = ", "), call. = FALSE)
}
logger::log_info("Features to score (5): ",
                 paste(names(oxphos_sets), sapply(oxphos_sets, length),
                       sep = "=", collapse = ", "))

old_cols <- grep("_UCell$", colnames(obj@meta.data), value = TRUE)
if (length(old_cols) > 0) {
  obj@meta.data <- obj@meta.data[, !colnames(obj@meta.data) %in% old_cols]
}
logger::log_info("Scoring with UCell (maxRank = Inf).")
obj <- UCell::AddModuleScore_UCell(obj, features = oxphos_sets,
                                    name = "_UCell", maxRank = Inf)
score_cols <- grep("_UCell$", colnames(obj@meta.data), value = TRUE)
if (length(score_cols) != 5)
  stop("Expected 5 score columns, got ", length(score_cols), ": ",
       paste(score_cols, collapse = ", "), call. = FALSE)

meta <- obj@meta.data
meta$genotype  <- factor(meta$genotype,
                         levels = c("Control", "Pten", "Pten+CNTF", "Pten/Socs3+CNTF"))
meta$timepoint <- factor(meta$timepoint,
                         levels = c("NoCrush", "ONC2D", "ONC7d", "ONC21d"))

agg <- aggregate(meta[, score_cols],
                 by = list(genotype = meta$genotype,
                           timepoint = meta$timepoint),
                 FUN = median)
n_cells <- aggregate(meta$orig.ident,
                     by = list(genotype = meta$genotype,
                               timepoint = meta$timepoint),
                     FUN = length)
agg$n <- n_cells$x
write.csv(agg, file.path(out_dir, "tables", "genotype_timepoint_median_ucell.csv"),
          row.names = FALSE)
print(agg)

ctrl <- agg[agg$genotype == "Control", ]
delta_rows <- list()
for (i in seq_len(nrow(agg))) {
  g <- agg$genotype[i]; tp <- agg$timepoint[i]
  if (g == "Control") next
  c_row <- ctrl[ctrl$timepoint == tp, ]
  if (nrow(c_row) == 0) next
  d <- data.frame(genotype = g, timepoint = tp)
  for (sc in score_cols) d[[sc]] <- agg[[sc]][i] - c_row[[sc]][1]
  delta_rows[[length(delta_rows) + 1]] <- d
}
if (length(delta_rows) > 0) {
  delta_df <- do.call(rbind, delta_rows)
  write.csv(delta_df, file.path(out_dir, "tables", "delta_vs_control.csv"),
            row.names = FALSE)
  logger::log_info("Wrote delta_vs_control.csv (", nrow(delta_df), " rows)")
}

saveRDS(obj@meta.data, file.path(out_dir, "meta_with_ucell.rds"))
logger::log_info("Saved meta_with_ucell.rds")

long <- agg %>%
  pivot_longer(cols = all_of(score_cols), names_to = "complex",
               values_to = "median_score") %>%
  mutate(complex = sub("_UCell$", "", complex))

p_facet <- ggplot(long, aes(x = timepoint, y = median_score,
                            color = genotype, group = genotype)) +
  geom_line(linewidth = 0.6) + geom_point(size = 1.5) +
  facet_wrap(~ complex, ncol = 3) +
  scale_color_manual(values = c(Control = "#4C72B0", Pten = "#DD8452",
                                `Pten+CNTF` = "#55A868",
                                `Pten/Socs3+CNTF` = "#C44E52")) +
  labs(x = "Time after ONC", y = "Median UCell score",
       color = "Genotype") +
  theme_bw(base_size = 10) +
  theme(panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 30, hjust = 1),
        plot.title = element_blank())
ggsave(file.path(out_dir, "figures", "FigureS4A_trajectory_by_complex.pdf"),
       p_facet, width = 9, height = 5)

if (exists("delta_df") && nrow(delta_df) > 0) {
  delta_long <- delta_df %>%
    pivot_longer(cols = all_of(score_cols), names_to = "complex",
                 values_to = "delta") %>%
    mutate(complex = sub("_UCell$", "", complex))
  p_delta <- ggplot(delta_long, aes(x = timepoint, y = delta,
                                    color = genotype, group = genotype)) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
    geom_line(linewidth = 0.6) + geom_point(size = 1.5) +
    facet_wrap(~ complex, ncol = 3) +
    scale_color_manual(values = c(Pten = "#DD8452",
                                  `Pten+CNTF` = "#55A868",
                                  `Pten/Socs3+CNTF` = "#C44E52")) +
    labs(x = "Time after ONC", y = "Delta vs Control (median UCell)",
         color = "Genotype") +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          axis.text.x = element_text(angle = 30, hjust = 1),
          plot.title = element_blank())
  ggsave(file.path(out_dir, "figures", "FigureS4B_delta_vs_control.pdf"),
         p_delta, width = 9, height = 5)
}

p_ctrl <- ggplot(long %>% filter(genotype == "Control"),
                 aes(x = timepoint, y = median_score,
                     color = complex, group = complex)) +
  geom_line(linewidth = 0.8) + geom_point(size = 2) +
  scale_color_manual(values = c(CI = "#C44E52", CII = "#8C8C8C",
                                CIII = "#4C72B0", CIV = "#55A868",
                                CV = "#8172B2")) +
  labs(x = "Time after ONC", y = "Median UCell score",
       color = "OXPHOS complex") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        plot.title = element_blank())
ggsave(file.path(out_dir, "figures", "FigureS4C_control_only.pdf"),
       p_ctrl, width = 7, height = 5)

logger::log_info("All outputs written to: ", out_dir)
logger::log_info("Script finished successfully.")

