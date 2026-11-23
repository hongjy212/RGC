#!/usr/bin/env Rscript
# ============================================================
# 02b_gse206626_rag_li.r  (v3)
# Purpose: Score 13 features (OXPHOS complexes, metabolic
#          pathways, and the RAG set) in GSE206626
#          regenerating vs surviving RGCs using the Li (5-gene)
#          RAG definition, and test regenerating-vs-surviving
#          differences and OXPHOS-RAG correlations at the
#          group, sample, and cell level. Figure and table
#          numbers are assigned by 100A_tables_figures.
#
# v3 change vs v2:
#   - Header purpose line rewritten to describe analysis
#     content instead of figure/table numbers, which belong
#     to 100A_tables_figures. No code or output changed.
#
# v2 change vs v1:
#   - After load_gene_sets(), ref_* sets are dropped from
#     gs$sets before scoring. Without this filter, 02b scores
#     17 features (13 canonical + 4 ref_*) instead of 13, and
#     10_1's Table S1 assertion (nrow == 13) aborts.
#   - cor.test() now uses exact = FALSE to suppress the
#     "cannot compute exact p-value with ties" warning; UCell
#     scores contain many ties, and the asymptotic p-value is
#     the same one used in 09's Q1.
#
# Inputs:
#   raw/GSE206626/*.txt.gz
#   config/gene_sets.yaml
#   Human.MitoCarta3.0.xls
# Outputs: results/02b_gse206626_rag_li/{tables,data,figures,logs}
# ============================================================

root_dir <- "E:/retina_tools/aging_rgc_axon/RGC"
env_base <- Sys.getenv("RGC_BASE", unset = "")
if (nzchar(env_base)) root_dir <- env_base
root_dir <- normalizePath(root_dir, mustWork = TRUE)
source(file.path(root_dir, "config", "paths.r"))
source(file.path(root_dir, "config", "load_gene_sets.r"))

suppressPackageStartupMessages({
  library(logger); library(data.table); library(UCell)
  library(dplyr); library(tidyr); library(ggplot2); library(yaml)
})

RAG_SET <- "Li"

out_dir <- out_dir_for("02b_gse206626_rag_li")
log_file <- file.path(out_dir, "logs",
                      paste0("02b_gse206626_rag_li_",
                             format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))
logger::log_threshold("INFO")
logger::log_appender(logger::appender_tee(log_file))
logger::log_info("Script started: 02b_gse206626_rag_li.r (v3)")
logger::log_info("RAG set: ", RAG_SET)

need_dir(DIR_GSE206626); need_file(MITOCARTA); need_file(GENE_SET_CFG)

manifest  <- yaml::read_yaml(GENE_SET_CFG)$datasets
txt_files <- manifest$GSE206626$samples

is_gene_symbol <- function(x) {
  any(grepl("[A-Za-z]", as.character(x[1:min(100, length(x))])))
}
read_gse206626_matrix <- function(f) {
  m <- data.table::fread(f, data.table = FALSE, header = TRUE)
  if (is_gene_symbol(m[[1]])) {
    gene_names <- m[[1]]; expr <- as.matrix(m[, -1])
    layout <- "gene_symbol_in_col1"
  } else if (ncol(m) >= 2 && is_gene_symbol(m[[2]])) {
    gene_names <- m[[2]]; expr <- as.matrix(m[, -(1:2)])
    layout <- "gene_symbol_in_col2_V1_dropped"
  } else {
    stop("Cannot identify gene symbol column in ", basename(f), call. = FALSE)
  }
  storage.mode(expr) <- "numeric"; rownames(expr) <- gene_names
  if (anyDuplicated(rownames(expr)) > 0)
    stop("Duplicated gene symbols in ", basename(f), call. = FALSE)
  n_na <- sum(is.na(expr))
  if (n_na > 0) stop("NA in expression matrix: ", n_na, call. = FALSE)
  list(expr = expr, layout = layout, n_cells = ncol(expr), n_genes = nrow(expr))
}

# ---------- Score each sample ----------
res_txt <- list(); cell_scores_txt <- list()
for (nm in names(txt_files)) {
  f <- file.path(DIR_GSE206626, txt_files[[nm]]); need_file(f)
  logger::log_info("Reading GSE206626 ", nm, ": ", basename(f))

  mat <- read_gse206626_matrix(f)
  logger::log_info("  layout = ", mat$layout, "; ", mat$n_genes,
                   " genes x ", mat$n_cells, " cells")

  gs <- load_gene_sets(GENE_SET_CFG, RAG_SET, MITOCARTA,
                       rownames(mat$expr), GMT_DIR)
  # v2: drop ref_* sets, keep only the 13 canonical features.
  ref_dropped <- grep("^ref_", names(gs$sets), value = TRUE)
  if (length(ref_dropped) > 0) {
    logger::log_info("  dropping ref_* sets: ",
                     paste(ref_dropped, collapse = ", "))
    gs$sets <- gs$sets[!grepl("^ref_", names(gs$sets))]
  }
  empty_sets <- names(gs$sets)[sapply(gs$sets, length) == 0]
  if (length(empty_sets) > 0)
    stop("Empty gene sets: ", paste(empty_sets, collapse = ", "), call. = FALSE)
  if (length(gs$sets) != 13)
    stop("Expected 13 gene sets, got ", length(gs$sets), ": ",
         paste(names(gs$sets), collapse = ", "), call. = FALSE)

  logger::log_info("  UCell maxRank = Inf (all ", mat$n_genes, " genes)")
  scores <- UCell::ScoreSignatures_UCell(mat$expr, features = gs$sets,
                                          maxRank = Inf)

  grp <- ifelse(grepl("reg", nm), "regenerating", "surviving")
  cell_scores_txt[[nm]] <- data.frame(cell = rownames(scores), sample = nm,
                                      group = grp, scores, check.names = FALSE)
  med <- sapply(names(gs$sets), function(s)
    median(scores[, paste0(s, "_UCell")], na.rm = TRUE))
  res_txt[[nm]] <- data.frame(sample = nm, group = grp, as.list(med),
                              n_cells = nrow(scores), check.names = FALSE)
  logger::log_info("  median scores: ",
                   paste(names(med), sprintf("%.3f", med), sep = "=",
                         collapse = ", "))
  rm(mat, scores); gc()
}

res_df <- do.call(rbind, res_txt); rownames(res_df) <- NULL
write.csv(res_df, file.path(out_dir, "tables", "reg_vs_sur_median_by_sample.csv"),
          row.names = FALSE)

group_df <- res_df %>% group_by(group) %>%
  summarise(across(-c(sample, n_cells), mean), .groups = "drop")
write.csv(group_df, file.path(out_dir, "tables", "reg_vs_sur_median_by_group.csv"),
          row.names = FALSE)

cell_df <- do.call(rbind, cell_scores_txt)
write.csv(cell_df, file.path(out_dir, "data", "reg_vs_sur_cell_scores.csv"),
          row.names = FALSE)

# ---------- Wilcoxon ----------
score_cols <- grep("_UCell$", colnames(cell_df), value = TRUE)
pvals <- sapply(score_cols, function(col)
  wilcox.test(cell_df[[col]] ~ cell_df$group)$p.value)
feat_names <- sub("_UCell$", "", names(pvals))
keep <- !is.na(feat_names) & nzchar(feat_names)
pval_df <- data.frame(feature = feat_names[keep], p_wilcox = pvals[keep],
                      FDR = p.adjust(pvals[keep], "BH"))
write.csv(pval_df, file.path(out_dir, "tables", "reg_vs_sur_wilcox.csv"),
          row.names = FALSE)

# ---------- OXPHOS-RAG correlation within regenerating cells ----------
reg <- cell_df[cell_df$group == "regenerating", ]
rag_col <- paste0("RAGs_", RAG_SET, "_UCell")
ox_cols <- c("CI_UCell", "CIII_UCell", "CIV_UCell", "CV_UCell")
cor_df <- data.frame(comparison = paste0(sub("_UCell$", "", ox_cols), "_vs_RAGs"),
                     spearman_rho = NA_real_, p_value = NA_real_)
for (i in seq_along(ox_cols)) {
  # v2: exact = FALSE to avoid the tie warning; p-value is asymptotic.
  ct <- suppressWarnings(
    cor.test(reg[[ox_cols[i]]], reg[[rag_col]],
             method = "spearman", exact = FALSE))
  cor_df$spearman_rho[i] <- ct$estimate
  cor_df$p_value[i]     <- ct$p.value
}
write.csv(cor_df, file.path(out_dir, "tables", "OXPHOS_RAGs_correlation.csv"),
          row.names = FALSE)

# ---------- Gene-set provenance ----------
prov <- do.call(rbind, lapply(names(gs$meta), function(n) {
  if (!n %in% names(gs$sets)) return(NULL)
  data.frame(gene_set = n, source = gs$meta[[n]]$source,
             version = gs$meta[[n]]$version,
             n_genes = length(gs$sets[[n]]),
             note = gs$meta[[n]]$note)
}))
write.csv(prov, file.path(out_dir, "tables", "gene_set_provenance.csv"),
          row.names = FALSE)

# ---------- Plot ----------
long <- res_df %>% pivot_longer(-c(sample, group, n_cells),
                                names_to = "feature", values_to = "median_score")
p_bar <- ggplot(long, aes(x = feature, y = median_score, fill = group)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  scale_fill_manual(values = c(regenerating = "#C44E52",
                               surviving    = "#4C72B0")) +
  labs(x = NULL, y = "Mean of sample medians (UCell)", fill = "Group",
       title = paste0("reg vs sur (RAG = ", RAG_SET, ")")) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave(file.path(out_dir, "figures", "reg_vs_sur_barplot.pdf"),
       p_bar, width = 11, height = 5)

logger::log_info("Script finished. Outputs in ", out_dir)

