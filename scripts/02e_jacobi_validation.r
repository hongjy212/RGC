#!/usr/bin/env Rscript
# ============================================================
# 02e_jacobi_validation.r  (v5)
# Purpose: Independent validation of the regenerating vs
#          non-regenerating OXPHOS pattern in GSE202154
#          (Jacobi et al., Neuron 2022).
#
# GSE202154 contains four samples:
#   PSCCreMRpos (179 cells) = Pten/Socs3 CKO + CNTF, retrogradely
#                             labelled regenerating RGCs (21 pdc)
#   PSCCreMRneg  (66 cells) = same genotype, MR- non-regenerating
#   PCreMRpos   (120 cells) = Pten CKO, MR+ (no MR- pair)
#   PCCreMRpos   (46 cells) = Pten/Socs3 CKO, MR+ (no MR- pair)
#
# Only PSCCreMRpos vs PSCCreMRneg form a true regenerating vs
# non-regenerating contrast. The other two MR+ samples are
# excluded so that the comparison is not diluted.
#
# v5 change vs v4:
#   - Only PSCCreMRpos and PSCCreMRneg are used. The other two
#     MR+ samples are dropped with an explicit log line.
#   - grp is now regenerating (PSCCreMRpos) vs surviving
#     (PSCCreMRneg), matching the 02b/02c naming.
#   - The Li-vs-Jacobi delta comparison is kept, because
#     group_med now has the same two levels as 02b's Li table.
#
# Inputs:
#   raw/GSE202154/GSE202154_ss2_count_matrix.csv.gz
#   config/gene_sets.yaml
#   Human.MitoCarta3.0.xls
#   results/02b_gse206626_rag_li/tables/reg_vs_sur_median_by_group.csv
# Outputs: results/02e_jacobi_validation/{tables,figures,logs}
# ============================================================

root_dir <- "E:/retina_tools/aging_rgc_axon/RGC"
env_base <- Sys.getenv("RGC_BASE", unset = "")
if (nzchar(env_base)) root_dir <- env_base
root_dir <- normalizePath(root_dir, mustWork = TRUE)
source(file.path(root_dir, "config", "paths.r"))
source(file.path(root_dir, "config", "load_gene_sets.r"))

suppressPackageStartupMessages({
  library(logger); library(data.table); library(UCell)
  library(dplyr); library(tidyr); library(ggplot2)
})

opt <- list(
  out_dir   = file.path(RES, "02e_jacobi_validation"),
  ss2_file  = file.path(RAW, "GSE202154",
                        "GSE202154_ss2_count_matrix.csv.gz"),
  min_size  = 1e6,
  log_level = "INFO"
)

dir.create(opt$out_dir, recursive = TRUE, showWarnings = FALSE)
tab_dir <- file.path(opt$out_dir, "tables")
fig_dir <- file.path(opt$out_dir, "figures")
log_dir <- file.path(opt$out_dir, "logs")
for (d in c(tab_dir, fig_dir, log_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

log_file <- file.path(log_dir, paste0("02e_jacobi_validation_",
                                      format(Sys.time(), "%Y%m%d_%H%M%S"),
                                      ".log"))
logger::log_threshold(opt$log_level)
logger::log_appender(logger::appender_tee(log_file))
logger::log_info("Script started: 02e_jacobi_validation.r (v5)")
logger::log_info("ss2_file (expected) = ", opt$ss2_file)

need_file(MITOCARTA); need_file(GENE_SET_CFG)

# ============================================================
# File discovery
# ============================================================
find_gse202154_files <- function() {
  dirs <- c(file.path(RAW, "GSE202154"), file.path(RAW, "GSE202155"))
  dirs <- dirs[dir.exists(dirs)]
  if (length(dirs) == 0) return(character(0))
  pat <- "\\.(csv|txt|tsv)(\\.gz)?$"
  fs <- unlist(lapply(dirs, function(d)
    list.files(d, pattern = pat, full.names = TRUE, recursive = TRUE)))
  fs <- fs[!grepl("(metadata|barcode|features|genes\\.tsv|README|Table_S4|MRpos|clean|DEG)",
                  fs, ignore.case = TRUE)]
  if (length(fs) > 0) fs <- fs[file.info(fs)$size >= opt$min_size]
  fs
}

classify_files <- function(fs) {
  if (length(fs) == 0) return(list(mode = "none", files = character(0)))
  per_sample <- fs[grepl("(reg[0-9]|sur[0-9]|regRGC|surRGC)", fs,
                          ignore.case = TRUE)]
  if (length(per_sample) >= 2) {
    return(list(mode = "per_sample", files = sort(per_sample)))
  }
  sizes <- file.info(fs)$size
  list(mode = "merged", files = fs[which.max(sizes)])
}

read_one_matrix <- function(f) {
  m <- data.table::fread(f, data.table = FALSE, header = TRUE)
  gene_col <- NA_integer_
  for (j in seq_len(min(5, ncol(m)))) {
    if (any(grepl("[A-Za-z]", as.character(m[[j]][1:min(50, nrow(m))])))) {
      gene_col <- j; break
    }
  }
  if (is.na(gene_col))
    stop("Cannot identify gene symbol column in ", basename(f), call. = FALSE)
  g <- as.character(m[[gene_col]])
  g <- sub("^X(?=[0-9])", "", g, perl = TRUE)
  e <- as.matrix(m[, (gene_col + 1):ncol(m), drop = FALSE])
  storage.mode(e) <- "numeric"; rownames(e) <- g
  if (anyDuplicated(rownames(e)) > 0)
    stop("Duplicated gene symbols in ", basename(f), call. = FALSE)
  if (anyNA(e))
    stop("Expression matrix has ", sum(is.na(e)), " NA after numeric coercion in ",
         basename(f), ". Is this really a count matrix?", call. = FALSE)
  e
}

fs <- find_gse202154_files()
info <- classify_files(fs)
if (info$mode == "none") {
  stop("No GSE202154/GSE202155 expression matrix found.\n",
       "Expected: ", opt$ss2_file, "\n",
       "Searched: ", file.path(RAW, "GSE202154"), " and ",
       file.path(RAW, "GSE202155"), call. = FALSE)
}
logger::log_info("Found ", length(info$files), " file(s); mode = ", info$mode)
logger::log_info("Files: ", paste(basename(info$files), collapse = ", "))

expr <- read_one_matrix(info$files[1])
logger::log_info("Matrix: ", nrow(expr), " genes x ", ncol(expr), " cells")

# ============================================================
# Restrict to PSCCreMRpos vs PSCCreMRneg
# ============================================================
col_names <- colnames(expr)
sample_id <- sub("_.*$", "", col_names)

keep_samples <- c("PSCCreMRpos", "PSCCreMRneg")
n_before <- ncol(expr)
keep_cells <- sample_id %in% keep_samples
expr <- expr[, keep_cells, drop = FALSE]
sample_id <- sample_id[keep_cells]
logger::log_info("Restricted to ", paste(keep_samples, collapse = " vs "),
                 ": ", ncol(expr), " of ", n_before, " cells retained.")
if (ncol(expr) == 0)
  stop("No cells matched PSCCreMRpos/PSCCreMRneg. Column prefixes seen: ",
       paste(unique(sub("_.*$", "", col_names)), collapse = ", "), call. = FALSE)

grp <- dplyr::case_when(
  sample_id == "PSCCreMRpos" ~ "regenerating",
  sample_id == "PSCCreMRneg" ~ "surviving",
  TRUE ~ NA_character_
)
logger::log_info("Group counts: ",
                 paste(names(table(grp)), table(grp), sep = "=", collapse = ", "))
logger::log_info("Sample counts: ",
                 paste(names(table(sample_id)), table(sample_id),
                       sep = "=", collapse = ", "))

# ============================================================
# Gene sets and scoring
# ============================================================
gs <- load_gene_sets(GENE_SET_CFG, "Jacobi", MITOCARTA, rownames(expr), GMT_DIR)
keep_sets <- c("CI", "CII", "CIII", "CIV", "CV", "RAGs_Jacobi")
missing_sets <- setdiff(keep_sets, names(gs$sets))
if (length(missing_sets) > 0)
  stop("Missing gene sets: ", paste(missing_sets, collapse = ", "), call. = FALSE)
gs_use <- gs$sets[keep_sets]
empty_sets <- names(gs_use)[sapply(gs_use, length) == 0]
if (length(empty_sets) > 0)
  stop("Empty gene sets: ", paste(empty_sets, collapse = ", "), call. = FALSE)
logger::log_info("Features to score (6): ",
                 paste(names(gs_use), sapply(gs_use, length),
                       sep = "=", collapse = ", "))

scores <- UCell::ScoreSignatures_UCell(expr, features = gs_use, maxRank = Inf)
if (ncol(scores) != 6)
  stop("Expected 6 score columns, got ", ncol(scores), call. = FALSE)

cell_df <- data.frame(cell = rownames(scores), sample = sample_id,
                      group = grp, scores, check.names = FALSE)
write.csv(cell_df, file.path(tab_dir, "jacobi_cell_scores.csv"), row.names = FALSE)

score_cols <- grep("_UCell$", colnames(cell_df), value = TRUE)
sample_med <- cell_df %>%
  group_by(sample, group) %>%
  summarise(across(all_of(score_cols), median), .groups = "drop")
write.csv(sample_med, file.path(tab_dir, "jacobi_median_by_sample.csv"), row.names = FALSE)
print(sample_med)

group_med <- cell_df %>%
  group_by(group) %>%
  summarise(across(all_of(score_cols), median), .groups = "drop")
write.csv(group_med, file.path(tab_dir, "jacobi_median_by_group.csv"), row.names = FALSE)
print(group_med)

pvals <- sapply(score_cols, function(col)
  wilcox.test(cell_df[[col]] ~ cell_df$group)$p.value)
pval_df <- data.frame(feature = sub("_UCell$", "", names(pvals)),
                      p_wilcox = pvals, FDR = p.adjust(pvals, "BH"))
write.csv(pval_df, file.path(tab_dir, "jacobi_reg_vs_sur_wilcox.csv"), row.names = FALSE)
print(pval_df)

# ============================================================
# Li-vs-Jacobi delta comparison (GSE206626 vs GSE202154)
# ============================================================
li_path <- file.path(RES, "02b_gse206626_rag_li",
                     "tables", "reg_vs_sur_median_by_group.csv")
if (file.exists(li_path)) {
  li <- read.csv(li_path)
  names(li) <- sub("_UCell$", "", names(li))
  names(group_med) <- sub("_UCell$", "", names(group_med))
  common_feats <- intersect(c("CI", "CII", "CIII", "CIV", "CV"),
                            intersect(names(li), names(group_med)))
  if (length(common_feats) > 0) {
    comp <- data.frame(feature = common_feats)
    comp$delta_Li <- sapply(common_feats, function(f)
      li[[f]][li$group == "regenerating"] - li[[f]][li$group == "surviving"])
    comp$delta_Jacobi <- sapply(common_feats, function(f)
      group_med[[f]][group_med$group == "regenerating"] -
      group_med[[f]][group_med$group == "surviving"])
    comp$concordant <- sign(comp$delta_Li) == sign(comp$delta_Jacobi)
    write.csv(comp, file.path(tab_dir, "reg_vs_sur_delta_li_vs_jacobi.csv"),
              row.names = FALSE)
    print(comp)
  }
} else {
  logger::log_warn("Li median-by-group table not found at ", li_path,
                   "; skipping Li-vs-Jacobi comparison.")
}

# ============================================================
# Figure
# ============================================================
plot_feats <- intersect(c("CI", "CII", "CIII", "CIV", "CV"), names(group_med))
long_plot <- cell_df %>%
  select(sample, group, all_of(paste0(plot_feats, "_UCell"))) %>%
  pivot_longer(-c(sample, group), names_to = "complex", values_to = "score") %>%
  mutate(complex = sub("_UCell$", "", complex)) %>%
  group_by(sample, group, complex) %>%
  summarise(median = median(score, na.rm = TRUE), .groups = "drop")

p <- ggplot(long_plot, aes(x = complex, y = median, color = group)) +
  geom_point(position = position_dodge(width = 0.4), size = 2.5) +
  stat_summary(aes(group = group), fun = median, geom = "line",
               position = position_dodge(width = 0.4), linewidth = 0.6) +
  scale_color_manual(values = c(regenerating = "#C44E52",
                                surviving    = "#4C72B0")) +
  labs(x = "OXPHOS complex", y = "Median UCell score (per sample)",
       color = "Group",
       title = "GSE202154: PSCCreMRpos (regen) vs PSCCreMRneg (non-regen)") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank())
ggsave(file.path(fig_dir, "jacobi_reg_vs_sur_oxphos.pdf"),
       p, width = 7, height = 4.5)

logger::log_info("All outputs written to: ", opt$out_dir)
logger::log_info("Script finished successfully.")

