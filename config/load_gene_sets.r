# RGC/config/load_gene_sets.r
# Reads gene_sets.yaml and returns list(sets=..., meta=...).
# Gene sets are resolved from one of three sources, in this order:
#   1. gmt:     local MSigDB GMT file + term name (no gene symbols in YAML)
#   2. msigdb:  msigdbr runtime query (legacy; triggers Zenodo download)
#   3. genes:   explicit gene vector (for curated sets with no public GMT)
# RAG sets can be resolved from a clean CSV/XLSX via from_table.
# Requires: yaml, readxl, babelgene, clusterProfiler, logger

suppressPackageStartupMessages({
  library(yaml); library(readxl); library(babelgene)
  library(clusterProfiler); library(logger)
})

`%||%` <- function(a, b) if (is.null(a)) b else a

read_table_any <- function(path, sheet = 1) {
  if (grepl("\\.csv$", path, ignore.case = TRUE)) {
    read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    as.data.frame(readxl::read_excel(path, sheet = sheet))
  }
}

load_gene_sets <- function(cfg_path, rag_version, mitocarta_path, available_genes,
                            gmt_dir = GMT_DIR) {
  cfg <- yaml::read_yaml(cfg_path)
  sets <- list(); meta <- list()

  # ---- OXPHOS from MitoCarta ----
  ox <- cfg$oxphos
  pathways <- readxl::read_excel(mitocarta_path, sheet = "C MitoPathways")
  for (full_name in names(ox$complex_map)) {
    short <- ox$complex_map[[full_name]]
    row <- pathways[pathways$MitoPathway == full_name, ]
    if (nrow(row) == 0) { sets[[short]] <- character(0); next }
    genes <- trimws(strsplit(row$Genes, "[,\\s]+")[[1]])
    genes <- genes[genes != ""]
    mouse <- unique(babelgene::orthologs(genes = genes, species = "mouse",
                                          human = TRUE)$symbol)
    mouse <- mouse[!is.na(mouse) & mouse != ""]
    sets[[short]] <- intersect(mouse, available_genes)
    meta[[short]] <- list(source = ox$source, version = ox$version, note = NA)
    logger::log_info("Gene set ", short, ": ", length(sets[[short]]),
                     " genes from MitoCarta [", full_name, "]")
  }

  # ---- Metabolic: gmt > msigdb > genes ----
  for (nm in names(cfg$metabolic)) {
    entry <- cfg$metabolic[[nm]]
    if (!is.null(entry$gmt)) {
      gmt_path <- file.path(gmt_dir, entry$gmt$file)
      if (!file.exists(gmt_path)) stop("Missing GMT: ", gmt_path)
      g <- clusterProfiler::read.gmt(gmt_path)
      genes <- unique(g$gene[g$term == entry$gmt$term])
      if (length(genes) == 0)
        stop("Term not found in ", entry$gmt$file, ": ", entry$gmt$term)
      sets[[nm]] <- intersect(genes, available_genes)
      meta[[nm]] <- list(source = entry$source, version = entry$version,
                         note = entry$note %||% NA)
      logger::log_info("Gene set ", nm, ": ", length(sets[[nm]]),
                       " genes from ", entry$gmt$file, " [", entry$gmt$term, "]")
    } else if (!is.null(entry$msigdb)) {
      m <- entry$msigdb
      args <- list(db_species = m$db_species, species = m$species,
                   collection = m$collection)
      if (!is.null(m$subcollection)) args$subcollection <- m$subcollection
      df <- do.call(msigdbr::msigdbr, args)
      genes <- unique(df$gene_symbol[df$gs_name == m$gs_name])
      sets[[nm]] <- intersect(genes, available_genes)
      meta[[nm]] <- list(source = entry$source, version = entry$version,
                         note = entry$note %||% NA)
      logger::log_info("Gene set ", nm, ": ", length(sets[[nm]]),
                       " genes from msigdbr [", m$gs_name, "]")
    } else {
      sets[[nm]] <- intersect(entry$genes, available_genes)
      meta[[nm]] <- list(source = entry$source, version = entry$version,
                         note = entry$note %||% NA)
      logger::log_info("Gene set ", nm, ": ", length(sets[[nm]]),
                       " genes from curated list")
    }
  }

  # ---- RAG: Li or Jacobi ----
  rag <- cfg$rag[[rag_version]]
  if (is.null(rag)) stop("Unknown RAG set: ", rag_version)
  tag <- paste0("RAGs_", rag_version)
  if (!is.null(rag$from_table)) {
    ft <- rag$from_table
     ft_path <- ft$path
    if (!grepl("^([A-Za-z]:[/\\\\]|/|\\\\\\\\)", ft_path)) {
      ft_path <- file.path(Sys.getenv("RGC_BASE",
        unset = "E:/retina_tools/aging_rgc_axon/RGC"), ft_path)
    }
    tb <- read_table_any(ft_path, sheet = ft$sheet %||% 1)
    keep <- tb[[ft$filter$direction_column]] == ft$filter$direction_value &
            tb[[ft$filter$logfc_column]]  >= ft$filter$logfc_min &
            tb[[ft$filter$fdr_column]]    <= ft$filter$fdr_max
    genes <- unique(tb[[ft$gene_column]][keep])
    sets[[tag]] <- intersect(genes, available_genes)
    logger::log_info("Gene set ", tag, ": ", length(sets[[tag]]),
                     " genes from ", basename(ft$path),
                     " [", ft$filter$direction_value,
                     ", logFC>=", ft$filter$logfc_min,
                     ", FDR<=", ft$filter$fdr_max, "]")
  } else {
    sets[[tag]] <- intersect(rag$genes, available_genes)
    logger::log_info("Gene set ", tag, ": ", length(sets[[tag]]),
                     " genes from curated list")
  }
  meta[[tag]] <- list(source = rag$source, version = rag$version,
                      note = rag$note %||% NA)

  list(sets = sets, meta = meta)
}

