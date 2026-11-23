# RGC/config/paths.r
# Sourced by analysis scripts. No absolute path is hard-coded in scripts.

BASE <- Sys.getenv("RGC_BASE",
                   unset = "E:/retina_tools/aging_rgc_axon/RGC")
RAW  <- file.path(BASE, "raw")
RES  <- file.path(BASE, "results")
CFG  <- file.path(BASE, "config")

MITOCARTA <- Sys.getenv("MITOCARTA_XLS",
                        unset = "E:/retina_tools/pubdata/MitoCarta/Human.MitoCarta3.0.xls")
GMT_DIR   <- Sys.getenv("MSIGDB_DIR",
                        unset = "E:/retina_tools/pubdata/msigdb")

DIR_GSE137398 <- file.path(RAW, "GSE137398")
DIR_GSE201254 <- file.path(RAW, "GSE201254")
DIR_GSE206626 <- file.path(RAW, "GSE206626")
DIR_GSE184547 <- file.path(RAW, "GSE184547")
DIR_GSE202154 <- file.path(RAW, "GSE202154")

GENE_SET_CFG <- Sys.getenv("GENE_SET_CFG",
                           unset = file.path(CFG, "gene_sets.yaml"))

need_dir  <- function(p) if (!dir.exists(p))  stop("Missing dir: ",  p, call. = FALSE)
need_file <- function(p) if (!file.exists(p)) stop("Missing file: ", p, call. = FALSE)

out_dir_for <- function(tag) {
  d <- file.path(RES, tag)
  for (sub in c("tables", "figures", "data", "logs"))
    dir.create(file.path(d, sub), recursive = TRUE, showWarnings = FALSE)
  d
}

`%||%` <- function(a, b) if (is.null(a)) b else a

