# Heterogeneous OXPHOS Responses Across Complexes and Regulatory Layers Following Optic Nerve Crush

Analysis code for the manuscript submitted to *Molecular Neurobiology*.

## Contents

All analyses were performed in R 4.6.0. Scripts are numbered in pipeline order:

| Script | Purpose |
|---|---|
| `01`–`02c` | Data import and UCell scoring for GSE137398, GSE201254, GSE206626 (incl. RAG-set scoring with Li and Jacobi definitions) |
| `03a`–`03h` | ATAC-seq promoter analysis (GSE184547), promoter–RNA coupling, TF expression screen, promoter motif enrichment |
| `04` | Subtype-resolved scoring (GSE137398) |
| `05` | 3′ UTR AU-rich element (ARE) density analysis |
| `06a`–`06b` | ARE-binding protein expression dynamics; miRNA seed and RBP motif analysis |
| `07` | Complex II expression-matched null distributions |
| `08` | Pseudobulk module scoring and concordance |
| `09` | RAG definition dissection (downsampling, leave-one-out, reference signatures) |
| `10`–`10b` | Pipeline-internal validation datasets (not cited in the manuscript) |
| `100A_tables_figures` | Assembles all supplementary tables and figures and assigns their final numbers |
| `config/gene_sets.yaml` | All gene-set definitions with provenance and versions |
| `paths.r` | Central path configuration |

## Data

Public datasets analyzed: GSE137398, GSE201254, GSE206626 (scRNA-seq) and GSE184547 (bulk ATAC-seq), all from NCBI GEO. MSigDB gene sets (v2026.2.Mm) are read from local GMT files; obtain them from https://www.gsea-msigdb.org/ (registration required).

## Reproducibility

Scripts resolve two path roots from environment variables, with the original absolute paths as fallback:

- `RGC_BASE` — project root containing `raw/`, `results/`, `config/`, `scripts/`
- `PUBDATA_ROOT` — shared public resources (MitoCarta 3.0, Lambert TF lists)

Example: `Sys.setenv(RGC_BASE = "/data/RGC", PUBDATA_ROOT = "/data/pubdata")`, then run the scripts in numeric order. Table and figure numbers in the manuscript are assigned exclusively by `100A_tables_figures`.

## Citation

If you use this code, please cite the manuscript (citation to be added upon publication).
