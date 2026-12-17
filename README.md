# Five-gene transcriptional signature in knee osteoarthritis: analysis code and result tables

Code and derived result tables for the manuscript *"A five-gene transcriptional signature associated with regional cartilage damage in knee osteoarthritis"* (ADM, DUSP1, IFRD1, ETS2, TOB1).

This repository contains the analysis scripts, the numerical result tables quoted in the manuscript and supplementary tables, and the software/seed manifest. Raw expression data are **not** redistributed here; all input files are public (GEO/MSigDB) and are listed below with file names and checksums.

## Repository layout

```
scripts/                R scripts (analysis pipeline and revision audits)
results/audit_R1_R11/   R1-R11 revision audit tables (CSV)
results/audit_R12_R19/  R12-R19 revision audit tables (CSV) + Figure 4
results/supp/           Supplementary tables S2-S6 (CSV)
results/tables/         Main tables T2-T5 (CSV)
results/figures/        Figure 1-4 (PDF/PNG)
manifests/              session/seed manifest; SHA-256 of input files
```

## Input data (not included)

All files were downloaded from NCBI GEO and are expected under `data/` (see `scripts/00_setup_and_config.R` for paths); the GSE117999/GSE169077/GSE255460/GSE57218 series matrices are read from `data_cache/`.

| Dataset | GEO accession | Files used |
|---|---|---|
| Discovery scRNA-seq (Ji et al. 2019) | GSE104782 | `GSE104782_allcells_UMI_count.txt.gz` |
| Bulk cartilage RNA-seq (Fisch et al. 2018) | GSE114007 | `GSE114007_normal_normalized.counts.txt.gz`, `GSE114007_OA_normalized.counts.txt.gz`, `GSE114007-GPL11154_series_matrix.txt.gz`, `GSE114007-GPL18573_series_matrix.txt.gz` |
| Same-knee scRNA-seq (Chou et al. 2020) | GSE152805 | `data/gse152805/` (per-donor MT/oLT matrices) |
| Cartilage microarray | GSE169077 | `data_cache/GSE169077_series_matrix.txt.gz` |
| Cartilage microarray | GSE117999 | `data_cache/GSE117999_series_matrix.txt.gz` |
| Regional loading scRNA-seq | GSE255460 | `data_cache/GSE255460_series_matrix.txt.gz` |
| RAAK mixed knee/hip paired cartilage | GSE57218 | `data_cache/GSE57218_series_matrix.txt.gz` |
| Synovium comparators | GSE55235, GSE55457 | `data/GSE55235_series_matrix.txt.gz`, `data/GSE55457_series_matrix.txt.gz` |
| Affymetrix HG-U133A annotation | GPL96 | `data/GPL96.annot.gz` |
| Hallmark gene sets | MSigDB 2026.1.Hs | via `msigdbr` 26.1.1 |

`manifests/data_checksums.md` lists SHA-256 checksums for the input files used in the final analyses.

## How to run

1. Install R (4.4.3 or later) and the packages listed in `manifests/session_and_seeds_manifest.txt` (key: limma 4.0.0, edgeR 5.0.0, clubSandwich 0.7.1, MASS 7.3.65, destiny 3.28.0, UCell 2.18.0, pROC 1.19.1, msigdbr 26.1.1).
2. Put the input files under `data/` and `data_cache/` as described above and `setwd()` to the repository root.
3. Run the scripts in order:

```r
source("scripts/00_setup_and_config.R")
source("scripts/01_GSE104782_within_knee_revised.R")
source("scripts/02_Katsoula2024_external_replication.R")
source("scripts/03_bulk_cohorts_and_synovium_fix.R")
source("scripts/04_GSE114007_confounding_audit_and_GSEA.R")
source("scripts/05_genetics_slim_no_pooling.R")
source("scripts/06_export_manuscript_report_and_citations.R")
source("scripts/07_revision_fixes.r")
source("scripts/run_audit_R1_R11.R")
source("scripts/run_audit_R12_R19.R")
```

`run_audit_R12_R19.R` writes its outputs to `output/audit_R12_R19/`; `run_audit_R1_R11.R` writes to `output/audit_R1_R11/`. Analyses use the seeds recorded in `manifests/session_and_seeds_manifest.txt` (2026, 20261214, 202604).

`scripts/run_R13_only.R` runs only the R13 clustering-sensitivity block (no other outputs overwritten); `scripts/compute_117999_auc_ci.R` reproduces the GSE117999 AUC/DeLong CI quoted in Figure 4C.

## Outputs

- `results/audit_R1_R11/`: R1 (ETS2 direction), R2 (donor-level checks), R3 (residual score audit), R4 (DPT exact P), R5/R6 (Kitagawa), R7 (GSE57218), R10 (nested CV), R11 (age overlap).
- `results/audit_R12_R19/`: R12 (subcluster pseudobulk), R13 (clustering sensitivity), R14 (DPT sensitivity/null), R15 (paired CV increment), R16 (NB GLM), R17a-c (GSE117999 probe audit), R18 (50 Hallmark fry), Figure 4.
- `results/tables/`, `results/supp/`: values used in main Tables 2-5 and Supplementary Tables S2-S6.

## Notes

- GSE104782 is a transcript (read) count matrix; values are not UMI-deduplicated (see manuscript Methods).
- GSE114007 matrices were already on a log2 scale; log2 transformation is applied only when a matrix maximum exceeds 50 (scale guard).
- `results/audit_R12_R19/R18_Hallmark50_fry_complete_table.csv` is the final Hallmark table (msigdbr 26.1.1; HALLMARK_HYPOXIA N = 191, or 189 after removing ADM/DUSP1).
- Scripts `07_revision_fixes.r` must be run after `04_...` and before `run_audit_*` (it re-defines some helper objects).

## License / contact

Code: see `LICENSE`. Correspondence: [to be completed by the authors].
