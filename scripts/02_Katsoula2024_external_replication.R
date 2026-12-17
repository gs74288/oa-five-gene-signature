
# ==============================================================================
# 02_Katsoula2024_external_replication.R
# ==============================================================================
source("00_setup_and_config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(readxl)
})

cat("[02] Auditing Katsoula et al. external replication & eQTL tables...\n")

xlsx_files <- list.files(PATHS$katsoula_dir, pattern = "\\.xlsx$", full.names = TRUE)
rep_rows <- list()

for (xf in xlsx_files) {
  if (file.info(xf)$size == 0) next
  sheets <- tryCatch(readxl::excel_sheets(xf), error = function(e) character(0))
  for (sh in sheets) {
    df <- tryCatch(as.data.frame(readxl::read_excel(xf, sheet = sh)), error = function(e) NULL)
    if (is.null(df) || nrow(df) == 0) next
    gene_cols <- colnames(df)[sapply(df, function(col) any(as.character(col) %in% GENES5, na.rm = TRUE))]
    if (length(gene_cols) > 0) {
      gc <- gene_cols[1]
      sub_df <- df[as.character(df[[gc]]) %in% GENES5, , drop = FALSE]
      sub_df$source_file  <- basename(xf)
      sub_df$source_sheet <- sh
      sub_df$matched_gene <- as.character(sub_df[[gc]])
      sub_df[] <- lapply(sub_df, as.character)
      rep_rows[[paste0(basename(xf), "_", sh)]] <- sub_df
    }
  }
}

if (length(rep_rows) > 0) {
  katsoula_rep <- bind_rows(rep_rows)
  write.csv(katsoula_rep, "output/tables/T3a_Katsoula_external_replication.csv", row.names = FALSE)
}

eqtl_files <- list.files(PATHS$katsoula_eqtl_dir, pattern = "\\.genecis\\.tsv$", full.names = TRUE)
eqtl_rows <- list()
for (ef in eqtl_files) {
  df <- tryCatch(read.delim(ef, check.names = FALSE), error = function(e) NULL)
  if (!is.null(df) && nrow(df) > 0) {
    gcol <- colnames(df)[sapply(df, function(col) any(as.character(col) %in% GENES5, na.rm = TRUE))][1]
    if (!is.na(gcol)) {
      sub_e <- df[as.character(df[[gcol]]) %in% GENES5, , drop = FALSE]
      if (nrow(sub_e) > 0) {
        sub_e$tissue_file <- basename(ef)
        eqtl_rows[[basename(ef)]] <- sub_e
      }
    }
  }
}
if (length(eqtl_rows) > 0) {
  write.csv(bind_rows(eqtl_rows), "output/supp/S3d_Katsoula_eQTL_genecis_5genes.csv", row.names = FALSE)
}

cat("[02] Katsoula external replication audit completed.\n")

