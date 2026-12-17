
# ==============================================================================
# 05_genetics_slim_no_pooling.R
# ==============================================================================
source("00_setup_and_config.R")

suppressPackageStartupMessages({
  library(dplyr)
})

cat("[05] Running genetics slim & pleiotropy audit (no cross-tissue/trait pooling)...\n")

if (file.exists(PATHS$coloc_abf)) {
  coloc_abf <- read.csv(PATHS$coloc_abf, check.names = FALSE)
  write.csv(coloc_abf, "output/tables/T5a_Coloc_ABF_audit.csv", row.names = FALSE)
}

if (file.exists(PATHS$coloc_gtex)) {
  coloc_gtex <- read.csv(PATHS$coloc_gtex, check.names = FALSE)
  write.csv(coloc_gtex, "output/tables/T5b_Coloc_GTEx_pleiotropy_audit.csv", row.names = FALSE)
}

magma_rows <- list()
if (file.exists(PATHS$magma_oa)) {
  m_oa <- read.table(PATHS$magma_oa, header = TRUE, check.names = FALSE)
  sym_col <- intersect(c("SYMBOL", "GENE", "NAME"), colnames(m_oa))
  if (length(sym_col) > 0) {
    sub_m <- m_oa[as.character(m_oa[[sym_col[1]]]) %in% c(GENES5, "AMPD3", "SBF2"), , drop = FALSE]
    if (nrow(sub_m) > 0) {
      sub_m$trait <- "GO2_OA"
      magma_rows[["OA"]] <- sub_m
    }
  }
}
if (length(magma_rows) > 0) {
  write.csv(bind_rows(magma_rows), "output/tables/T5c_MAGMA_gene_audit.csv", row.names = FALSE)
}

if (file.exists(PATHS$pqtl_adm)) {
  pq <- tryCatch(read.delim(PATHS$pqtl_adm, nrows = 20, check.names = FALSE), error = function(e) NULL)
  if (!is.null(pq)) write.csv(pq, "output/supp/S6_ADM_pQTL_preview.csv", row.names = FALSE)
}

cat("[05] Genetics slim & pleiotropy audit completed.\n")

