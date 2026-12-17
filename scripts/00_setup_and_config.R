
# ==============================================================================
# 00_setup_and_config.R
# ==============================================================================
rm(list = ls())
options(stringsAsFactors = FALSE, scipen = 999)
set.seed(20261214)

dirs <- c("output", "output/tables", "output/figures", "output/supp", "data_cache")
for (d in dirs) if (!dir.exists(d)) dir.create(d, recursive = TRUE)

GENES5 <- c("ADM", "DUSP1", "IFRD1", "ETS2", "TOB1")

PATHS <- list(
  gse104782_counts  = "data/GSE104782_allcells_UMI_count.txt.gz",
  gse114007_normal  = "data/GSE114007_normal_normalized.counts.txt.gz",
  gse114007_oa      = "data/GSE114007_OA_normalized.counts.txt.gz",
  gse114007_sm1     = "data/GSE114007-GPL11154_series_matrix.txt.gz",
  gse114007_sm2     = "data/GSE114007-GPL18573_series_matrix.txt.gz",
  gse152805_dir     = "data/gse152805",
  gse55235_sm       = "data/GSE55235_series_matrix.txt.gz",
  gse55457_sm       = "data/GSE55457_series_matrix.txt.gz",
  gpl96_annot       = "data/GPL96.annot.gz",
  katsoula_dir      = "data/katsoula",
  katsoula_eqtl_dir = "data/eqtl_katsoula",
  coloc_abf         = "data/coloc_results/coloc_abf_all.csv",
  coloc_gtex        = "data/coloc_results/coloc_gtex.csv",
  magma_oa          = "data/magma/OA_gene.genes.out.txt",
  magma_tkr         = "data/magma/TKR_magma.pval",
  ldsc_dir          = "data/ldsc",
  pqtl_adm          = "data/pqtl/ADM_pQTL.tsv"
)

fmt_num <- function(x, digits = 2) {
  ifelse(is.na(x), "NA", sprintf(paste0("%.", digits, "f"), x))
}

fmt_p <- function(p) {
  ifelse(is.na(p), "NA",
         ifelse(p < 0.001, formatC(p, format = "e", digits = 1),
                sprintf("%.3f", p)))
}

score_rank_ucell_exact <- function(expr_mat, genes, maxRank = 1500) {
  present <- intersect(genes, rownames(expr_mat))
  if (length(present) == 0) stop("No target genes found in expression matrix.")
  n_genes <- nrow(expr_mat)
  n_cells <- ncol(expr_mat)
  maxRank <- min(maxRank, n_genes)
  n_sig   <- length(present)
  sig_idx <- match(present, rownames(expr_mat))

  scores <- numeric(n_cells)
  names(scores) <- colnames(expr_mat)

  for (j in seq_len(n_cells)) {
    v <- as.numeric(expr_mat[, j])
    r <- rank(-v, ties.method = "average")
    r_sig <- pmin(r[sig_idx], maxRank + 1)
    u_val <- sum(r_sig) - n_sig * (n_sig + 1) / 2
    max_u <- n_sig * maxRank - n_sig * (n_sig - 1) / 2
    scores[j] <- 1 - u_val / max_u
  }
  return(scores)
}

paired_summary <- function(late, early, label = "") {
  ok <- !is.na(late) & !is.na(early)
  x <- late[ok]; y <- early[ok]
  d <- x - y
  n <- length(d)
  if (n < 3) {
    return(data.frame(
      item = label, n_pairs = n, mean_diff = NA, sd_diff = NA,
      ci_lo = NA, ci_hi = NA, ci_width = NA,
      cohen_dz = NA, hedges_gz = NA, p_ttest = NA, p_wilcox = NA,
      n_neg = sum(d < 0)
    ))
  }
  tt <- t.test(x, y, paired = TRUE)
  wt <- suppressWarnings(wilcox.test(x, y, paired = TRUE, exact = FALSE))
  dz <- mean(d) / sd(d)
  J  <- 1 - 3 / (4 * (n - 1) - 1)
  gz <- dz * J
  data.frame(
    item      = label,
    n_pairs   = n,
    mean_diff = mean(d),
    sd_diff   = sd(d),
    ci_lo     = tt$conf.int[1],
    ci_hi     = tt$conf.int[2],
    ci_width  = diff(tt$conf.int),
    cohen_dz  = dz,
    hedges_gz = gz,
    p_ttest   = tt$p.value,
    p_wilcox  = wt$p.value,
    n_neg     = sum(d < 0)
  )
}

cat("[00] Setup completed.\n")

