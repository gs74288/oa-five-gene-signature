
source("00_setup_and_config.R")

suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(pROC)
  library(GEOquery)
})

load_gpl96_map <- function() {
  if (!is.null(PATHS$gpl96_annot) && file.exists(PATHS$gpl96_annot) && file.info(PATHS$gpl96_annot)$size > 0) {
    lines <- readLines(PATHS$gpl96_annot, warn = FALSE)
    tbl_start <- which(grepl("^!platform_table_begin", lines))
    tbl_end   <- which(grepl("^!platform_table_end", lines))
    if (length(tbl_start) > 0 && length(tbl_end) > 0) {
      df <- read.delim(text = lines[(tbl_start[1] + 1):(tbl_end[1] - 1)], check.names = FALSE)
      sym_col <- intersect(c("Gene symbol", "Gene Symbol", "SYMBOL"), colnames(df))[1]
      mp <- trimws(sapply(strsplit(as.character(df[[sym_col]]), "///|//|;"), `[`, 1))
      names(mp) <- as.character(df$ID)
      return(mp)
    }
  }
  return(NULL)
}
gpl96_map <- load_gpl96_map()

get_all_pdata_text <- function(pd) {
  cols <- grep("title|source_name|characteristics|description", colnames(pd), ignore.case = TRUE, value = TRUE)
  if (length(cols) == 0) cols <- colnames(pd)
  tolower(apply(pd[, cols, drop = FALSE], 1, paste, collapse = " | "))
}

load_geo_any <- function(gse_id = NULL, local_sm = NULL) {
  if (!is.null(local_sm) && file.exists(local_sm)) {
    gset <- tryCatch(
      GEOquery::getGEO(filename = local_sm, getGPL = FALSE, returnType = "ExpressionSet"),
      error = function(e) GEOquery::getGEO(filename = local_sm, getGPL = FALSE)
    )
  } else {
    gset <- tryCatch(
      GEOquery::getGEO(gse_id, GSEMatrix = TRUE, AnnotGPL = TRUE, destdir = "data_cache", returnType = "ExpressionSet"),
      error = function(e) GEOquery::getGEO(gse_id, GSEMatrix = TRUE, AnnotGPL = TRUE, destdir = "data_cache")
    )
    if (is.list(gset)) gset <- gset[[1]]
  }

  if (inherits(gset, "SummarizedExperiment")) {
    expr  <- as.matrix(SummarizedExperiment::assay(gset))
    pdata <- as.data.frame(SummarizedExperiment::colData(gset))
    fdata <- as.data.frame(SummarizedExperiment::rowData(gset))
  } else {
    expr  <- Biobase::exprs(gset)
    pdata <- Biobase::pData(gset)
    fdata <- Biobase::fData(gset)
  }

  # 自动识别任意平台 fdata 中包含目标基因符号的列
  syms <- NULL
  if (ncol(fdata) > 0) {
    cand_cols <- grep("symbol|gene|ilmn|orf", colnames(fdata), ignore.case = TRUE, value = TRUE)
    cand_cols <- c(cand_cols, setdiff(colnames(fdata), cand_cols))
    for (cc in cand_cols) {
      vals <- trimws(sapply(strsplit(as.character(fdata[[cc]]), "///|//|;"), `[`, 1))
      if (sum(GENES5 %in% vals) >= 3) {
        syms <- vals
        break
      }
    }
  }
  if (is.null(syms) && !is.null(gpl96_map)) {
    syms <- unname(gpl96_map[rownames(expr)])
  }

  qx <- quantile(expr, c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE)
  is_log <- !(qx[5] > 100 || (qx[6] - qx[1] > 50 && qx[2] > 0))
  expr_lin <- if (is_log) 2^expr else pmax(expr, 1e-6)

  keep <- !is.na(syms) & syms != "" & syms != "---"
  expr_lin <- expr_lin[keep, , drop = FALSE]
  syms     <- syms[keep]

  df_agg <- rowsum(expr_lin, group = syms, reorder = FALSE) / as.vector(table(syms)[unique(syms)])
  list(expr = log2(pmax(df_agg, 1e-6)), pdata = pdata)
}

analyze_two_group_bulk <- function(expr_log2, group_vec, cohort_name, case_label = "OA", ctrl_label = "Control") {
  keep <- group_vec %in% c(case_label, ctrl_label)
  expr_sub <- expr_log2[, keep, drop = FALSE]
  grp      <- factor(group_vec[keep], levels = c(ctrl_label, case_label))
  cat(sprintf("[03] %s: Control = %d, OA = %d\n", cohort_name, sum(grp == ctrl_label), sum(grp == case_label)))

  res_genes <- bind_rows(lapply(GENES5, function(g) {
    if (!g %in% rownames(expr_sub)) {
      return(data.frame(cohort = cohort_name, gene = g, n_ctrl = sum(grp == ctrl_label),
                        n_case = sum(grp == case_label), log2FC = NA, ci_lo = NA, ci_hi = NA,
                        direction = NA, p_welch = NA))
    }
    x_case <- as.numeric(expr_sub[g, grp == case_label])
    x_ctrl <- as.numeric(expr_sub[g, grp == ctrl_label])
    tt <- t.test(x_case, x_ctrl, var.equal = FALSE)
    fc <- mean(x_case, na.rm = TRUE) - mean(x_ctrl, na.rm = TRUE)
    data.frame(cohort = cohort_name, gene = g, n_ctrl = length(na.omit(x_ctrl)),
               n_case = length(na.omit(x_case)), log2FC = fc, ci_lo = tt$conf.int[1],
               ci_hi = tt$conf.int[2], direction = ifelse(fc < 0, "Down_in_OA", "Up_in_OA"),
               p_welch = tt$p.value)
  }))
  res_genes$q_bh <- p.adjust(res_genes$p_welch, method = "BH")

  present <- intersect(GENES5, rownames(expr_sub))
  comp_score <- colMeans(t(scale(t(expr_sub[present, , drop = FALSE]))), na.rm = TRUE)
  tt_sc <- t.test(comp_score[grp == case_label], comp_score[grp == ctrl_label], var.equal = FALSE)
  roc_obj <- pROC::roc(response = grp, predictor = -comp_score, levels = c(ctrl_label, case_label), direction = "<", quiet = TRUE)
  auc_ci  <- as.numeric(pROC::ci.auc(roc_obj, method = "bootstrap", boot.n = 1000, quiet = TRUE))

  score_row <- data.frame(
    cohort = cohort_name, n_ctrl = sum(grp == ctrl_label), n_case = sum(grp == case_label),
    score_diff = mean(comp_score[grp == case_label]) - mean(comp_score[grp == ctrl_label]),
    ci_lo = tt_sc$conf.int[1], ci_hi = tt_sc$conf.int[2], p_welch = tt_sc$p.value,
    auc = auc_ci[2], auc_ci_lo = auc_ci[1], auc_ci_hi = auc_ci[3]
  )
  list(genes = res_genes, score = score_row)
}

all_bulk_genes  <- list()
all_bulk_scores <- list()

# 1. GSE55235 (匹配 osteoarthrit 覆盖 osteoarthritis 与 osteoarthritic)
try({
  g552 <- load_geo_any(local_sm = PATHS$gse55235_sm)
  txt  <- get_all_pdata_text(g552$pdata)
  grp  <- ifelse(grepl("healthy|normal|control", txt) & !grepl("osteoarthrit|rheumatoid", txt), "Control",
                 ifelse(grepl("osteoarthrit|\\boa\\b", txt) & !grepl("rheumatoid|\\bra\\b", txt), "OA", NA))
  out  <- analyze_two_group_bulk(g552$expr, grp, "GSE55235_Synovium")
  all_bulk_genes[["GSE55235"]]  <- out$genes
  all_bulk_scores[["GSE55235"]] <- out$score
}, silent = FALSE)

# 2. GSE55457
try({
  g554 <- load_geo_any(local_sm = PATHS$gse55457_sm)
  txt  <- get_all_pdata_text(g554$pdata)
  grp  <- ifelse(grepl("healthy|normal|control", txt) & !grepl("osteoarthrit|rheumatoid", txt), "Control",
                 ifelse(grepl("osteoarthrit|\\boa\\b", txt) & !grepl("rheumatoid|\\bra\\b", txt), "OA", NA))
  out  <- analyze_two_group_bulk(g554$expr, grp, "GSE55457_Synovium")
  all_bulk_genes[["GSE55457"]]  <- out$genes
  all_bulk_scores[["GSE55457"]] <- out$score
}, silent = FALSE)

# 3. GSE169077
try({
  g169 <- load_geo_any(gse_id = "GSE169077")
  txt  <- get_all_pdata_text(g169$pdata)
  grp  <- ifelse(grepl("normal|control", txt) & !grepl("osteoarthrit", txt), "Control",
                 ifelse(grepl("osteoarthrit|\\boa\\b", txt), "OA", NA))
  out  <- analyze_two_group_bulk(g169$expr, grp, "GSE169077_Cartilage_Pools")
  all_bulk_genes[["GSE169077"]]  <- out$genes
  all_bulk_scores[["GSE169077"]] <- out$score
}, silent = FALSE)

# 4. GSE117999
try({
  g117 <- load_geo_any(gse_id = "GSE117999")
  txt  <- get_all_pdata_text(g117$pdata)
  grp  <- ifelse(grepl("non-oa|control|normal|menisc|apm", txt), "Control",
                 ifelse(grepl("oa|osteoarthrit|tka", txt), "OA", NA))
  out  <- analyze_two_group_bulk(g117$expr, grp, "GSE117999_Cartilage_APM_vs_TKA")
  all_bulk_genes[["GSE117999"]]  <- out$genes
  all_bulk_scores[["GSE117999"]] <- out$score
}, silent = FALSE)

# 5. GSE57218 (RAAK 混合膝/髋队列 -> 补充表 S4)
try({
  g572 <- load_geo_any(gse_id = "GSE57218")
  pd   <- g572$pdata
  txt  <- get_all_pdata_text(pd)
  status <- ifelse(grepl("preserved|non-oa|healthy|normal", txt), "Preserved",
                   ifelse(grepl("lesion|affected|\\boa\\b", txt), "OA_affected", NA))
  donor_id <- gsub("[^0-9A-Za-z]", "", gsub("preserved|lesioned|lesion|affected|non-oa|healthy|normal|oa|cartilage|hip|knee|sample", "", tolower(pd$title)))
  df_572 <- data.frame(sample = colnames(g572$expr), donor = donor_id, status = status) %>% filter(!is.na(status))
  paired_d <- df_572 %>% count(donor, status) %>% pivot_wider(names_from = status, values_from = n)
  if (all(c("Preserved", "OA_affected") %in% colnames(paired_d))) {
    paired_d <- paired_d %>% filter(!is.na(Preserved) & !is.na(OA_affected)) %>% pull(donor)
    if (length(paired_d) >= 10) {
      res_572 <- bind_rows(lapply(GENES5, function(g) {
        e_p <- sapply(paired_d, function(dn) mean(g572$expr[g, df_572$sample[df_572$donor == dn & df_572$status == "Preserved"]]))
        e_o <- sapply(paired_d, function(dn) mean(g572$expr[g, df_572$sample[df_572$donor == dn & df_572$status == "OA_affected"]]))
        paired_summary(e_o, e_p, label = g)
      }))
      res_572$q_bh <- p.adjust(res_572$p_ttest, method = "BH")
      res_572$status_label <- ifelse(res_572$q_bh < 0.05, "BH_significant",
                                     ifelse(res_572$p_ttest < 0.05, "Nominal_only_not_BH_sig", "Null"))
      write.csv(res_572, "output/supp/S4_GSE57218_RAAK_mixed_joint.csv", row.names = FALSE)
    }
  }
}, silent = FALSE)

# 6. GSE152805 (本地 6 套 10x 矩阵)
try({
  cat("[03] Reading GSE152805 10x matrices (n = 3 paired donors)...\n")
  pb_152 <- list()
  mod_152 <- list()
  for (dn in c("113", "116", "118")) {
    mats <- list()
    for (rg in c("oLT", "MT")) {
      sub_dir <- file.path(PATHS$gse152805_dir, paste0("d_OA_", rg, "_", dn))
      m <- Matrix::readMM(file.path(sub_dir, "matrix.mtx.gz"))
      ft <- read.delim(file.path(sub_dir, "features.tsv.gz"), header = FALSE)
      bc <- read.delim(file.path(sub_dir, "barcodes.tsv.gz"), header = FALSE)
      syms <- as.character(ft[[2]])
      keep_g <- !duplicated(syms)
      m <- m[keep_g, , drop = FALSE]
      rownames(m) <- syms[keep_g]
      colnames(m) <- paste0(rg, "_", bc[[1]])
      keep_c <- Matrix::colSums(m > 0) >= 500
      mats[[rg]] <- m[, keep_c, drop = FALSE]
      s <- Matrix::rowSums(mats[[rg]][GENES5, , drop = FALSE])
      tot <- sum(Matrix::colSums(mats[[rg]]))
      pb_152[[paste0(dn, "_", rg)]] <- data.frame(donor = dn, region = rg, t(log2(s / tot * 1e6 + 1)))
    }
    m_comb <- cbind(mats[["oLT"]], mats[["MT"]])
    norm_c <- log1p(t(t(m_comb) / Matrix::colSums(m_comb)) * 1e4)
    e5 <- as.matrix(norm_c[GENES5, , drop = FALSE])
    z5 <- t(apply(e5, 1, function(v) if (sd(v) == 0) rep(0, length(v)) else (v - mean(v)) / sd(v)))
    sc <- colMeans(z5)
    mod_152[[dn]] <- data.frame(
      donor = dn,
      oLT_module = mean(sc[grepl("^oLT_", names(sc))]),
      MT_module  = mean(sc[grepl("^MT_",  names(sc))])
    )
  }
  pb_152_df  <- bind_rows(pb_152)
  mod_152_df <- bind_rows(mod_152)
  res_152 <- bind_rows(
    lapply(GENES5, function(g) {
      w <- pb_152_df %>% select(donor, region, val = all_of(g)) %>% pivot_wider(names_from = region, values_from = val)
      paired_summary(w$MT, w$oLT, label = g)
    }),
    paired_summary(mod_152_df$MT_module, mod_152_df$oLT_module, label = "Module_WithinDonorZ")
  )
  write.csv(res_152, "output/tables/T3c_GSE152805_same_knee_n3.csv", row.names = FALSE)
}, silent = FALSE)

if (length(all_bulk_genes) > 0) {
  write.csv(bind_rows(all_bulk_genes),  "output/tables/T3b_Bulk_and_Synovium_genes_with_FC.csv", row.names = FALSE)
  write.csv(bind_rows(all_bulk_scores), "output/tables/T3b_Bulk_and_Synovium_scores_AUC.csv", row.names = FALSE)
}

cat("[03] Bulk & synovial cohorts completed.\n")

