# ==============================================================================
# 审稿全量重跑与图表重绘脚本: R12 - R19 (最终加固版)
# 适用于: OA_Revision_Analysis 项目根目录
# 运行方式: 在 RStudio 控制台执行 source(file.choose(), encoding = "UTF-8")
# 输出目录: output/audit_R12_R19/
# ==============================================================================

out_dir <- "output/audit_R12_R19"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(out_dir, "ALL_R12_R19_MERGED.txt")
cat("", file = log_file)

wlog <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n")
  cat(txt, "\n", file = log_file, append = TRUE)
}

wdf <- function(df, title_str, csv_name = NULL, max_rows = 60) {
  wlog("\n----------------------------------------------------------------------")
  wlog(title_str)
  wlog("----------------------------------------------------------------------")
  if (!is.null(csv_name)) {
    write.csv(df, file.path(out_dir, csv_name), row.names = FALSE)
  }
  df_show <- if (nrow(df) > max_rows) df[seq_len(max_rows), , drop = FALSE] else df
  out_lines <- capture.output(print(as.data.frame(df_show), digits = 5, row.names = FALSE))
  txt_block <- paste(out_lines, collapse = "\n")
  cat(txt_block, "\n")
  cat(txt_block, "\n", file = log_file, append = TRUE)
  if (nrow(df) > max_rows) {
    wlog(sprintf("... [已截断显示前 %d 行，完整 %d 行已保存至 %s]", max_rows, nrow(df), csv_name))
  }
}

find_data_file <- function(pattern) {
  search_dirs <- unique(c("data", "data_cache", "."))
  search_dirs <- search_dirs[dir.exists(search_dirs)]
  hits <- list.files(search_dirs, pattern = pattern, full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
  if (length(hits) == 0) return(NULL)
  hits[1]
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(Matrix)
  library(MASS)
  library(limma)
  library(ggplot2)
})

has_edgeR        <- requireNamespace("edgeR", quietly = TRUE)
has_DESeq2       <- requireNamespace("DESeq2", quietly = TRUE)
has_clubSandwich <- requireNamespace("clubSandwich", quietly = TRUE)
has_pROC         <- requireNamespace("pROC", quietly = TRUE)
has_msigdbr      <- requireNamespace("msigdbr", quietly = TRUE)

wlog("======================================================================")
wlog("R12 - R19 审稿重跑与图表重绘报告")
wlog("工作目录: ", getwd())
wlog("运行时间: ", as.character(Sys.time()))
wlog(sprintf("依赖包检测: edgeR=%s | DESeq2=%s | clubSandwich=%s | pROC=%s | msigdbr=%s",
             has_edgeR, has_DESeq2, has_clubSandwich, has_pROC, has_msigdbr))
wlog("======================================================================\n")

genes5 <- c("ADM", "DUSP1", "IFRD1", "ETS2", "TOB1")

# ------------------------------------------------------------------------------
# 公共数据加载: GSE104782 (1,579 质控细胞, k = 7 经典注释)
# ------------------------------------------------------------------------------
f_104782 <- find_data_file("GSE104782_allcells_UMI_count\\.txt\\.gz$")
if (is.null(f_104782)) {
  stop("未找到 GSE104782_allcells_UMI_count.txt.gz，请先使用 setwd() 切换到包含 data/ 的项目根目录！")
}

raw_df <- read.table(gzfile(f_104782), header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
counts_raw <- as.matrix(raw_df)
n_genes_all <- colSums(counts_raw > 0)
keep_500 <- n_genes_all >= 500
counts <- counts_raw[, keep_500, drop = FALSE]
lib_size <- colSums(counts)
norm_mat <- log1p(sweep(counts, 2, lib_size, "/") * 1e4)

meta <- tibble(
  cell_id  = colnames(counts),
  donor    = sub("_.*", "", colnames(counts)),
  stage    = sub(".*(S[0-4]).*", "\\1", colnames(counts)),
  n_genes  = colSums(counts > 0),
  lib_size = lib_size
) %>%
  mutate(
    region = case_when(
      stage %in% c("S0", "S1") ~ "Early",
      stage %in% c("S3", "S4") ~ "Late",
      TRUE ~ "S2"
    )
  )

# 复现正文 2.1 节标准 7 群聚类 (top 2,000 HVGs, 20 PCs, k = 7, set.seed(2026))
gene_vars <- apply(norm_mat, 1, var)
hvg2000 <- names(sort(gene_vars, decreasing = TRUE))[1:2000]
pca_res <- prcomp(t(norm_mat[hvg2000, ]), center = TRUE, scale. = TRUE)
pcs20 <- pca_res$x[, 1:20]

set.seed(2026)
km7 <- kmeans(pcs20, centers = 7, nstart = 50, iter.max = 100)

markers_7 <- list(
  HomC   = c("JUN", "FOS", "HES1", "HSPA1A", "DDIT3"),
  EC     = c("COL2A1", "ACAN", "CYTL1", "FRZB", "SOX9"),
  RegC   = c("CHI3L1", "CHI3L2", "CRTAC1"),
  ProC   = c("BMP2", "TF", "P3H2"),
  preHTC = c("TGFBI", "COL10A1", "IBSP"),
  HTC    = c("COL10A1", "RUNX2", "MMP13", "SPP1"),
  FC     = c("COL1A1", "COL1A2", "PRG4", "VCAN")
)

assign_cluster_names <- function(cl_vec, expr_norm, mk_list) {
  cl_ids <- sort(unique(cl_vec))
  st_names <- names(mk_list)
  sc_mat <- sapply(cl_ids, function(cid) {
    cells_c <- which(cl_vec == cid)
    sapply(st_names, function(st) {
      gs <- intersect(mk_list[[st]], rownames(expr_norm))
      mean(expr_norm[gs, cells_c, drop = FALSE])
    })
  })
  rownames(sc_mat) <- st_names
  colnames(sc_mat) <- as.character(cl_ids)
  assigned <- character(length(cl_ids))
  names(assigned) <- as.character(cl_ids)
  if (length(cl_ids) == length(st_names)) {
    sc_copy <- sc_mat
    for (step in seq_along(cl_ids)) {
      idx <- which(sc_copy == max(sc_copy), arr.ind = TRUE)[1, ]
      assigned[idx[2]] <- rownames(sc_copy)[idx[1]]
      sc_copy[idx[1], ] <- -Inf
      sc_copy[, idx[2]] <- -Inf
    }
  } else {
    for (j in seq_along(cl_ids)) {
      assigned[j] <- rownames(sc_mat)[which.max(sc_mat[, j])]
    }
  }
  unname(assigned[as.character(cl_vec)])
}

meta$cluster_k7 <- assign_cluster_names(km7$cluster, norm_mat, markers_7)

# 计算 Primary_WithinDonor_Z
score_within_donor <- numeric(nrow(meta))
for (dn in unique(meta$donor)) {
  idx <- which(meta$donor == dn)
  z_sub <- scale(t(norm_mat[genes5, idx, drop = FALSE]))
  score_within_donor[idx] <- rowMeans(z_sub, na.rm = TRUE)
}
meta$score_within_donor <- score_within_donor

# ==============================================================================
# R13: 聚类/注释敏感性 (k = 5, 6, 7, 8 + 多种 Marker 方案) 对 Kitagawa 分解 的区间影响
# ==============================================================================
tryCatch({
  wlog("\n==================== [R13] 聚类与注释敏感性 (Kitagawa 分解 区间) ====================")
  run_kitagawa_scheme <- function(cl_labels, scheme_name, B_boot = 5000) {
    df_k <- meta %>%
      filter(region %in% c("Early", "Late")) %>%
      mutate(cl = as.character(cl_labels[match(cell_id, meta$cell_id)]))
    all_cl <- sort(unique(df_k$cl))
    donors <- sort(unique(df_k$donor))

    dr_means <- df_k %>%
      group_by(donor, region, cl) %>%
      summarise(sub_mean = mean(score_within_donor), .groups = "drop")
    reg_cluster_mean <- dr_means %>%
      group_by(region, cl) %>%
      summarise(reg_mean_Y = mean(sub_mean), .groups = "drop")
    rm_lookup <- setNames(reg_cluster_mean$reg_mean_Y,
                          paste(reg_cluster_mean$region, reg_cluster_mean$cl))

    d_comp <- numeric(length(donors))
    d_with <- numeric(length(donors))
    d_tot  <- numeric(length(donors))

    for (i in seq_along(donors)) {
      sub <- df_k %>% filter(donor == donors[i])
      nE <- sum(sub$region == "Early"); nL <- sum(sub$region == "Late")
      pE <- sapply(all_cl, function(k) sum(sub$region == "Early" & sub$cl == k) / nE)
      pL <- sapply(all_cl, function(k) sum(sub$region == "Late"  & sub$cl == k) / nL)
      YE <- sapply(all_cl, function(k) { v <- sub$score_within_donor[sub$region == "Early" & sub$cl == k]; if (length(v) == 0) rm_lookup[paste("Early", k)] else mean(v) })
      YL <- sapply(all_cl, function(k) { v <- sub$score_within_donor[sub$region == "Late"  & sub$cl == k]; if (length(v) == 0) rm_lookup[paste("Late", k)] else mean(v) })
      d_comp[i] <- sum(0.5 * (YE + YL) * (pL - pE))
      d_with[i] <- sum(0.5 * (pE + pL) * (YL - YE))
      d_tot[i]  <- d_comp[i] + d_with[i]
    }

    pct_c <- 100 * mean(d_comp) / mean(d_tot)
    pct_w <- 100 * mean(d_with) / mean(d_tot)

    set.seed(20261214)
    b_idx <- replicate(B_boot, sample(seq_along(donors), replace = TRUE))
    b_pc <- apply(b_idx, 2, function(ii) 100 * mean(d_comp[ii]) / mean(d_tot[ii]))
    b_pw <- apply(b_idx, 2, function(ii) 100 * mean(d_with[ii]) / mean(d_tot[ii]))

    tibble(
      Scheme = scheme_name,
      N_Clusters = length(all_cl),
      Delta_Total = mean(d_tot),
      Delta_Comp  = mean(d_comp),
      Delta_Within = mean(d_with),
      Pct_Comp = pct_c,
      Pct_Comp_CI_lo = quantile(b_pc, 0.025),
      Pct_Comp_CI_hi = quantile(b_pc, 0.975),
      Pct_Within = pct_w,
      Pct_Within_CI_lo = quantile(b_pw, 0.025),
      Pct_Within_CI_hi = quantile(b_pw, 0.975)
    )
  }

  r13_list <- list()
  for (kv in c(5, 6, 7, 8)) {
    set.seed(2026)
    km_v <- kmeans(pcs20, centers = kv, nstart = 50, iter.max = 100)
    cl_raw <- paste0("C", km_v$cluster)
    r13_list[[paste0("kmeans_k", kv)]] <- run_kitagawa_scheme(cl_raw, sprintf("Unsupervised_kmeans_k=%d", kv))
  }

    cl_coarse4 <- case_when(
    meta$cluster_k7 == "HomC" ~ "Homeostatic",
    meta$cluster_k7 %in% c("EC", "ProC") ~ "Anabolic_EC_ProC",
    meta$cluster_k7 == "RegC" ~ "Regulatory_RegC",
    TRUE ~ "Terminal_preHTC_HTC_FC"
  )
  r13_list[["Coarse_4_Lineages"]] <- run_kitagawa_scheme(cl_coarse4, "Coarse_4_Lineages_Merged")

  r13_df <- bind_rows(r13_list)
  wdf(r13_df, "R13: 聚类粒度 (k=5..8) 与替代 Marker 方案对 Kitagawa 分解 分解的敏感性",
      "R13_Kitagawa_clustering_sensitivity.csv")
  wlog(sprintf(">>> R13 区间总结: Pct_Comp 范围 = [%.1f%%, %.1f%%] | Pct_Within 范围 = [%.1f%%, %.1f%%]",
               min(r13_df$Pct_Comp), max(r13_df$Pct_Comp), min(r13_df$Pct_Within), max(r13_df$Pct_Within)))
}, error = function(e) wlog("[R13 异常]: ", conditionMessage(e)))

# ==============================================================================
