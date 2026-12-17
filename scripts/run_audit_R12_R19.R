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
# R16: Donor-Level Pseudobulk NB GLM (edgeR QL-NB, MASS::glm.nb, DESeq2)
# ==============================================================================
tryCatch({
  wlog("\n==================== [R16] Donor-Level Pseudobulk NB GLM (5 基因) ====================")
  donors <- sort(unique(meta$donor))
  pb_cols <- list()
  pb_meta <- list()
  for (dn in donors) {
    for (rg in c("Early", "Late")) {
      idx <- which(meta$donor == dn & meta$region == rg)
      lbl <- paste0(dn, "_", rg)
      pb_cols[[lbl]] <- rowSums(counts[, idx, drop = FALSE])
      pb_meta[[lbl]] <- tibble(sample = lbl, donor = dn, region = rg,
                               is_late = as.integer(rg == "Late"),
                               n_cells = length(idx),
                               lib_size = sum(counts[, idx, drop = FALSE]))
    }
  }
  pb_mat <- do.call(cbind, pb_cols)
  pb_info <- bind_rows(pb_meta)
  pb_info$donor <- factor(pb_info$donor)
  pb_info$region <- factor(pb_info$region, levels = c("Early", "Late"))

  # 1. edgeR Quasi-Likelihood NB GLM (~ donor + region)
  edger_res <- NULL
  if (has_edgeR) {
    dge <- edgeR::DGEList(counts = pb_mat, group = pb_info$region)
    keep_g <- edgeR::filterByExpr(dge, design = model.matrix(~ donor + region, data = pb_info))
    keep_g[genes5] <- TRUE
    dge <- dge[keep_g, , keep.lib.sizes = FALSE]
    dge <- edgeR::calcNormFactors(dge, method = "TMM")
    des <- model.matrix(~ donor + region, data = pb_info)
    dge <- edgeR::estimateDisp(dge, des, robust = TRUE)
    qlfit <- edgeR::glmQLFit(dge, des, robust = TRUE)
    qlf <- edgeR::glmQLFTest(qlfit, coef = "regionLate")
    tt_all <- edgeR::topTags(qlf, n = Inf, sort.by = "none")$table

    edger_res <- tibble(
      Gene = genes5,
      edgeR_log2FC = tt_all[genes5, "logFC"],
      edgeR_logCPM = tt_all[genes5, "logCPM"],
      edgeR_F      = tt_all[genes5, "F"],
      edgeR_P      = tt_all[genes5, "PValue"],
      edgeR_q_BH_5 = p.adjust(tt_all[genes5, "PValue"], method = "BH"),
      edgeR_FDR_GW = tt_all[genes5, "FDR"],
      edgeR_Tagwise_Disp = dge$tagwise.dispersion[match(genes5, rownames(dge))],
      edgeR_Common_Disp  = dge$common.dispersion
    )
  }

  # 2. MASS::glm.nb (~ donor + region + offset(log(lib_size)))
  nb_glm_res <- lapply(genes5, function(g) {
    df_g <- pb_info %>% mutate(y = as.numeric(pb_mat[g, ]))
    fit <- suppressWarnings(MASS::glm.nb(y ~ donor + region + offset(log(lib_size)), data = df_g))
    sm <- summary(fit)$coefficients
    est <- sm["regionLate", "Estimate"]
    se  <- sm["regionLate", "Std. Error"]
    pval <- sm["regionLate", "Pr(>|z|)"]
    ci_raw <- suppressMessages(tryCatch(confint(fit)["regionLate", ], error = function(e) est + c(-1.96, 1.96) * se))
    tibble(
      Gene = g,
      NB_GLM_log2FC = est / log(2),
      NB_GLM_CI_lo  = ci_raw[1] / log(2),
      NB_GLM_CI_hi  = ci_raw[2] / log(2),
      NB_GLM_P      = pval,
      NB_Theta      = fit$theta,
      NB_Dispersion_Alpha = 1 / fit$theta
    )
  }) %>% bind_rows() %>%
    mutate(NB_GLM_q_BH_5 = p.adjust(NB_GLM_P, method = "BH"))

  # 3. DESeq2 (~ donor + region) 若已安装
  deseq_res <- NULL
  if (has_DESeq2) {
    dds <- suppressMessages(DESeq2::DESeqDataSetFromMatrix(
      countData = round(pb_mat), colData = as.data.frame(pb_info), design = ~ donor + region
    ))
    dds <- suppressMessages(DESeq2::DESeq(dds, quiet = TRUE))
    res_d <- as.data.frame(DESeq2::results(dds, name = "region_Late_vs_Early"))
    deseq_res <- tibble(
      Gene = genes5,
      DESeq2_log2FC = res_d[genes5, "log2FoldChange"],
      DESeq2_lfcSE  = res_d[genes5, "lfcSE"],
      DESeq2_P      = res_d[genes5, "pvalue"],
      DESeq2_q_BH_5 = p.adjust(res_d[genes5, "pvalue"], method = "BH")
    )
  }

  r16_merged <- nb_glm_res
  if (!is.null(edger_res)) r16_merged <- left_join(r16_merged, edger_res, by = "Gene")
  if (!is.null(deseq_res)) r16_merged <- left_join(r16_merged, deseq_res, by = "Gene")
  wdf(r16_merged, "R16: Donor-Level Pseudobulk NB GLM (MASS::glm.nb / edgeR QL / DESeq2)", "R16_GSE104782_pseudobulk_NB_GLM.csv")
}, error = function(e) wlog("[R16 异常]: ", conditionMessage(e)))

# ==============================================================================
# R12: 亚群计数模型改 Quasi-Poisson / NB GLM (含 CR2 & Dispersion) + Donor×Cluster Pseudobulk
# ==============================================================================
tryCatch({
  wlog("\n==================== [R12] 亚群计数模型 (Quasi-Poisson / NB / Pseudobulk) ====================")
  target_states <- c("HomC", "EC", "RegC", "ProC", "FC")
  r12_rows <- list()

  for (st in target_states) {
    sub_m <- meta %>% filter(cluster_k7 == st, region %in% c("Early", "Late"))
    if (nrow(sub_m) < 30 || length(unique(sub_m$donor)) < 4) next
    sub_m$is_late <- as.integer(sub_m$region == "Late")
    sub_m$donor_f <- factor(sub_m$donor)

    d_tab <- table(sub_m$donor, sub_m$region)
    paired_dn <- if (all(c("Early", "Late") %in% colnames(d_tab))) {
      rownames(d_tab)[d_tab[, "Early"] >= 3 & d_tab[, "Late"] >= 3]
    } else character(0)

    pb_st_mat <- NULL
    pb_st_df  <- NULL
    if (length(paired_dn) >= 3) {
      cols_s <- list(); info_s <- list()
      for (dn in paired_dn) {
        for (rg in c("Early", "Late")) {
          idx <- which(sub_m$donor == dn & sub_m$region == rg)
          lbl <- paste0(dn, "_", rg)
          cols_s[[lbl]] <- rowSums(counts[, sub_m$cell_id[idx], drop = FALSE])
          info_s[[lbl]] <- tibble(sample = lbl, donor = dn, region = rg, lib_size = sum(counts[, sub_m$cell_id[idx], drop = FALSE]))
        }
      }
      pb_st_mat <- do.call(cbind, cols_s)
      pb_st_df <- bind_rows(info_s)
      pb_st_df$donor <- factor(pb_st_df$donor)
      pb_st_df$region <- factor(pb_st_df$region, levels = c("Early", "Late"))
    }

    for (g in genes5) {
      y_cell <- as.numeric(counts[g, sub_m$cell_id])
      df_c <- sub_m %>% mutate(y = y_cell)

      # A. Cell-level Quasi-Poisson + CR2
      fit_qp <- glm(y ~ is_late + donor_f + offset(log(lib_size)), family = quasipoisson(), data = df_c)
      disp_qp <- summary(fit_qp)$dispersion
      irr_qp <- exp(coef(fit_qp)["is_late"])
      df_satt_qp <- NA_real_; ci_qp <- c(NA_real_, NA_real_); p_qp_cr2 <- NA_real_
      if (has_clubSandwich) {
        ct_qp <- tryCatch(clubSandwich::coef_test(fit_qp, vcov = "CR2", cluster = df_c$donor_f, test = "Satterthwaite"), error = function(e) NULL)
        if (!is.null(ct_qp) && "is_late" %in% rownames(ct_qp)) {
          b_qp <- ct_qp["is_late", "beta"]
          se_qp <- ct_qp["is_late", "SE"]
          df_satt_qp <- ct_qp["is_late", "df_Satt"]
          p_qp_cr2 <- ct_qp["is_late", "p_Satt"]
          tcrit <- qt(0.975, df = max(df_satt_qp, 1))
          ci_qp <- exp(b_qp + c(-1, 1) * tcrit * se_qp)
        }
      }

      # B. Cell-level Negative Binomial GLM + CR2
      fit_nb <- tryCatch(suppressWarnings(MASS::glm.nb(y ~ is_late + donor_f + offset(log(lib_size)), data = df_c)), error = function(e) NULL)
      theta_nb <- NA_real_; disp_nb <- NA_real_; irr_nb <- NA_real_
      df_satt_nb <- NA_real_; ci_nb <- c(NA_real_, NA_real_); p_nb_cr2 <- NA_real_
      if (!is.null(fit_nb)) {
        theta_nb <- fit_nb$theta
        disp_nb <- 1 / theta_nb
        irr_nb <- exp(coef(fit_nb)["is_late"])
        if (has_clubSandwich) {
          ct_nb <- tryCatch(clubSandwich::coef_test(fit_nb, vcov = "CR2", cluster = df_c$donor_f, test = "Satterthwaite"), error = function(e) NULL)
          if (!is.null(ct_nb) && "is_late" %in% rownames(ct_nb)) {
            b_nb <- ct_nb["is_late", "beta"]
            se_nb <- ct_nb["is_late", "SE"]
            df_satt_nb <- ct_nb["is_late", "df_Satt"]
            p_nb_cr2 <- ct_nb["is_late", "p_Satt"]
            tcrit <- qt(0.975, df = max(df_satt_nb, 1))
            ci_nb <- exp(b_nb + c(-1, 1) * tcrit * se_nb)
          }
        }
      }

      # C. Donor × Cluster Pseudobulk limma-voom & edgeR QL
      pb_lfc_voom <- NA_real_; pb_p_voom <- NA_real_
      pb_lfc_edger <- NA_real_; pb_p_edger <- NA_real_; pb_disp_edger <- NA_real_
      if (!is.null(pb_st_mat)) {
        des_s <- model.matrix(~ donor + region, data = pb_st_df)
        if (has_edgeR) {
          dge_s <- edgeR::DGEList(counts = pb_st_mat, group = pb_st_df$region)
          keep_s <- rowSums(dge_s$counts >= 5) >= 2
          keep_s[genes5] <- TRUE
          dge_s <- dge_s[keep_s, , keep.lib.sizes = FALSE]
          dge_s <- edgeR::calcNormFactors(dge_s)
          v_s <- limma::voom(dge_s, des_s, plot = FALSE)
          fit_v <- limma::eBayes(limma::lmFit(v_s, des_s))
          tt_v <- limma::topTable(fit_v, coef = "regionLate", number = Inf, sort.by = "none")
          pb_lfc_voom <- tt_v[g, "logFC"]
          pb_p_voom   <- tt_v[g, "P.Value"]

          dge_s <- edgeR::estimateDisp(dge_s, des_s)
          ql_s <- edgeR::glmQLFTest(edgeR::glmQLFit(dge_s, des_s), coef = "regionLate")
          tt_e <- edgeR::topTags(ql_s, n = Inf, sort.by = "none")$table
          pb_lfc_edger  <- tt_e[g, "logFC"]
          pb_p_edger    <- tt_e[g, "PValue"]
          pb_disp_edger <- dge_s$tagwise.dispersion[match(g, rownames(dge_s))]
        }
      }

      r12_rows[[paste(st, g, sep = "_")]] <- tibble(
        Subcluster = st, Gene = g, n_cells = nrow(df_c), n_donors = length(unique(df_c$donor)),
        QP_Dispersion_Phi = disp_qp,
        QP_IRR = irr_qp, QP_CI_lo = ci_qp[1], QP_CI_hi = ci_qp[2],
        QP_df_Satt = df_satt_qp, QP_P_CR2 = p_qp_cr2,
        NB_Theta = theta_nb, NB_Alpha_Disp = disp_nb,
        NB_IRR = irr_nb, NB_CI_lo = ci_nb[1], NB_CI_hi = ci_nb[2],
        NB_df_Satt = df_satt_nb, NB_P_CR2 = p_nb_cr2,
        n_Paired_Donors_GE3 = length(paired_dn),
        PB_edgeR_log2FC = pb_lfc_edger, PB_edgeR_P = pb_p_edger, PB_edgeR_Disp = pb_disp_edger,
        PB_voom_log2FC  = pb_lfc_voom,  PB_voom_P  = pb_p_voom
      )
    }
  }
  r12_df <- bind_rows(r12_rows)
  wdf(r12_df, "R12: 亚群计数模型 (Quasi-Poisson / NB GLM + CR2 + Dispersion + Donor×Cluster Pseudobulk)",
      "R12_subcluster_NB_QP_pseudobulk.csv")
}, error = function(e) wlog("[R12 异常]: ", conditionMessage(e)))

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
# R14: Pseudotime 深度鲁棒性 (换 Root、Stage 校正/分层、Cluster 分层、表达匹配随机 5 基因 Null)
# ==============================================================================
tryCatch({
  wlog("\n==================== [R14] Pseudotime 深度鲁棒性与表达匹配 Null ====================")
  hvg_no5 <- setdiff(hvg2000, genes5)
  pca_no5 <- prcomp(t(norm_mat[hvg_no5, ]), center = TRUE, scale. = TRUE)$x[, 1:15]

  compute_dpt <- function(emb, root_idx, s4_idx) {
    dist_mat <- as.matrix(dist(emb))
    sigma <- median(apply(dist_mat, 1, function(d) sort(d)[16]))
    K_mat <- exp(-(dist_mat^2) / (2 * sigma^2))
    diag(K_mat) <- 0
    d_vec <- rowSums(K_mat)
    T_mat <- sweep(sweep(K_mat, 1, sqrt(d_vec), "/"), 2, sqrt(d_vec), "/")
    eig <- eigen(T_mat, symmetric = TRUE)
    vals <- eig$values[2:10]
    vecs <- eig$vectors[, 2:10, drop = FALSE]
    psi <- sweep(vecs, 1, sqrt(d_vec), "/")
    mult <- vals / pmax(1 - vals, 1e-6)
    M_emb <- sweep(psi, 2, mult, "*")
    dpt <- sqrt(rowSums(sweep(M_emb, 2, M_emb[root_idx, ], "-")^2))
    if (mean(dpt[s4_idx]) < mean(dpt[which(meta$stage == "S0")])) dpt <- -dpt
    dpt
  }

  s0_idx <- which(meta$stage == "S0")
  s4_idx <- which(meta$stage == "S4")
  homc_sc <- colMeans(norm_mat[intersect(markers_7$HomC, rownames(norm_mat)), , drop = FALSE])
  ec_sc   <- colMeans(norm_mat[intersect(markers_7$EC, rownames(norm_mat)), , drop = FALSE])
  htc_fc  <- colMeans(norm_mat[intersect(c(markers_7$HTC, markers_7$FC), rownames(norm_mat)), , drop = FALSE])

  root_A <- s0_idx[which.max(homc_sc[s0_idx])]
  root_B <- s0_idx[which.max(ec_sc[s0_idx])]
  root_C <- s0_idx[which.min(htc_fc[s0_idx])]
  root_D <- s0_idx[which.min(pca_no5[s0_idx, 1])]

  dpt_A <- compute_dpt(pca_no5, root_A, s4_idx)
  dpt_B <- compute_dpt(pca_no5, root_B, s4_idx)
  dpt_C <- compute_dpt(pca_no5, root_C, s4_idx)
  dpt_D <- compute_dpt(pca_no5, root_D, s4_idx)
  pc1_no5 <- pca_no5[, 1]
  if (cor(pc1_no5, as.numeric(factor(meta$stage))) < 0) pc1_no5 <- -pc1_no5

  meta$dpt_A <- dpt_A

  eval_donor_rho <- function(pt_vec, label_str) {
    rhos <- sapply(sort(unique(meta$donor)), function(dn) {
      idx <- which(meta$donor == dn)
      cor(pt_vec[idx], meta$score_within_donor[idx], method = "spearman")
    })
    tt <- t.test(rhos, mu = 0)
    wt <- suppressWarnings(wilcox.test(rhos, mu = 0, exact = TRUE))
    tibble(
      Test_Type = "1_Root_and_Trajectory_Algorithm",
      Stratum = label_str,
      n_units = length(rhos),
      Mean_rho_or_Beta = mean(rhos),
      CI_lo = tt$conf.int[1], CI_hi = tt$conf.int[2],
      P_parametric = tt$p.value,
      P_nonparam = wt$p.value,
      n_negative = sum(rhos < 0)
    )
  }

  r14_roots <- bind_rows(
    eval_donor_rho(dpt_A, "Root_A_MaxHomC_S0 (Primary)"),
    eval_donor_rho(dpt_B, "Root_B_MaxEC_S0"),
    eval_donor_rho(dpt_C, "Root_C_MinHTC_FC_S0"),
    eval_donor_rho(dpt_D, "Root_D_ExtremePC1_S0"),
    eval_donor_rho(pc1_no5, "Principal_Axis_PC1_no5")
  )

  # 2. Stage-adjusted & Stage-stratified analysis
  r14_stage_list <- list()
  rhos_part_stage <- sapply(sort(unique(meta$donor)), function(dn) {
    sub <- meta %>% filter(donor == dn)
    r_pt <- resid(lm(rank(dpt_A) ~ factor(stage), data = sub))
    r_sc <- resid(lm(rank(score_within_donor) ~ factor(stage), data = sub))
    cor(r_pt, r_sc)
  })
  tt_ps <- t.test(rhos_part_stage, mu = 0)
  wt_ps <- suppressWarnings(wilcox.test(rhos_part_stage, mu = 0))
  r14_stage_list[["Partial_Stage_Controlled"]] <- tibble(
    Test_Type = "2_Stage_Controlled_and_Stratified",
    Stratum = "WithinDonor_Partial_Rho_adj_StageFactor",
    n_units = length(rhos_part_stage),
    Mean_rho_or_Beta = mean(rhos_part_stage),
    CI_lo = tt_ps$conf.int[1], CI_hi = tt_ps$conf.int[2],
    P_parametric = tt_ps$p.value, P_nonparam = wt_ps$p.value,
    n_negative = sum(rhos_part_stage < 0)
  )

  for (st_lvl in c("S0", "S1", "S2", "S3", "S4")) {
    rhos_st <- sapply(sort(unique(meta$donor)), function(dn) {
      sub <- meta %>% filter(donor == dn, stage == st_lvl)
      if (nrow(sub) < 10) return(NA_real_)
      cor(sub$dpt_A, sub$score_within_donor, method = "spearman")
    })
    rhos_st <- rhos_st[!is.na(rhos_st)]
    tt_st <- t.test(rhos_st, mu = 0)
    wt_st <- suppressWarnings(wilcox.test(rhos_st, mu = 0))
    r14_stage_list[[paste0("Within_", st_lvl)]] <- tibble(
      Test_Type = "2_Stage_Controlled_and_Stratified",
      Stratum = paste0("Within_Stage_", st_lvl),
      n_units = length(rhos_st),
      Mean_rho_or_Beta = mean(rhos_st),
      CI_lo = tt_st$conf.int[1], CI_hi = tt_st$conf.int[2],
      P_parametric = tt_st$p.value, P_nonparam = wt_st$p.value,
      n_negative = sum(rhos_st < 0)
    )
  }

  # 3. Cluster-adjusted & Cluster-stratified analysis
  r14_cl_list <- list()
  rhos_part_cl <- sapply(sort(unique(meta$donor)), function(dn) {
    sub <- meta %>% filter(donor == dn)
    r_pt <- resid(lm(rank(dpt_A) ~ factor(cluster_k7), data = sub))
    r_sc <- resid(lm(rank(score_within_donor) ~ factor(cluster_k7), data = sub))
    cor(r_pt, r_sc)
  })
  tt_pc <- t.test(rhos_part_cl, mu = 0)
  wt_pc <- suppressWarnings(wilcox.test(rhos_part_cl, mu = 0))
  r14_cl_list[["Partial_Cluster_Controlled"]] <- tibble(
    Test_Type = "3_Cluster_Controlled_and_Stratified",
    Stratum = "WithinDonor_Partial_Rho_adj_ClusterK7",
    n_units = length(rhos_part_cl),
    Mean_rho_or_Beta = mean(rhos_part_cl),
    CI_lo = tt_pc$conf.int[1], CI_hi = tt_pc$conf.int[2],
    P_parametric = tt_pc$p.value, P_nonparam = wt_pc$p.value,
    n_negative = sum(rhos_part_cl < 0)
  )

  for (cl_lvl in sort(unique(meta$cluster_k7))) {
    rhos_cl <- sapply(sort(unique(meta$donor)), function(dn) {
      sub <- meta %>% filter(donor == dn, cluster_k7 == cl_lvl)
      if (nrow(sub) < 8) return(NA_real_)
      cor(sub$dpt_A, sub$score_within_donor, method = "spearman")
    })
    rhos_cl <- rhos_cl[!is.na(rhos_cl)]
    if (length(rhos_cl) >= 4) {
      tt_cl <- t.test(rhos_cl, mu = 0)
      wt_cl <- suppressWarnings(wilcox.test(rhos_cl, mu = 0))
      r14_cl_list[[paste0("Within_Cluster_", cl_lvl)]] <- tibble(
        Test_Type = "3_Cluster_Controlled_and_Stratified",
        Stratum = paste0("Within_Subcluster_", cl_lvl),
        n_units = length(rhos_cl),
        Mean_rho_or_Beta = mean(rhos_cl),
        CI_lo = tt_cl$conf.int[1], CI_hi = tt_cl$conf.int[2],
        P_parametric = tt_cl$p.value, P_nonparam = wt_cl$p.value,
        n_negative = sum(rhos_cl < 0)
      )
    }
  }

  # 4. 表达量与检出率匹配的随机 5 基因 Null 分布 (B = 1,000)
  bg_genes <- setdiff(rownames(norm_mat), genes5)
  g_mean <- rowMeans(norm_mat)
  g_det  <- rowMeans(counts > 0)

  matched_pools <- lapply(genes5, function(g) {
    d_m <- abs(g_mean[bg_genes] - g_mean[g]) / max(sd(g_mean[bg_genes]), 1e-6)
    d_d <- abs(g_det[bg_genes]  - g_det[g])  / max(sd(g_det[bg_genes]), 1e-6)
    bg_genes[order(d_m + d_d)[1:100]]
  })
  names(matched_pools) <- genes5

  set.seed(2026)
  B_null <- 1000
  null_mean_rhos <- numeric(B_null)
  donor_idx_list <- split(seq_len(nrow(meta)), meta$donor)

  for (b in seq_len(B_null)) {
    rand_g <- sapply(genes5, function(g) sample(matched_pools[[g]], 1))
    rand_sc <- numeric(nrow(meta))
    for (idx in donor_idx_list) {
      z_sub <- scale(t(norm_mat[rand_g, idx, drop = FALSE]))
      rand_sc[idx] <- rowMeans(z_sub, na.rm = TRUE)
    }
    null_mean_rhos[b] <- mean(sapply(donor_idx_list, function(idx) cor(dpt_A[idx], rand_sc[idx], method = "spearman")))
  }

  obs_rho <- mean(sapply(donor_idx_list, function(idx) cor(dpt_A[idx], meta$score_within_donor[idx], method = "spearman")))
  emp_p_null <- (sum(null_mean_rhos <= obs_rho) + 1) / (B_null + 1)

  r14_null_row <- tibble(
    Test_Type = "4_Expression_Matched_Random5Gene_Null",
    Stratum = sprintf("Null_B1000 (Null mean=%.3f, SD=%.3f) vs Obs=%.3f", mean(null_mean_rhos), sd(null_mean_rhos), obs_rho),
    n_units = B_null,
    Mean_rho_or_Beta = mean(null_mean_rhos),
    CI_lo = quantile(null_mean_rhos, 0.025),
    CI_hi = quantile(null_mean_rhos, 0.975),
    P_parametric = emp_p_null,
    P_nonparam = emp_p_null,
    n_negative = sum(null_mean_rhos <= obs_rho)
  )

  r14_all <- bind_rows(r14_roots, bind_rows(r14_stage_list), bind_rows(r14_cl_list), r14_null_row)
  wdf(r14_all, "R14: DPT 轨迹深度敏感性 (Root/Stage分层/Cluster分层/表达匹配随机五基因Null)",
      "R14_DPT_sensitivity_and_null.csv")
}, error = function(e) wlog("[R14 异常]: ", conditionMessage(e)))

# ==============================================================================
# R15 & R18: GSE114007 同一 CV Splits 配对 ΔAUC/Brier 审计 + 完整 50 Hallmark fry
# ==============================================================================
tryCatch({
  wlog("\n==================== [R15 & R18] GSE114007 配对嵌套 CV 与 50 Hallmark fry ====================")
  parse_geo_114007 <- function(gz_path, plat_name) {
    lines <- readLines(gzfile(gz_path), warn = FALSE)
    get_field <- function(prefix) {
      idx <- grep(paste0("^", prefix), lines)
      if (length(idx) == 0) return(NULL)
      lapply(idx, function(i) gsub('^"|"$', "", strsplit(lines[i], "\t")[[1]][-1]))
    }
    geo_acc <- get_field("!Sample_geo_accession")[[1]]
    title <- get_field("!Sample_title")[[1]]
    chars <- get_field("!Sample_characteristics_ch1")
    df <- tibble(gsm = geo_acc, title = title, platform = plat_name)
    if (!is.null(chars)) {
      for (k in seq_along(chars)) df[[paste0("char_", k)]] <- chars[[k]]
    }
    df
  }

  f_sm1 <- find_data_file("GSE114007-GPL11154_series_matrix\\.txt\\.gz$")
  f_sm2 <- find_data_file("GSE114007-GPL18573_series_matrix\\.txt\\.gz$")
  f_nc  <- find_data_file("GSE114007_normal_normalized\\.counts\\.txt\\.gz$")
  f_oc  <- find_data_file("GSE114007_OA_normalized\\.counts\\.txt\\.gz$")

  ph_all <- bind_rows(
    parse_geo_114007(f_sm1, "GPL11154"),
    parse_geo_114007(f_sm2, "GPL18573")
  )
  norm_cnt <- read.table(gzfile(f_nc), header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
  oa_cnt   <- read.table(gzfile(f_oc), header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
  common_g <- intersect(rownames(norm_cnt), rownames(oa_cnt))
  expr114 <- as.matrix(cbind(norm_cnt[common_g, , drop = FALSE], oa_cnt[common_g, , drop = FALSE])); if (max(expr114, na.rm = TRUE) > 50) expr114 <- log2(pmax(expr114, 0) + 1)

  ph_clean <- ph_all %>%
    rowwise() %>%
    mutate(
      all_chars = paste(c_across(starts_with("char_")), collapse = " | "),
      age = as.numeric(sub(".*age:\\s*([0-9.]+).*", "\\1", all_chars, ignore.case = TRUE)),
      sex = sub(".*(?:sex|gender):\\s*([^|]+).*", "\\1", all_chars, ignore.case = TRUE) %>% trimws(),
      status = ifelse(grepl("^OA|osteoarthritis", title, ignore.case = TRUE), "OA", "Normal"),
      status_bin = ifelse(status == "OA", 1, 0)
    ) %>%
    ungroup()

  sample_ids <- intersect(colnames(expr114), ph_clean$title)
  ph_clean <- ph_clean %>% filter(title %in% sample_ids) %>% arrange(match(title, sample_ids))
  expr114 <- expr114[, ph_clean$title, drop = FALSE]

  # ---------------- R15: 同一 CV Splits 下的配对 ΔAUC + Bootstrap CI + Brier ----------------
  set.seed(202604)
  n_rep <- 100
  K <- 5
  idx1 <- which(ph_clean$status_bin == 1)
  idx0 <- which(ph_clean$status_bin == 0)
  y_true <- ph_clean$status_bin

  calc_auc <- function(p_hat, y) {
    p1 <- p_hat[y == 1]; p0 <- p_hat[y == 0]
    mean(outer(p1, p0, ">")) + 0.5 * mean(outer(p1, p0, "=="))
  }
  calc_brier <- function(p_hat, y) mean((p_hat - y)^2)

  auc_cov  <- numeric(n_rep); brier_cov  <- numeric(n_rep)
  auc_plus_raw <- numeric(n_rep); brier_plus_raw <- numeric(n_rep)
  auc_plus_res <- numeric(n_rep); brier_plus_res <- numeric(n_rep)
  auc_res_only <- numeric(n_rep); brier_res_only <- numeric(n_rep)

  oof_pool_cov <- matrix(NA_real_, nrow = nrow(ph_clean), ncol = n_rep)
  oof_pool_plus_raw <- matrix(NA_real_, nrow = nrow(ph_clean), ncol = n_rep)
  oof_pool_plus_res <- matrix(NA_real_, nrow = nrow(ph_clean), ncol = n_rep)

  for (r in seq_len(n_rep)) {
    f1 <- sample(rep(1:K, length.out = length(idx1)))
    f0 <- sample(rep(1:K, length.out = length(idx0)))
    fid <- integer(nrow(ph_clean))
    fid[idx1] <- f1; fid[idx0] <- f0

    p_cov <- numeric(nrow(ph_clean))
    p_plus_raw <- numeric(nrow(ph_clean))
    p_plus_res <- numeric(nrow(ph_clean))
    p_res_only <- numeric(nrow(ph_clean))

    for (k in seq_len(K)) {
      tr <- which(fid != k); te <- which(fid == k)

      m_cov <- suppressWarnings(glm(status_bin ~ age + sex + platform, data = ph_clean[tr, ], family = binomial()))
      p_cov[te] <- predict(m_cov, newdata = ph_clean[te, ], type = "response")

      raw_tr_mat <- matrix(NA_real_, nrow = length(tr), ncol = 5)
      raw_te_mat <- matrix(NA_real_, nrow = length(te), ncol = 5)
      res_tr_mat <- matrix(NA_real_, nrow = length(tr), ncol = 5)
      res_te_mat <- matrix(NA_real_, nrow = length(te), ncol = 5)

      for (j in seq_along(genes5)) {
        yv <- as.numeric(expr114[genes5[j], ])
        raw_tr_mat[, j] <- (yv[tr] - mean(yv[tr])) / sd(yv[tr])
        raw_te_mat[, j] <- (yv[te] - mean(yv[tr])) / sd(yv[tr])

        mg <- lm(yv[tr] ~ age + sex + platform, data = ph_clean[tr, ])
        r_tr <- yv[tr] - predict(mg, newdata = ph_clean[tr, ])
        r_te <- yv[te] - predict(mg, newdata = ph_clean[te, ])
        res_tr_mat[, j] <- (r_tr - mean(r_tr)) / sd(r_tr)
        res_te_mat[, j] <- (r_te - mean(r_tr)) / sd(r_tr)
      }

      df_tr <- ph_clean[tr, ] %>% mutate(sc_raw = rowMeans(raw_tr_mat), sc_res = rowMeans(res_tr_mat))
      df_te <- ph_clean[te, ] %>% mutate(sc_raw = rowMeans(raw_te_mat), sc_res = rowMeans(res_te_mat))

      m_plus_raw <- suppressWarnings(glm(status_bin ~ age + sex + platform + sc_raw, data = df_tr, family = binomial()))
      p_plus_raw[te] <- predict(m_plus_raw, newdata = df_te, type = "response")

      m_plus_res <- suppressWarnings(glm(status_bin ~ age + sex + platform + sc_res, data = df_tr, family = binomial()))
      p_plus_res[te] <- predict(m_plus_res, newdata = df_te, type = "response")

      m_res_only <- suppressWarnings(glm(status_bin ~ sc_res, data = df_tr, family = binomial()))
      p_res_only[te] <- predict(m_res_only, newdata = df_te, type = "response")
    }

    auc_cov[r]      <- calc_auc(p_cov, y_true);      brier_cov[r]      <- calc_brier(p_cov, y_true)
    auc_plus_raw[r] <- calc_auc(p_plus_raw, y_true); brier_plus_raw[r] <- calc_brier(p_plus_raw, y_true)
    auc_plus_res[r] <- calc_auc(p_plus_res, y_true); brier_plus_res[r] <- calc_brier(p_plus_res, y_true)
    auc_res_only[r] <- calc_auc(p_res_only, y_true); brier_res_only[r] <- calc_brier(p_res_only, y_true)

    oof_pool_cov[, r] <- p_cov
    oof_pool_plus_raw[, r] <- p_plus_raw
    oof_pool_plus_res[, r] <- p_plus_res
  }

  mean_p_cov <- rowMeans(oof_pool_cov)
  mean_p_plus_raw <- rowMeans(oof_pool_plus_raw)
  mean_p_plus_res <- rowMeans(oof_pool_plus_res)

  set.seed(202604)
  boot_dauc_raw <- numeric(2000); boot_dbrier_raw <- numeric(2000)
  boot_dauc_res <- numeric(2000); boot_dbrier_res <- numeric(2000)
  for (b in seq_len(2000)) {
    bs <- c(sample(idx1, replace = TRUE), sample(idx0, replace = TRUE))
    yb <- y_true[bs]
    boot_dauc_raw[b]   <- calc_auc(mean_p_plus_raw[bs], yb)   - calc_auc(mean_p_cov[bs], yb)
    boot_dbrier_raw[b] <- calc_brier(mean_p_plus_raw[bs], yb) - calc_brier(mean_p_cov[bs], yb)
    boot_dauc_res[b]   <- calc_auc(mean_p_plus_res[bs], yb)   - calc_auc(mean_p_cov[bs], yb)
    boot_dbrier_res[b] <- calc_brier(mean_p_plus_res[bs], yb) - calc_brier(mean_p_cov[bs], yb)
  }

  raw_z_full <- as.numeric(rowMeans(scale(t(expr114[genes5, ]))))
  m_full_cov <- glm(status_bin ~ age + sex + platform, data = ph_clean, family = binomial())
  m_full_add <- glm(status_bin ~ age + sex + platform + raw_z_full, data = ph_clean, family = binomial())
  lrt_p <- anova(m_full_cov, m_full_add, test = "Chisq")[2, "Pr(>Chi)"]

  r15_tab <- tibble(
    Model = c(
      "1_Covariates_Only (age + sex + platform)",
      "2_Covariates + Raw_5Gene_Score (same CV splits)",
      "3_Covariates + Residualized_5Gene_Score (same CV splits)",
      "4_Residualized_5Gene_Score_Alone (in-fold)"
    ),
    Mean_CV_AUC = c(mean(auc_cov), mean(auc_plus_raw), mean(auc_plus_res), mean(auc_res_only)),
    SD_CV_AUC   = c(sd(auc_cov), sd(auc_plus_raw), sd(auc_plus_res), sd(auc_res_only)),
    Paired_Delta_AUC_vs_Cov = c(0, mean(auc_plus_raw - auc_cov), mean(auc_plus_res - auc_cov), mean(auc_res_only - auc_cov)),
    Boot95CI_Delta_AUC_lo   = c(NA, quantile(boot_dauc_raw, 0.025), quantile(boot_dauc_res, 0.025), NA),
    Boot95CI_Delta_AUC_hi   = c(NA, quantile(boot_dauc_raw, 0.975), quantile(boot_dauc_res, 0.975), NA),
    Mean_OOF_Brier = c(mean(brier_cov), mean(brier_plus_raw), mean(brier_plus_res), mean(brier_res_only)),
    Paired_Delta_Brier_vs_Cov = c(0, mean(brier_plus_raw - brier_cov), mean(brier_plus_res - brier_cov), mean(brier_res_only - brier_cov)),
    Boot95CI_Delta_Brier_lo   = c(NA, quantile(boot_dbrier_raw, 0.025), quantile(boot_dbrier_res, 0.025), NA),
    Boot95CI_Delta_Brier_hi   = c(NA, quantile(boot_dbrier_raw, 0.975), quantile(boot_dbrier_res, 0.975), NA),
    FullSample_LRT_P_vs_Cov   = c(NA, lrt_p, lrt_p, NA)
  )
  wdf(r15_tab, "R15: GSE114007 同一 CV Splits 配对 ΔAUC + Bootstrap CI + Brier Score 审计",
      "R15_GSE114007_paired_CV_incremental.csv")

  # ---------------- R18: 导出完整 50 个 Hallmark 的 limma::fry 结果 ----------------
  hallmark_list <- NULL
  if (has_msigdbr) {
    hm_df <- tryCatch(
      msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
      error = function(e) suppressWarnings(msigdbr::msigdbr(species = "Homo sapiens", category = "H"))
    )
    hallmark_list <- split(hm_df$gene_symbol, hm_df$gs_name)
  } else {
    gmt_file <- find_data_file("hallmark|h\\.all")
    if (!is.null(gmt_file) && grepl("\\.rds$", gmt_file, ignore.case = TRUE)) {
      hallmark_list <- readRDS(gmt_file)
    } else if (!is.null(gmt_file) && grepl("\\.gmt$", gmt_file, ignore.case = TRUE)) {
      glines <- readLines(gmt_file, warn = FALSE)
      hallmark_list <- lapply(glines, function(l) strsplit(l, "\t")[[1]][-(1:2)])
      names(hallmark_list) <- sapply(glines, function(l) strsplit(l, "\t")[[1]][1])
    }
  }

  if (!is.null(hallmark_list)) {
    ph_clean$score_raw <- raw_z_full
    des_m1 <- model.matrix(~ score_raw + age + sex + platform, data = ph_clean)
    des_m2 <- model.matrix(~ score_raw + status_bin + age + sex + platform, data = ph_clean)

    idx_full  <- lapply(hallmark_list, function(gs) which(rownames(expr114) %in% gs))
    idx_strip <- lapply(hallmark_list, function(gs) which(rownames(expr114) %in% setdiff(gs, genes5)))

    c_m1 <- which(colnames(des_m1) == "score_raw")
    c_m2 <- which(colnames(des_m2) == "score_raw")
    fry_m1_full  <- limma::fry(expr114, index = idx_full,  design = des_m1, contrast = c_m1)
    fry_m2_full  <- limma::fry(expr114, index = idx_full,  design = des_m2, contrast = c_m2)
    fry_m1_strip <- limma::fry(expr114, index = idx_strip, design = des_m1, contrast = c_m1)
    fry_m2_strip <- limma::fry(expr114, index = idx_strip, design = des_m2, contrast = c_m2)

    pws <- names(hallmark_list)
    r18_tab <- tibble(
      Pathway = pws,
      Overlap_Module_Genes = sapply(pws, function(p) paste(intersect(hallmark_list[[p]], genes5), collapse = ",")),
      N_Genes_Full = fry_m1_full[pws, "NGenes"],
      M1_Full_Direction = fry_m1_full[pws, "Direction"],
      M1_Full_P   = fry_m1_full[pws, "PValue"],
      M1_Full_FDR = fry_m1_full[pws, "FDR"],
      M2_Full_Direction = fry_m2_full[pws, "Direction"],
      M2_Full_P   = fry_m2_full[pws, "PValue"],
      M2_Full_FDR = fry_m2_full[pws, "FDR"],
      N_Genes_Stripped = fry_m1_strip[pws, "NGenes"],
      M1_Strip_Direction = fry_m1_strip[pws, "Direction"],
      M1_Strip_P   = fry_m1_strip[pws, "PValue"],
      M1_Strip_FDR = fry_m1_strip[pws, "FDR"],
      M2_Strip_Direction = fry_m2_strip[pws, "Direction"],
      M2_Strip_P   = fry_m2_strip[pws, "PValue"],
      M2_Strip_FDR = fry_m2_strip[pws, "FDR"]
    ) %>% arrange(M1_Full_P)

    wdf(r18_tab, "R18: 完整 50 个 MSigDB Hallmark 通路 limma::fry 检验结果 (Model 1/2 × 含/不含五基因)",
        "R18_Hallmark50_fry_complete_table.csv", max_rows = 50)
  } else {
    wlog("提示: 未检测到 msigdbr 包或本地 Hallmark GMT/RDS，请安装 install.packages('msigdbr') 后重跑 R18。")
  }
}, error = function(e) wlog("[R15 & R18 异常]: ", conditionMessage(e)))

# ==============================================================================
# R17: GSE117999 的 5 探针存在性核对 + Probe Collapse 规则敏感性
# ==============================================================================
tryCatch({
  wlog("\n==================== [R17] GSE117999 5 探针存在性核对与 Probe Collapse 审计 ====================")
  sm_117 <- find_data_file("GSE117999.*series_matrix\\.txt\\.gz$")
  if (!is.null(sm_117)) {
    lines117 <- readLines(gzfile(sm_117), warn = FALSE)
    get_f117 <- function(prefix) {
      idx <- grep(paste0("^", prefix), lines117)
      if (length(idx) == 0) return(NULL)
      lapply(idx, function(i) gsub('^"|"$', "", strsplit(lines117[i], "\t")[[1]][-1]))
    }
    gsm117 <- get_f117("!Sample_geo_accession")[[1]]
    tit117 <- get_f117("!Sample_title")[[1]]
    chr117 <- get_f117("!Sample_characteristics_ch1")
    ph117 <- tibble(gsm = gsm117, title = tit117)
    if (!is.null(chr117)) for (k in seq_along(chr117)) ph117[[paste0("c", k)]] <- chr117[[k]]
    ph117 <- ph117 %>%
      rowwise() %>%
      mutate(
        all_c = paste(c(title, c_across(starts_with("c"))), collapse = " | "),
        group = ifelse(grepl("OA|TKA|arthroplasty", all_c, ignore.case = TRUE) & !grepl("non-OA|normal|meniscectomy|APM|control", all_c, ignore.case = TRUE),
                       "TKA_OA", "APM_Control")
      ) %>% ungroup()

    beg117 <- grep("^!series_matrix_table_begin", lines117)
    end117 <- grep("^!series_matrix_table_end", lines117)
    expr117_raw <- read.table(text = lines117[(beg117 + 1):(end117 - 1)], header = TRUE, sep = "\t",
                              row.names = 1, na.strings = c("NA", "null", "NULL", ""), check.names = FALSE)

    gpl_id_line <- grep("^!Series_platform_id", lines117, value = TRUE)[1]
    gpl_id <- gsub('^!Series_platform_id\\s*"?|"$', "", gpl_id_line) %>% trimws()
    gpl_file <- find_data_file(paste0(gpl_id, ".*\\.(annot|soft|txt)\\.gz$"))

    if (!is.null(gpl_file)) {
      gl117 <- readLines(gzfile(gpl_file), warn = FALSE)
      gb <- grep("^!platform_table_begin", gl117)
      ge <- grep("^!platform_table_end", gl117)
      gpl117 <- read.table(text = gl117[(gb + 1):(ge - 1)], header = TRUE, sep = "\t", quote = "", comment.char = "", check.names = FALSE)
      scol <- grep("Gene symbol|Symbol|GENE_SYMBOL", colnames(gpl117), value = TRUE, ignore.case = TRUE)[1]

      pmap117 <- lapply(genes5, function(g) {
        hit <- which(sapply(strsplit(as.character(gpl117[[scol]]), "///|;|,"), function(v) g %in% trimws(v)))
        tibble(Gene = g, Probe_ID = as.character(gpl117[hit, 1]))
      }) %>% bind_rows() %>% filter(Probe_ID %in% rownames(expr117_raw))

      wdf(pmap117, sprintf("R17a: GSE117999 (%s) 五基因对应的芯片探针列表", gpl_id), "R17a_GSE117999_probe_mapping.csv")

      sample_audit <- lapply(seq_len(nrow(ph117)), function(i) {
        gid <- ph117$gsm[i]
        total_non_na <- sum(!is.na(expr117_raw[, gid]))
        gene_present <- sapply(genes5, function(g) {
          pids <- pmap117$Probe_ID[pmap117$Gene == g]
          any(!is.na(expr117_raw[pids, gid]))
        })
        tibble(
          GSM = gid, Title = ph117$title[i], Group = ph117$group[i],
          Total_Valid_Probes_on_Array = total_non_na,
          ADM_present = gene_present["ADM"], DUSP1_present = gene_present["DUSP1"],
          IFRD1_present = gene_present["IFRD1"], ETS2_present = gene_present["ETS2"],
          TOB1_present = gene_present["TOB1"],
          N_Module_Genes_Present = sum(gene_present),
          Status = ifelse(sum(gene_present) == 5, "Included (5/5)", "Excluded (0/5 null)")
        )
      }) %>% bind_rows()
      wdf(sample_audit, "R17b: GSE117999 全部 24 例样本五基因探针存在性逐例核查表", "R17b_GSE117999_24samples_probe_audit.csv")

      valid_gsms <- sample_audit$GSM[sample_audit$N_Module_Genes_Present == 5]
      ph20 <- ph117 %>% filter(gsm %in% valid_gsms)
      sub_e20 <- as.matrix(expr117_raw[, ph20$gsm, drop = FALSE])

      collapse_gene <- function(rule) {
        sapply(genes5, function(g) {
          pids <- pmap117$Probe_ID[pmap117$Gene == g]
          mat_p <- sub_e20[pids, , drop = FALSE]
          if (nrow(mat_p) == 1) return(as.numeric(mat_p[1, ]))
          if (rule == "Mean_Across_Probes")   return(colMeans(mat_p, na.rm = TRUE))
          if (rule == "Median_Across_Probes") return(apply(mat_p, 2, median, na.rm = TRUE))
          if (rule == "Max_IQR_Probe") {
            iqrs <- apply(mat_p, 1, IQR, na.rm = TRUE)
            return(as.numeric(mat_p[which.max(iqrs), ]))
          }
        })
      }

      r17_collapse <- lapply(c("Mean_Across_Probes", "Median_Across_Probes", "Max_IQR_Probe"), function(rl) {
        gm <- collapse_gene(rl)
        z_mod <- rowMeans(scale(gm))
        x_oa <- z_mod[ph20$group == "TKA_OA"]
        x_ct <- z_mod[ph20$group == "APM_Control"]
        tw <- t.test(x_oa, x_ct)
        auc_v <- mean(outer(x_oa, x_ct, "<")) + 0.5 * mean(outer(x_oa, x_ct, "=="))
        tibble(
          Collapse_Rule = rl, n_Ctrl = length(x_ct), n_OA = length(x_oa),
          Module_Delta = mean(x_oa) - mean(x_ct),
          CI_lo = tw$conf.int[1], CI_hi = tw$conf.int[2],
          Welch_P = tw$p.value, Empirical_AUC = auc_v
        )
      }) %>% bind_rows()
      wdf(r17_collapse, "R17c: GSE117999 Probe Collapse 规则敏感性 (Mean vs Median vs Max-IQR)",
          "R17c_GSE117999_collapse_sensitivity.csv")
    }
  } else {
    wlog("提示: 未在 data/ 或 data_cache/ 中找到 GSE117999_series_matrix.txt.gz。")
  }
}, error = function(e) wlog("[R17 异常]: ", conditionMessage(e)))

# ==============================================================================
# R19: Figure 4 重绘 (C 去掉 GSE169077 的 ROC; A 标题/分组改 "Descriptive synovial comparators")
# ==============================================================================
tryCatch({
  wlog("\n==================== [R19] Figure 4 重绘 (Figure4_Revised.pdf / .png) ====================")

  df_fig4a <- tibble(
    Cohort = factor(rev(c(
      "GSE104782 (Knee scRNA-seq, n=10 pairs)",
      "GSE152805 (Knee scRNA-seq, n=3 pairs)",
      "GSE169077 (Knee Microarray, 5 vs 6)",
      "GSE117999 (Knee Microarray, 10 vs 10)",
      "GSE255460 (Loading Contrast, n=8 pairs)",
      "GSE55235 (Synovial Membrane, 10 vs 10)",
      "GSE55457 (Synovial Membrane, 10 vs 10)"
    )), levels = rev(c(
      "GSE104782 (Knee scRNA-seq, n=10 pairs)",
      "GSE152805 (Knee scRNA-seq, n=3 pairs)",
      "GSE169077 (Knee Microarray, 5 vs 6)",
      "GSE117999 (Knee Microarray, 10 vs 10)",
      "GSE255460 (Loading Contrast, n=8 pairs)",
      "GSE55235 (Synovial Membrane, 10 vs 10)",
      "GSE55457 (Synovial Membrane, 10 vs 10)"
    ))),
    Tier = factor(rev(c(
      "Primary paired within-knee",
      "Primary paired within-knee",
      "Supportive cartilage",
      "Supportive cartilage",
      "Regional loading contrast",
      "Descriptive synovial comparators",
      "Descriptive synovial comparators"
    )), levels = c(
      "Primary paired within-knee",
      "Supportive cartilage",
      "Regional loading contrast",
      "Descriptive synovial comparators"
    )),
    Delta = rev(c(-0.368, -0.436, -1.417, -0.344, -0.089, -1.513, -0.807)),
    CI_lo = rev(c(-0.507, -0.911, -2.286, -0.806, -0.342, -1.884, -1.302)),
    CI_hi = rev(c(-0.222,  0.038, -0.548,  0.119,  0.164, -1.142, -0.312)),
    P_lbl = rev(c("P = 0.00028", "P = 0.0583", "P = 0.00544", "P = 0.130", "P = 0.438", "P = 5.66e-8", "P = 0.00321"))
  )

  p4a <- ggplot(df_fig4a, aes(x = Delta, y = Cohort, color = Tier)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.6) +
    geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi), height = 0.22, linewidth = 0.75) +
    geom_point(size = 3.2) +
    geom_text(aes(label = sprintf("%.3f (%s)", Delta, P_lbl), x = pmax(CI_hi, 0) + 0.08),
              hjust = 0, size = 3.0, color = "grey15", show.legend = FALSE) +
    scale_color_manual(values = c(
      "Primary paired within-knee"      = "#1B4F72",
      "Supportive cartilage"            = "#2874A6",
      "Regional loading contrast"       = "#7F8C8D",
      "Descriptive synovial comparators"= "#B03A2E"
    )) +
    scale_x_continuous(limits = c(-2.55, 1.35), breaks = seq(-2.5, 0.5, 0.5)) +
    labs(
      title = "A. Multi-Tier Replication & Descriptive Synovial Comparators",
      subtitle = "(GSE114007 confounding audit detailed separately in Fig. 2)",
      x = "Composite Module Score Shift (Delta, 95% CI)",
      y = NULL, color = "Evidence Tier"
    ) +
    theme_classic(base_size = 10.5) +
    theme(
      plot.title = element_text(face = "bold", size = 11),
      plot.subtitle = element_text(size = 9, color = "grey35"),
      legend.position = "bottom",
      legend.title = element_text(face = "bold", size = 9),
      legend.text = element_text(size = 8.5)
    ) +
    guides(color = guide_legend(nrow = 2))

  df_fig4b <- tibble(
    Feature = factor(rev(c("ADM", "ETS2", "IFRD1", "DUSP1", "TOB1", "Module_5Gene_Z")),
                     levels = rev(c("ADM", "ETS2", "IFRD1", "DUSP1", "TOB1", "Module_5Gene_Z"))),
    Mean_Diff = rev(c(-0.433, -0.230, -0.027, 0.005, 0.102, -0.211)),
    CI_lo     = rev(c(-0.772, -0.427, -0.073, -0.201, -0.053, -0.383)),
    CI_hi     = rev(c(-0.093, -0.032,  0.019,  0.211,  0.258, -0.039)),
    Sig_Group = rev(c("Nominal (q_BH=0.0596)", "Nominal (q_BH=0.0596)", "NS", "NS", "NS", "Composite P=0.0175"))
  )

  p4b <- ggplot(df_fig4b, aes(x = Mean_Diff, y = Feature, color = Sig_Group)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey45", linewidth = 0.6) +
    geom_errorbarh(aes(xmin = CI_lo, xmax = CI_hi), height = 0.22, linewidth = 0.75) +
    geom_point(size = 3.2) +
    scale_color_manual(values = c(
      "Composite P=0.0175"      = "#1B4F72",
      "Nominal (q_BH=0.0596)" = "#2E86C1",
      "NS"                    = "#95A5A6"
    )) +
    labs(
      title = "B. RAAK Mixed Knee/Hip Paired Cohort (GSE57218, n = 33 pairs)",
      x = "Paired Difference (OA-Lesioned vs. Preserved, 95% CI)",
      y = NULL, color = NULL
    ) +
    theme_classic(base_size = 10.5) +
    theme(
      plot.title = element_text(face = "bold", size = 11),
      legend.position = "bottom"
    )

  roc_df <- NULL
  sm_117_plot <- find_data_file("GSE117999.*series_matrix\\.txt\\.gz$")
  if (file.exists(file.path(out_dir, "R17b_GSE117999_24samples_probe_audit.csv")) && !is.null(sm_117_plot)) {
    lines117 <- readLines(gzfile(sm_117_plot), warn = FALSE)
    beg117 <- grep("^!series_matrix_table_begin", lines117)
    end117 <- grep("^!series_matrix_table_end", lines117)
    e117 <- read.table(text = lines117[(beg117 + 1):(end117 - 1)], header = TRUE, sep = "\t",
                       row.names = 1, na.strings = c("NA", "null", "NULL", ""), check.names = FALSE)
    pmap <- read.csv(file.path(out_dir, "R17a_GSE117999_probe_mapping.csv"))
    sa <- read.csv(file.path(out_dir, "R17b_GSE117999_24samples_probe_audit.csv"))
    v_gsm <- sa$GSM[sa$N_Module_Genes_Present == 5]
    v_grp <- ifelse(sa$Group[sa$N_Module_Genes_Present == 5] == "TKA_OA", 1, 0)
    gm20 <- sapply(genes5, function(g) colMeans(as.matrix(e117[pmap$Probe_ID[pmap$Gene == g], v_gsm, drop = FALSE]), na.rm = TRUE))
    sc20 <- -rowMeans(scale(gm20))
    ths <- c(-Inf, sort(unique(sc20)), Inf)
    tpr <- sapply(ths, function(t) mean(sc20[v_grp == 1] >= t))
    fpr <- sapply(ths, function(t) mean(sc20[v_grp == 0] >= t))
    roc_df <- tibble(FPR = fpr, TPR = tpr) %>% arrange(FPR, TPR)
    auc_val <- mean(outer(sc20[v_grp == 1], sc20[v_grp == 0], ">")) +
               0.5 * mean(outer(sc20[v_grp == 1], sc20[v_grp == 0], "=="))
    v10 <- sapply(sc20[v_grp == 1], function(x) mean(x > sc20[v_grp == 0]) + 0.5 * mean(x == sc20[v_grp == 0]))
    v01 <- sapply(sc20[v_grp == 0], function(y) mean(sc20[v_grp == 1] > y) + 0.5 * mean(sc20[v_grp == 1] == y))
    se_auc <- sqrt(var(v10) / length(v10) + var(v01) / length(v01))
    auc_lo <- max(0, auc_val - 1.96 * se_auc); auc_hi <- min(1, auc_val + 1.96 * se_auc)
    delta_val <- mean(sc20[v_grp == 1]) - mean(sc20[v_grp == 0])
  } else {
    stop("GSE117999 series matrix or R17b probe audit not found: cannot compute Figure 4C ROC")
  }

  p4c <- ggplot(roc_df, aes(x = FPR, y = TPR)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey55", linewidth = 0.6) +
    geom_step(color = "#2874A6", linewidth = 1.1) +
    annotate("text", x = 0.98, y = 0.12, hjust = 1, size = 3.2,
             label = sprintf("GSE117999 (10 APM vs. 10 TKA)\nEmpirical AUC = %.3f\n95%% CI [%.3f, %.3f]\n(Small-n GSE169077 ROC omitted)",
                             auc_val, auc_lo, auc_hi)) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(
      title = "C. External Cartilage ROC (GSE117999)",
      x = "1 - Specificity (False Positive Rate)",
      y = "Sensitivity (True Positive Rate)"
    ) +
    theme_classic(base_size = 10.5) +
    theme(plot.title = element_text(face = "bold", size = 11))

  if (requireNamespace("patchwork", quietly = TRUE)) {
    library(patchwork)
    fig4_comb <- p4a / (p4b | p4c) + plot_layout(heights = c(1.25, 1))
    ggsave(file.path(out_dir, "Figure4_Revised.pdf"), fig4_comb, width = 10.5, height = 8.2)
    ggsave(file.path(out_dir, "Figure4_Revised.png"), fig4_comb, width = 10.5, height = 8.2, dpi = 600)
  } else if (requireNamespace("gridExtra", quietly = TRUE)) {
    fig4_comb <- gridExtra::arrangeGrob(p4a, gridExtra::arrangeGrob(p4b, p4c, ncol = 2), nrow = 2, heights = c(1.25, 1))
    ggsave(file.path(out_dir, "Figure4_Revised.pdf"), fig4_comb, width = 10.5, height = 8.2)
    ggsave(file.path(out_dir, "Figure4_Revised.png"), fig4_comb, width = 10.5, height = 8.2, dpi = 600)
  } else {
    ggsave(file.path(out_dir, "Figure4A_Revised.pdf"), p4a, width = 8.5, height = 4.5)
    ggsave(file.path(out_dir, "Figure4B_Revised.pdf"), p4b, width = 5.5, height = 4.0)
    ggsave(file.path(out_dir, "Figure4C_Revised.pdf"), p4c, width = 4.5, height = 4.2)
  }
  wlog("Figure 4 重绘已保存至: ", normalizePath(out_dir))
}, error = function(e) wlog("[R19 异常]: ", conditionMessage(e)))

wlog("\n======================================================================")
wlog("R12 - R19 全部核验与重绘完成! 结果位于: ", normalizePath(out_dir))
wlog("======================================================================")
browseURL(normalizePath(out_dir))
