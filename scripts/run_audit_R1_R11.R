# ==============================================================================
# 审稿意见 R1 - R11 全量自动化核验脚本 (可直接 source(file.choose()) 运行)
# ==============================================================================

out_dir <- "output/audit_R1_R11"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
log_file <- file.path(out_dir, "ALL_R1_R11_MERGED.txt")
con <- file(log_file, open = "wt", encoding = "UTF-8")
on.exit({
  if (isOpen(con)) close(con)
}, add = TRUE)

wlog <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n")
  writeLines(txt, con)
  flush(con)
}

wdf <- function(df, title_str, csv_name = NULL) {
  wlog("\n----------------------------------------------------------------------")
  wlog(title_str)
  wlog("----------------------------------------------------------------------")
  if (!is.null(csv_name)) {
    write.csv(df, file.path(out_dir, csv_name), row.names = FALSE)
  }
  out_lines <- capture.output(print(as.data.frame(df), digits = 5, row.names = FALSE))
  writeLines(out_lines, con)
  flush(con)
  cat(paste(out_lines, collapse = "\n"), "\n")
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(Matrix)
})

genes5 <- c("ADM", "DUSP1", "IFRD1", "ETS2", "TOB1")

wlog("======================================================================")
wlog("R1 - R11 审稿全量核验汇总报告")
wlog("当前工作目录: ", getwd())
wlog("运行时间: ", as.character(Sys.time()))
wlog("======================================================================\n")

# ==============================================================================
# R1 & R2: GSE104782 — ETS2 方向对比 (1464 vs 1579) & 细胞/Barcode 溯源
# ==============================================================================
tryCatch({
  wlog("\n==================== [R1 & R2] GSE104782 溯源与 ETS2 方向审计 ====================")

  # 1. 提取原脚本中对 1464 / 1579 / S2 / cluster_concordance 的处理逻辑
  for (scr in c("01_GSE104782_within_knee_revised.R", "07_revision_fixes.r")) {
    if (file.exists(scr)) {
      lines <- readLines(scr, warn = FALSE)
      hits <- grep("1464|1579|500|S2|ETS2|concordance|Ji", lines)
      wlog("\n[脚本逻辑追踪] ", scr, ":")
      for (h in head(hits, 45)) {
        wlog(sprintf("  L%d: %s", h, lines[h]))
      }
    }
  }

  # 2. 检查 output/cluster_concordance.rds
  cc_obj <- NULL
  if (file.exists("output/cluster_concordance.rds")) {
    cc_obj <- readRDS("output/cluster_concordance.rds")
    wlog("\n[cluster_concordance.rds 结构]: class = ", paste(class(cc_obj), collapse = ", "))
    if (is.list(cc_obj) && !is.data.frame(cc_obj)) {
      wlog("  names = ", paste(names(cc_obj), collapse = ", "))
      for (nm in names(cc_obj)) {
        el <- cc_obj[[nm]]
        if (is.data.frame(el) || is.matrix(el) || is.table(el)) {
          wdf(as.data.frame(el), paste0("cluster_concordance.rds -> ", nm))
        } else if (is.atomic(el) && length(el) <= 20) {
          wlog("  ", nm, " = ", paste(el, collapse = ", "))
        }
      }
    } else if (is.data.frame(cc_obj)) {
      wlog("  dim = ", nrow(cc_obj), " x ", ncol(cc_obj), " | cols = ", paste(colnames(cc_obj), collapse = ", "))
      wdf(head(cc_obj, 15), "cluster_concordance.rds (前15行)")
    }
  }

  # 3. 读取原始 UMI 矩阵 data/GSE104782_allcells_UMI_count.txt.gz 全量核算
  raw_df <- read.table(gzfile("data/GSE104782_allcells_UMI_count.txt.gz"),
                       header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
  raw_mat <- as.matrix(raw_df)
  n_umi <- colSums(raw_mat, na.rm = TRUE)
  n_gene <- colSums(raw_mat > 0, na.rm = TRUE)
  mt_genes <- grep("^MT-", rownames(raw_mat), value = TRUE, ignore.case = TRUE)
  pct_mt <- if (length(mt_genes) > 0) 100 * colSums(raw_mat[mt_genes, , drop = FALSE]) / pmax(n_umi, 1) else rep(NA_real_, ncol(raw_mat))

  wlog("\n[GSE104782 原始矩阵维度]: ", nrow(raw_mat), " genes x ", ncol(raw_mat), " cells")
  wlog("[GSE104782 Barcode 示例]: ", paste(head(colnames(raw_mat), 10), collapse = ", "))

  meta_104 <- tibble(
    barcode = colnames(raw_mat),
    n_umi = n_umi,
    n_gene = n_gene,
    pct_mt = pct_mt,
    pass_500 = n_gene >= 500
  ) %>%
    mutate(
      stage = ifelse(grepl("S[0-4]", barcode), sub(".*(S[0-4]).*", "\\1", barcode), NA_character_),
      donor = ifelse(grepl("P[0-9]+", barcode), sub(".*?(P[0-9]+).*", "\\1", barcode),
                     sub("_.*", "", barcode)),
      region = case_when(
        stage %in% c("S0", "S1") ~ "Early",
        stage %in% c("S3", "S4") ~ "Late",
        stage == "S2" ~ "Intermediate_S2",
        TRUE ~ "Other"
      )
    )

  # 探测 Ji et al. 1,464 细胞集
  bcs_1464 <- NULL
  if (!is.null(cc_obj)) {
    if (is.data.frame(cc_obj)) {
      if (nrow(cc_obj) == 1464) {
        bcs_1464 <- if ("barcode" %in% colnames(cc_obj)) cc_obj$barcode else rownames(cc_obj)
      } else if (any(grepl("ji", colnames(cc_obj), ignore.case = TRUE))) {
        jcol <- grep("ji", colnames(cc_obj), value = TRUE, ignore.case = TRUE)[1]
        sub_j <- cc_obj[!is.na(cc_obj[[jcol]]), , drop = FALSE]
        if (nrow(sub_j) == 1464) {
          bcs_1464 <- if ("barcode" %in% colnames(sub_j)) sub_j$barcode else rownames(sub_j)
        }
      }
    } else if (is.list(cc_obj)) {
      for (nm in names(cc_obj)) {
        el <- cc_obj[[nm]]
        if (is.data.frame(el) && nrow(el) == 1464) {
          bcs_1464 <- if ("barcode" %in% colnames(el)) el$barcode else rownames(el)
        } else if (is.character(el) && length(el) == 1464) {
          bcs_1464 <- el
        }
      }
    }
  }

  r2_stage_tab <- meta_104 %>%
    group_by(pass_500, stage) %>%
    summarise(
      n_cells = n(),
      median_UMI = median(n_umi), IQR_UMI = IQR(n_umi),
      median_genes = median(n_gene), IQR_genes = IQR(n_gene),
      .groups = "drop"
    )
  wdf(r2_stage_tab, "R2: GSE104782 按 QC (>=500 genes) 与分期 (S0-S4) 分布", "R2_GSE104782_stage_QC.csv")

  r2_donor_tab <- meta_104 %>%
    filter(pass_500) %>%
    count(donor, stage) %>%
    pivot_wider(names_from = stage, values_from = n, values_fill = 0)
  wdf(r2_donor_tab, "R2: 1,579 细胞供体 x 分期 (S0-S4) 分布表", "R2_GSE104782_donor_stage_1579.csv")

  if (!is.null(bcs_1464)) {
    meta_104 <- meta_104 %>%
      mutate(
        in_1579 = pass_500,
        in_1464 = barcode %in% bcs_1464,
        set_group = case_when(
          in_1579 & in_1464 ~ "Intersect_1464",
          in_1579 & !in_1464 ~ "Extra_in_1579_only",
          !in_1579 & in_1464 ~ "In_1464_only_lt500",
          TRUE ~ "Excluded_both"
        )
      )
    r2_prov <- tibble(
      Dataset_Step = c("Raw UMI Matrix", "Post-QC (>=500 genes)", "Ji et al. 2019 Annotated", "Intersection (1579 & 1464)", "Extra in 1579 only", "In 1464 only (<500 genes)"),
      File_Or_Rule = c("data/GSE104782_allcells_UMI_count.txt.gz", "n_gene >= 500", "output/cluster_concordance.rds (Ji 2019)", "Intersect", "Setdiff(1579, 1464)", "Setdiff(1464, 1579)"),
      N_Barcodes = c(nrow(meta_104), sum(meta_104$in_1579), sum(meta_104$in_1464),
                     sum(meta_104$in_1579 & meta_104$in_1464),
                     sum(meta_104$in_1579 & !meta_104$in_1464),
                     sum(!meta_104$in_1579 & meta_104$in_1464))
    )
    wdf(r2_prov, "R2: 1,579 vs 1,464 文件与 Barcode 交集溯源表", "R2_barcode_provenance_table.csv")

    r2_extra_qc <- meta_104 %>%
      filter(in_1579 | in_1464) %>%
      group_by(set_group) %>%
      summarise(
        n_cells = n(),
        median_UMI = median(n_umi), IQR_UMI = IQR(n_umi),
        median_genes = median(n_gene), IQR_genes = IQR(n_gene),
        median_pct_mt = median(pct_mt, na.rm = TRUE),
        .groups = "drop"
      )
    wdf(r2_extra_qc, "R2: 多出细胞 vs 1,464 交集细胞 QC 特征对比", "R2_extra115_QC_comparison.csv")

    r2_extra_ds <- meta_104 %>%
      filter(in_1579) %>%
      count(set_group, donor, stage) %>%
      pivot_wider(names_from = stage, values_from = n, values_fill = 0)
    wdf(r2_extra_ds, "R2: 交集 vs 多出细胞按供体 x 分期分布", "R2_extra115_donor_stage.csv")
  }

  # R1: 两条管线对比 ETS2 及五基因方向
  eval_gse104782_pipelines <- function(bcs, tag) {
    sub_m <- raw_mat[, bcs, drop = FALSE]
    sub_d <- meta_104 %>% filter(barcode %in% bcs)
    lib <- colSums(sub_m)
    norm_log1p <- log1p(sweep(sub_m[genes5, , drop = FALSE], 2, lib, "/") * 1e4)

    idx_E <- which(sub_d$region == "Early")
    idx_L <- which(sub_d$region == "Late")
    donors <- sort(unique(sub_d$donor))

    lapply(genes5, function(g) {
      tt_cell <- t.test(norm_log1p[g, idx_L], norm_log1p[g, idx_E])
      wt_cell <- wilcox.test(norm_log1p[g, idx_L], norm_log1p[g, idx_E])
      cpm_E <- mean(1e6 * sub_m[g, idx_E] / lib[idx_E])
      cpm_L <- mean(1e6 * sub_m[g, idx_L] / lib[idx_L])

      d_diffs <- sapply(donors, function(dn) {
        cE <- which(sub_d$donor == dn & sub_d$region == "Early")
        cL <- which(sub_d$donor == dn & sub_d$region == "Late")
        if (length(cE) == 0 || length(cL) == 0) return(NA_real_)
        log2(1e6 * sum(sub_m[g, cL]) / sum(lib[cL]) + 1) - log2(1e6 * sum(sub_m[g, cE]) / sum(lib[cE]) + 1)
      })
      d_diffs <- d_diffs[!is.na(d_diffs)]
      tt_pb <- t.test(d_diffs)

      tibble(
        Cell_Set = tag, Gene = g,
        n_Early = length(idx_E), n_Late = length(idx_L),
        CellPool_Diff_log1p = mean(norm_log1p[g, idx_L]) - mean(norm_log1p[g, idx_E]),
        CellPool_log2FC_meanCPM = log2(cpm_L + 1) - log2(cpm_E + 1),
        CellPool_t_P = tt_cell$p.value,
        CellPool_Wilcox_P = wt_cell$p.value,
        DonorPaired_log2FC = mean(d_diffs),
        DonorPaired_CI_lo = tt_pb$conf.int[1],
        DonorPaired_CI_hi = tt_pb$conf.int[2],
        DonorPaired_P = tt_pb$p.value,
        Donors_Down = sum(d_diffs < 0)
      )
    }) %>% bind_rows()
  }

  r1_table <- eval_gse104782_pipelines(meta_104$barcode[meta_104$pass_500], "Manuscript_1579_cells")
  if (!is.null(bcs_1464)) {
    r1_table <- bind_rows(
      eval_gse104782_pipelines(bcs_1464, "Ji2019_1464_cells"),
      r1_table
    )
  }
  wdf(r1_table, "R1: ETS2 及五基因方向对比 (单细胞池化 vs 供体配对 Pseudobulk)", "R1_ETS2_direction_audit.csv")

  ets2_by_donor <- lapply(sort(unique(meta_104$donor)), function(dn) {
    sub_d <- meta_104 %>% filter(pass_500, donor == dn)
    cE <- sub_d$barcode[sub_d$region == "Early"]
    cL <- sub_d$barcode[sub_d$region == "Late"]
    lib <- colSums(raw_mat[, c(cE, cL), drop = FALSE])
    norm_e <- log1p(raw_mat["ETS2", c(cE, cL)] / lib * 1e4)
    tibble(
      Donor = dn,
      n_Early = length(cE), n_Late = length(cL),
      CellMean_Early = mean(norm_e[cE]), CellMean_Late = mean(norm_e[cL]),
      PB_log2CPM_Early = log2(1e6 * sum(raw_mat["ETS2", cE]) / sum(lib[cE]) + 1),
      PB_log2CPM_Late  = log2(1e6 * sum(raw_mat["ETS2", cL]) / sum(lib[cL]) + 1),
      PB_log2FC = PB_log2CPM_Late - PB_log2CPM_Early
    )
  }) %>% bind_rows()
  wdf(ets2_by_donor, "R1 补充: ETS2 逐供体细胞数与表达明细", "R1_ETS2_per_donor_detail.csv")
}, error = function(e) wlog("[R1 & R2 异常]: ", conditionMessage(e)))

# ==============================================================================
# R3, R10, R11: GSE114007 — 残差 Score 统一、无泄漏 Nested CV-AUC、年龄明细
# ==============================================================================
tryCatch({
  wlog("\n==================== [R3, R10, R11] GSE114007 审计 ====================")

  if (file.exists("output/tables/T3b_Bulk_and_Synovium_scores_AUC_Revised.csv")) {
    wdf(read.csv("output/tables/T3b_Bulk_and_Synovium_scores_AUC_Revised.csv"), "现有表 T3b_Bulk_and_Synovium_scores_AUC_Revised.csv")
  }
  if (file.exists("output/tables/T4b_GSE114007_Confounding_Audit_AUC.csv")) {
    wdf(read.csv("output/tables/T4b_GSE114007_Confounding_Audit_AUC.csv"), "现有表 T4b_GSE114007_Confounding_Audit_AUC.csv")
  }
  if (file.exists("output/supp/S5a_GSE114007_age_overlap_45_60.csv")) {
    wdf(read.csv("output/supp/S5a_GSE114007_age_overlap_45_60.csv"), "现有表 S5a_GSE114007_age_overlap_45_60.csv")
  }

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

  ph_all <- bind_rows(
    parse_geo_114007("data/GSE114007-GPL11154_series_matrix.txt.gz", "GPL11154"),
    parse_geo_114007("data/GSE114007-GPL18573_series_matrix.txt.gz", "GPL18573")
  )
  wdf(ph_all, "R11: GSE114007 全部 38 样本 GEO 元数据原始提取", "R11_GSE114007_raw_pheno.csv")

  norm_cnt <- read.table(gzfile("data/GSE114007_normal_normalized.counts.txt.gz"), header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
  oa_cnt   <- read.table(gzfile("data/GSE114007_OA_normalized.counts.txt.gz"), header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)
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
  if (length(sample_ids) == 38) {
    ph_clean <- ph_clean %>% filter(title %in% sample_ids) %>% arrange(match(title, sample_ids))
    expr114 <- expr114[, ph_clean$title, drop = FALSE]

    r11_summary <- ph_clean %>%
      group_by(status) %>%
      summarise(n = n(), mean_age = mean(age), sd_age = sd(age), median_age = median(age), min_age = min(age), max_age = max(age), .groups = "drop")
    wdf(r11_summary, "R11: GSE114007 对照组 vs OA 组精确年龄统计", "R11_GSE114007_age_summary.csv")

    raw_z5 <- rowMeans(scale(t(expr114[genes5, ])))
    ph_clean$raw_5gene_z <- raw_z5
    r11_sub45_60 <- ph_clean %>%
      filter(age >= 45 & age <= 60) %>%
      select(gsm, title, status, age, sex, platform, raw_5gene_z) %>%
      arrange(age, status)
    wdf(r11_sub45_60, "R11: GSE114007 年龄 45-60 岁重叠亚组逐样本明细", "R11_GSE114007_age45_60_samples.csv")

    # R3: 残差化 Score 两种计算口径精确核对
    resid_mat <- sapply(genes5, function(g) {
      y <- as.numeric(expr114[g, ])
      resid(lm(y ~ age + sex + platform, data = ph_clean))
    })
    sc_resid_z <- rowMeans(scale(resid_mat))
    sc_raw_resid <- resid(lm(raw_z5 ~ age + sex + platform, data = ph_clean))
    sc_raw_resid_z <- as.numeric(scale(sc_raw_resid))

    calc_r3_row <- function(sc, label) {
      x1 <- sc[ph_clean$status_bin == 1]
      x0 <- sc[ph_clean$status_bin == 0]
      tw <- t.test(x1, x0)
      ts <- t.test(x1, x0, var.equal = TRUE)
      s_pool <- sqrt(((length(x1) - 1) * var(x1) + (length(x0) - 1) * var(x0)) / (length(x1) + length(x0) - 2))
      cohen_d <- (mean(x1) - mean(x0)) / s_pool
      auc_emp <- mean(outer(x1, x0, "<")) + 0.5 * mean(outer(x1, x0, "=="))
      tibble(
        Method = label,
        Mean_OA = mean(x1), Mean_Normal = mean(x0),
        Delta_OA_minus_Normal = mean(x1) - mean(x0),
        Welch_CI_lo = tw$conf.int[1], Welch_CI_hi = tw$conf.int[2], Welch_P = tw$p.value,
        Student_CI_lo = ts$conf.int[1], Student_CI_hi = ts$conf.int[2], Student_P = ts$p.value,
        Cohens_d = cohen_d,
        Empirical_AUC = auc_emp
      )
    }
    r3_audit <- bind_rows(
      calc_r3_row(sc_resid_z, "1_Mean_of_ZScored_Gene_Residuals"),
      calc_r3_row(sc_raw_resid, "2_Unscaled_Residual_of_Raw_Module_Z"),
      calc_r3_row(sc_raw_resid_z, "3_ZScored_Residual_of_Raw_Module_Z")
    )
    wdf(r3_audit, "R3: GSE114007 残差化 Score 均值差 / CI / P / Cohen's d / AUC 统一审计", "R3_GSE114007_residual_score_audit.csv")

    # R10: 严格无信息泄漏 Nested 100x 5-Fold CV-AUC
    set.seed(202604)
    n_rep <- 100
    K <- 5
    idx1 <- which(ph_clean$status_bin == 1)
    idx0 <- which(ph_clean$status_bin == 0)

    cv_cov <- numeric(n_rep)
    cv_mod_unweighted <- numeric(n_rep)
    cv_mod_logit <- numeric(n_rep)

    for (r in seq_len(n_rep)) {
      f1 <- sample(rep(1:K, length.out = length(idx1)))
      f0 <- sample(rep(1:K, length.out = length(idx0)))
      fid <- integer(nrow(ph_clean))
      fid[idx1] <- f1
      fid[idx0] <- f0

      oof_cov <- numeric(nrow(ph_clean))
      oof_mod <- numeric(nrow(ph_clean))
      oof_lgt <- numeric(nrow(ph_clean))

      for (k in seq_len(K)) {
        tr <- which(fid != k)
        te <- which(fid == k)

        m_cov <- glm(status_bin ~ age + sex + platform, data = ph_clean[tr, ], family = binomial())
        oof_cov[te] <- predict(m_cov, newdata = ph_clean[te, ], type = "response")

        tr_z <- matrix(NA_real_, nrow = length(tr), ncol = 5)
        te_z <- matrix(NA_real_, nrow = length(te), ncol = 5)
        for (j in seq_along(genes5)) {
          y <- as.numeric(expr114[genes5[j], ])
          mg <- lm(y[tr] ~ age + sex + platform, data = ph_clean[tr, ])
          r_tr <- y[tr] - predict(mg, newdata = ph_clean[tr, ])
          r_te <- y[te] - predict(mg, newdata = ph_clean[te, ])
          tr_z[, j] <- (r_tr - mean(r_tr)) / sd(r_tr)
          te_z[, j] <- (r_te - mean(r_tr)) / sd(r_tr)
        }
        sc_tr <- rowMeans(tr_z)
        sc_te <- rowMeans(te_z)
        oof_mod[te] <- -sc_te

        m_lgt <- glm(status_bin ~ sc_tr, data = data.frame(status_bin = ph_clean$status_bin[tr], sc_tr = sc_tr), family = binomial())
        oof_lgt[te] <- predict(m_lgt, newdata = data.frame(sc_tr = sc_te), type = "response")
      }
      cv_cov[r] <- mean(outer(oof_cov[idx1], oof_cov[idx0], ">")) + 0.5 * mean(outer(oof_cov[idx1], oof_cov[idx0], "=="))
      cv_mod_unweighted[r] <- mean(outer(oof_mod[idx1], oof_mod[idx0], ">")) + 0.5 * mean(outer(oof_mod[idx1], oof_mod[idx0], "=="))
      cv_mod_logit[r] <- mean(outer(oof_lgt[idx1], oof_lgt[idx0], ">")) + 0.5 * mean(outer(oof_lgt[idx1], oof_lgt[idx0], "=="))
    }

    r10_audit <- tibble(
      Model_Specification = c(
        "Covariates_Only (age + sex + platform, in-fold)",
        "Strict_InFold_Residualized_5Gene_Score (direct score)",
        "Strict_InFold_Residualized_5Gene_Score (logistic fit)"
      ),
      Mean_CV_AUC = c(mean(cv_cov), mean(cv_mod_unweighted), mean(cv_mod_logit)),
      SD_CV_AUC   = c(sd(cv_cov), sd(cv_mod_unweighted), sd(cv_mod_logit)),
      CI95_lo     = c(quantile(cv_cov, 0.025), quantile(cv_mod_unweighted, 0.025), quantile(cv_mod_logit, 0.025)),
      CI95_hi     = c(quantile(cv_cov, 0.975), quantile(cv_mod_unweighted, 0.975), quantile(cv_mod_logit, 0.975))
    )
    wdf(r10_audit, "R10: GSE114007 严格无信息泄漏 Nested 100x 5-Fold CV-AUC", "R10_GSE114007_nested_CV_AUC.csv")
  }
}, error = function(e) wlog("[R3/R10/R11 异常]: ", conditionMessage(e)))

# ==============================================================================
# R4: DPT 轨迹 10 个供体的精确 P 值
# ==============================================================================
tryCatch({
  wlog("\n==================== [R4] DPT 轨迹精确 P 值 ====================")
  s2a <- read.csv("output/supp/S2a_GSE104782_DPT_per_donor.csv")
  wdf(s2a, "R4: S2a 逐供体 DPT Spearman rho 原始表")
  if (file.exists("output/tables/T2d_GSE104782_DPT_no5_summary.csv")) {
    wdf(read.csv("output/tables/T2d_GSE104782_DPT_no5_summary.csv"), "R4: T2d_GSE104782_DPT_no5_summary.csv")
  }
  rho_cols <- grep("rho|spearman|cor", colnames(s2a), value = TRUE, ignore.case = TRUE)
  r4_list <- lapply(rho_cols, function(rc) {
    v <- as.numeric(s2a[[rc]])
    v <- v[!is.na(v)]
    tt <- t.test(v, mu = 0)
    wt <- wilcox.test(v, mu = 0, exact = TRUE)
    tibble(
      Column = rc, n = length(v),
      Mean_rho = mean(v), SD = sd(v), Median_rho = median(v),
      Min_rho = min(v), Max_rho = max(v),
      t_stat = unname(tt$statistic), CI_lo = tt$conf.int[1], CI_hi = tt$conf.int[2],
      P_one_sample_t = tt$p.value,
      Wilcoxon_V = unname(wt$statistic), P_Wilcoxon = wt$p.value
    )
  }) %>% bind_rows()
  wdf(r4_list, "R4: DPT_no5 10 名供体精确 t 检验与 Wilcoxon P 值汇总", "R4_DPT_exact_P_audit.csv")
}, error = function(e) wlog("[R4 异常]: ", conditionMessage(e)))

# ==============================================================================
# R5 & R6: Kitagawa 逐供体明细、缺失 subcluster 两种口径、敏感性 & CR2 全量 35 行
# ==============================================================================
tryCatch({
  wlog("\n==================== [R5 & R6] Kitagawa 逐供体/敏感性 & CR2 全量表 ====================")
  if (file.exists("output/supp/S3d_Kitagawa_Exact_Decomposition.csv")) {
    s3d <- read.csv("output/supp/S3d_Kitagawa_Exact_Decomposition.csv")
    wdf(s3d, "R5: S3d_Kitagawa_Exact_Decomposition.csv (逐供体明细)", "R5_Kitagawa_per_donor.csv")
  }
  if (file.exists("output/supp/S3e_Kitagawa_Sensitivity_Bootstrap_10k.csv")) {
    s3e <- read.csv("output/supp/S3e_Kitagawa_Sensitivity_Bootstrap_10k.csv")
    wdf(s3e, "R5: S3e_Kitagawa_Sensitivity_Bootstrap_10k.csv")
  }

  # 独立队列 GSE152805 (n = 3 对同膝 MT vs oLT) 做 Kitagawa 分解复现
  read_10x_dir <- function(dpath, prefix) {
    mat <- readMM(file.path(dpath, "matrix.mtx.gz"))
    bc  <- readLines(gzfile(file.path(dpath, "barcodes.tsv.gz")))
    ft  <- read.table(gzfile(file.path(dpath, "features.tsv.gz")), sep = "\t", header = FALSE, stringsAsFactors = FALSE)
    rownames(mat) <- make.unique(ft[, 2])
    colnames(mat) <- paste0(prefix, "_", bc)
    mat
  }
  g152_dirs <- list(
    MT_113 = "data/gse152805/d_OA_MT_113", oLT_113 = "data/gse152805/d_OA_oLT_113",
    MT_116 = "data/gse152805/d_OA_MT_116", oLT_116 = "data/gse152805/d_OA_oLT_116",
    MT_118 = "data/gse152805/d_OA_MT_118", oLT_118 = "data/gse152805/d_OA_oLT_118"
  )
  if (all(sapply(g152_dirs, dir.exists))) {
    mats152 <- mapply(read_10x_dir, g152_dirs, names(g152_dirs), SIMPLIFY = FALSE)
    mat152 <- do.call(cbind, mats152)
    keep152 <- colSums(mat152 > 0) >= 500
    mat152 <- mat152[, keep152]
    lib152 <- colSums(mat152)
    norm152 <- log1p(sweep(mat152, 2, lib152, "/") * 1e4)
    meta152 <- tibble(
      cell = colnames(mat152),
      donor = sub(".*_([0-9]+)_.*", "\\1", cell),
      region = ifelse(grepl("^MT_", cell), "Late_MT", "Early_oLT")
    )
    mod152 <- numeric(nrow(meta152))
    for (dn in unique(meta152$donor)) {
      idx <- which(meta152$donor == dn)
      zsub <- scale(t(as.matrix(norm152[genes5, idx, drop = FALSE])))
      mod152[idx] <- rowMeans(zsub, na.rm = TRUE)
    }
    meta152$mod_z <- mod152
    markers_list <- list(
      HomC = c("JUN", "FOS", "HES1", "HSPA1A", "DDIT3"),
      EC = c("COL2A1", "ACAN", "CYTL1", "FRZB", "SOX9"),
      RegC = c("CHI3L1", "CHI3L2", "CRTAC1"),
      ProC = c("BMP2", "TF", "P3H2"),
      preHTC = c("TGFBI", "COL10A1", "IBSP"),
      HTC = c("COL10A1", "RUNX2", "MMP13", "SPP1"),
      FC = c("COL1A1", "COL1A2", "PRG4", "VCAN")
    )
    mk_scores <- sapply(markers_list, function(gset) {
      gs <- intersect(gset, rownames(norm152))
      colMeans(as.matrix(norm152[gs, , drop = FALSE]))
    })
    meta152$cluster <- colnames(mk_scores)[max.col(mk_scores, ties.method = "first")]

    kit152 <- lapply(sort(unique(meta152$donor)), function(dn) {
      sub <- meta152 %>% filter(donor == dn)
      cl_all <- sort(unique(meta152$cluster))
      nE <- sum(sub$region == "Early_oLT"); nL <- sum(sub$region == "Late_MT")
      pE <- sapply(cl_all, function(k) sum(sub$region == "Early_oLT" & sub$cluster == k) / nE)
      pL <- sapply(cl_all, function(k) sum(sub$region == "Late_MT"   & sub$cluster == k) / nL)
      YE <- sapply(cl_all, function(k) { v <- sub$mod_z[sub$region == "Early_oLT" & sub$cluster == k]; if (length(v) == 0) 0 else mean(v) })
      YL <- sapply(cl_all, function(k) { v <- sub$mod_z[sub$region == "Late_MT"   & sub$cluster == k]; if (length(v) == 0) 0 else mean(v) })
      d_tot <- sum(pL * YL) - sum(pE * YE)
      d_cmp <- sum(0.5 * (YE + YL) * (pL - pE))
      d_wth <- sum(0.5 * (pE + pL) * (YL - YE))
      tibble(Donor = dn, n_oLT = nE, n_MT = nL, Delta_total = d_tot, Delta_comp = d_cmp, Delta_within = d_wth,
             Pct_comp = 100 * d_cmp / d_tot, Pct_within = 100 * d_wth / d_tot)
    }) %>% bind_rows()
    wdf(kit152, "R5 敏感性: 独立单细胞队列 GSE152805 (n=3 对同膝) Kitagawa 分解复现", "R5_GSE152805_Kitagawa_replication.csv")
  }

  # R6: CR2 全部 35 行完整输出
  if (file.exists("output/supp/S3b_State_restricted_CR2_Poisson_Revised.csv")) {
    s3b_rev <- read.csv("output/supp/S3b_State_restricted_CR2_Poisson_Revised.csv")
    wdf(s3b_rev, paste0("R6: CR2 亚群 Poisson 回归全量结果 (共 ", nrow(s3b_rev), " 行)"), "R6_CR2_all_35_strata.csv")
  }
}, error = function(e) wlog("[R5 & R6 异常]: ", conditionMessage(e)))

# ==============================================================================
# R7: GSE57218 (RAAK 33 对) 五基因全量 + 5-gene score + 膝(11对) vs 髋(22对)分层
# ==============================================================================
tryCatch({
  wlog("\n==================== [R7] GSE57218 (RAAK 33 对) 五基因与关节部位分层 ====================")
  if (file.exists("output/supp/S4_GSE57218_RAAK_mixed_joint.csv")) {
    wdf(read.csv("output/supp/S4_GSE57218_RAAK_mixed_joint.csv"), "R7: 现有表 S4_GSE57218_RAAK_mixed_joint.csv")
  }

  lines57 <- readLines(gzfile("data_cache/GSE57218_series_matrix.txt.gz"), warn = FALSE)
  get_f57 <- function(prefix) {
    idx <- grep(paste0("^", prefix), lines57)
    lapply(idx, function(i) gsub('^"|"$', "", strsplit(lines57[i], "\t")[[1]][-1]))
  }
  gsm57 <- get_f57("!Sample_geo_accession")[[1]]
  tit57 <- get_f57("!Sample_title")[[1]]
  chr57 <- get_f57("!Sample_characteristics_ch1")
  ph57 <- tibble(gsm = gsm57, title = tit57)
  for (k in seq_along(chr57)) ph57[[paste0("c", k)]] <- chr57[[k]]
  wdf(head(ph57, 4), "GSE57218 元数据前4行")

  ph57 <- ph57 %>%
    rowwise() %>%
    mutate(
      all_c = paste(c_across(starts_with("c")), collapse = " | "),
      joint = case_when(
        grepl("knee", all_c, ignore.case = TRUE) | grepl("knee", title, ignore.case = TRUE) ~ "Knee",
        grepl("hip",  all_c, ignore.case = TRUE) | grepl("hip",  title, ignore.case = TRUE) ~ "Hip",
        TRUE ~ "Unknown"
      ),
      status = ifelse(grepl("OA|lesion|affected|degenerat", all_c, ignore.case = TRUE) & !grepl("preserved|normal|healthy|non-OA", all_c, ignore.case = TRUE),
                      "OA", "Preserved"),
      pair_id = sub(".*?(?:pair|patient|donor|individual|subject|RAAK)[: _-]*([A-Za-z0-9]+).*", "\\1", all_c, ignore.case = TRUE)
    ) %>%
    ungroup()

  beg57 <- grep("^!series_matrix_table_begin", lines57)
  end57 <- grep("^!series_matrix_table_end", lines57)
  expr57_df <- read.table(text = lines57[(beg57 + 1):(end57 - 1)], header = TRUE, sep = "\t", row.names = 1, check.names = FALSE)

  gpl_path <- if (file.exists("data_cache/GPL6947.annot.gz")) "data_cache/GPL6947.annot.gz" else "data/GPL6947.annot.gz"
  gpl_lines <- readLines(gzfile(gpl_path), warn = FALSE)
  gpl_beg <- grep("^!platform_table_begin", gpl_lines)
  gpl_end <- grep("^!platform_table_end", gpl_lines)
  gpl_df <- read.table(text = gpl_lines[(gpl_beg + 1):(gpl_end - 1)], header = TRUE, sep = "\t", quote = "", comment.char = "", check.names = FALSE)
  sym_col <- grep("^Gene symbol$|^Symbol$", colnames(gpl_df), value = TRUE, ignore.case = TRUE)[1]
  probe_map <- gpl_df %>%
    select(ID = 1, Symbol = all_of(sym_col)) %>%
    filter(Symbol %in% genes5)

  gene_mat57 <- sapply(genes5, function(g) {
    pids <- intersect(probe_map$ID[probe_map$Symbol == g], rownames(expr57_df))
    if (length(pids) == 1) as.numeric(expr57_df[pids, ]) else colMeans(as.matrix(expr57_df[pids, , drop = FALSE]), na.rm = TRUE)
  })
  rownames(gene_mat57) <- colnames(expr57_df)

  ph57_paired <- ph57 %>%
    bind_cols(as_tibble(gene_mat57[ph57$gsm, ])) %>%
    group_by(pair_id) %>%
    filter(n() == 2, n_distinct(status) == 2) %>%
    ungroup()

  wlog("R7: 识别到完整配对样本数 = ", nrow(ph57_paired), " (", nrow(ph57_paired)/2, " 对)")
  if (nrow(ph57_paired) >= 40) {
    oa57 <- ph57_paired %>% filter(status == "OA") %>% arrange(pair_id)
    pr57 <- ph57_paired %>% filter(status == "Preserved") %>% arrange(pair_id)
    diff57 <- tibble(pair_id = oa57$pair_id, joint = oa57$joint)
    for (g in genes5) diff57[[g]] <- oa57[[g]] - pr57[[g]]
    z_all57 <- scale(gene_mat57[ph57_paired$gsm, genes5])
    sc57 <- rowMeans(z_all57)
    names(sc57) <- ph57_paired$gsm
    diff57$Module_5Gene_Z <- sc57[oa57$gsm] - sc57[pr57$gsm]

    run_raak_tab <- function(df_sub, sname) {
      feats <- c(genes5, "Module_5Gene_Z")
      out <- lapply(feats, function(ft) {
        d <- df_sub[[ft]]
        tt <- t.test(d, mu = 0)
        wt <- suppressWarnings(wilcox.test(d, mu = 0))
        tibble(
          Stratum = sname, Feature = ft, n_pairs = length(d),
          Mean_Diff = mean(d), CI_lo = tt$conf.int[1], CI_hi = tt$conf.int[2],
          P_paired_t = tt$p.value, P_Wilcoxon = wt$p.value,
          n_down = sum(d < 0)
        )
      }) %>% bind_rows()
      out$q_BH_5genes <- NA_real_
      out$q_BH_5genes[1:5] <- p.adjust(out$P_paired_t[1:5], method = "BH")
      out
    }

    r7_full <- bind_rows(
      run_raak_tab(diff57, paste0("All_RAAK_", nrow(diff57), "_pairs")),
      run_raak_tab(diff57 %>% filter(joint == "Knee"), paste0("Knee_", sum(diff57$joint == "Knee"), "_pairs")),
      run_raak_tab(diff57 %>% filter(joint == "Hip"),  paste0("Hip_",  sum(diff57$joint == "Hip"),  "_pairs"))
    )
    if (sum(diff57$joint == "Knee") >= 3 && sum(diff57$joint == "Hip") >= 3) {
      r7_kh_test <- lapply(c(genes5, "Module_5Gene_Z"), function(ft) {
        dk <- diff57 %>% filter(joint == "Knee") %>% pull(all_of(ft))
        dh <- diff57 %>% filter(joint == "Hip")  %>% pull(all_of(ft))
        tt <- t.test(dk, dh)
        tibble(Stratum = "Knee_vs_Hip_Diff", Feature = ft, n_pairs = length(dk) + length(dh),
               Mean_Diff = mean(dk) - mean(dh), CI_lo = tt$conf.int[1], CI_hi = tt$conf.int[2],
               P_paired_t = tt$p.value, P_Wilcoxon = NA_real_, n_down = NA_integer_, q_BH_5genes = NA_real_)
      }) %>% bind_rows()
      r7_full <- bind_rows(r7_full, r7_kh_test)
    }
    wdf(r7_full, "R7: GSE57218 五基因 + 5-Gene Score + 膝 vs 髋分层完整结果", "R7_GSE57218_full_strata.csv")
  }
}, error = function(e) wlog("[R7 异常]: ", conditionMessage(e)))

# ==============================================================================
# R8: Katsoula et al. 2024 (data/katsoula/*.xlsx) 全部补充表五基因抽取
# ==============================================================================
tryCatch({
  wlog("\n==================== [R8] Katsoula et al. 2024 补充表核验 ====================")
  if (requireNamespace("readxl", quietly = TRUE)) {
    kat_files <- list.files("data/katsoula", pattern = "\\.xlsx$", full.names = TRUE)
    for (kf in kat_files) {
      shs <- readxl::excel_sheets(kf)
      for (sh in shs) {
        dat <- suppressMessages(readxl::read_excel(kf, sheet = sh))
        if (nrow(dat) == 0 || ncol(dat) == 0) next
        match_rows <- rep(FALSE, nrow(dat))
        for (col_i in seq_len(ncol(dat))) {
          if (is.character(dat[[col_i]])) {
            match_rows <- match_rows | (trimws(dat[[col_i]]) %in% genes5)
          }
        }
        if (any(match_rows)) {
          sub_k <- dat[match_rows, , drop = FALSE]
          sub_k <- cbind(Source_File = basename(kf), Sheet = sh, sub_k)
          wdf(sub_k, paste0("R8 命中: ", basename(kf), " [Sheet: ", sh, "]"))
        }
      }
    }
  } else {
    wlog("提示: 未安装 readxl 包，请运行 install.packages('readxl') 后重跑 R8 段。")
  }
}, error = function(e) wlog("[R8 异常]: ", conditionMessage(e)))

# ==============================================================================
# R9: GSE152805 (n = 3 对同膝) 配对 t 检验 CI 与 P 统一核对
# ==============================================================================
tryCatch({
  wlog("\n==================== [R9] GSE152805 (n = 3 对同膝) 精确配对 t 检验 ====================")
  t3c <- read.csv("output/tables/T3c_GSE152805_same_knee_n3.csv")
  wdf(t3c, "R9: 现有表 T3c_GSE152805_same_knee_n3.csv")

  num_cols <- names(t3c)[sapply(t3c, is.numeric)]
  if (nrow(t3c) == 3 && length(num_cols) > 0) {
    r9_checks <- lapply(num_cols, function(nc) {
      v <- t3c[[nc]]
      if (all(is.na(v)) || sd(v) == 0) return(NULL)
      tt <- t.test(v, mu = 0)
      tibble(
        Column = nc, n = 3,
        Mean_Delta = mean(v), SD = sd(v),
        Exact_CI_lo = tt$conf.int[1], Exact_CI_hi = tt$conf.int[2],
        t_stat = unname(tt$statistic), df = 2,
        Exact_P_two_sided = tt$p.value
      )
    }) %>% bind_rows()
    wdf(r9_checks, "R9: GSE152805 (df = 2) 精确 CI 与双尾 P 值重算", "R9_GSE152805_exact_paired_t.csv")
  }
}, error = function(e) wlog("[R9 异常]: ", conditionMessage(e)))

wlog("\n======================================================================")
wlog("R1 - R11 全部核验完成! 文件保存于: ", normalizePath(out_dir))
wlog("======================================================================")

close(con)
cat("\n已完成! 请将弹窗文件夹中的 ALL_R1_R11_MERGED.txt 上传给我。\n")
browseURL(normalizePath(out_dir))
