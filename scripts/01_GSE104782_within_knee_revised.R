
source("00_setup_and_config.R")

suppressPackageStartupMessages({
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(clubSandwich)
  library(boot)
})

has_ucell   <- requireNamespace("UCell", quietly = TRUE)
has_destiny <- requireNamespace("destiny", quietly = TRUE)

cat("[01] Reading GSE104782 UMI matrix...\n")
df_raw <- read.delim(PATHS$gse104782_counts, check.names = FALSE)
genes  <- as.character(df_raw[[1]])
mat    <- as.matrix(df_raw[, -1, drop = FALSE])
keep_g <- !is.na(genes) & genes != "" & !duplicated(genes)
mat    <- mat[keep_g, , drop = FALSE]
rownames(mat) <- genes[keep_g]
counts_raw <- as(mat, "dgCMatrix")
rm(df_raw, mat); gc(verbose = FALSE)

cell_ids <- colnames(counts_raw)
meta_raw <- data.frame(
  cell_id   = cell_ids,
  donor     = sub("_.*$", "", cell_ids),
  stage     = sub("^[^_]+_(S[0-4])\\..*$", "\\1", cell_ids),
  n_genes   = Matrix::colSums(counts_raw > 0),
  lib_size  = Matrix::colSums(counts_raw),
  row.names = cell_ids
)

keep_500 <- meta_raw$n_genes >= 500
counts   <- counts_raw[, keep_500, drop = FALSE]
meta     <- meta_raw[keep_500, , drop = FALSE]

meta$region <- dplyr::case_when(
  meta$stage %in% c("S0", "S1") ~ "Early",
  meta$stage %in% c("S3", "S4") ~ "Late",
  TRUE ~ "Mid"
)
meta$stage_num <- as.numeric(gsub("^S", "", meta$stage))

lib_vec  <- Matrix::colSums(counts)
norm_mat <- log1p(t(t(counts) / lib_vec) * 1e4)

gene_vars <- apply(norm_mat, 1, var)
hvg_all   <- names(sort(gene_vars, decreasing = TRUE))[1:min(2000, nrow(norm_mat))]
pca_all   <- prcomp(scale(t(as.matrix(norm_mat[hvg_all, ]))), center = FALSE, scale. = FALSE, rank. = 20)
set.seed(2026)
km7 <- kmeans(pca_all$x[, 1:20], centers = 7, nstart = 25, iter.max = 100)

marker_sets <- list(
  HomC   = intersect(c("JUN", "FOS", "HES1", "HSPA1A", "DDIT3"), rownames(norm_mat)),
  EC     = intersect(c("COL2A1", "ACAN", "CYTL1", "FRZB", "SOX9"), rownames(norm_mat)),
  RegC   = intersect(c("CHI3L1", "CHI3L2", "CRTAC1"), rownames(norm_mat)),
  ProC   = intersect(c("BMP2", "TF", "P3H2"), rownames(norm_mat)),
  preHTC = intersect(c("TGFBI", "COL10A1", "IBSP"), rownames(norm_mat)),
  HTC    = intersect(c("COL10A1", "RUNX2", "MMP13", "SPP1"), rownames(norm_mat)),
  FC     = intersect(c("COL1A1", "COL1A2", "PRG4", "VCAN"), rownames(norm_mat))
)
cl_scores <- sapply(marker_sets, function(ms) {
  tapply(colMeans(as.matrix(norm_mat[ms, , drop = FALSE])), km7$cluster, mean)
})
cl_names <- rep(NA_character_, 7)
sc_copy  <- cl_scores
for (k in 1:7) {
  idx <- which(sc_copy == max(sc_copy, na.rm = TRUE), arr.ind = TRUE)[1, ]
  cl_names[idx[1]] <- colnames(sc_copy)[idx[2]]
  sc_copy[idx[1], ] <- -Inf
  sc_copy[, idx[2]] <- -Inf
}
meta$cluster_k7 <- cl_names[km7$cluster]

# 1. Donor-level 配对 Pseudobulk 差异表达 (n = 10 患者)
pb_cells <- meta %>% filter(region %in% c("Early", "Late"))
donors   <- sort(unique(pb_cells$donor))

pb_mat <- matrix(NA_real_, nrow = nrow(counts), ncol = length(donors) * 2,
                 dimnames = list(rownames(counts),
                                 as.vector(outer(donors, c("Early", "Late"), paste, sep = "_"))))

for (dn in donors) {
  for (rg in c("Early", "Late")) {
    idx <- rownames(pb_cells)[pb_cells$donor == dn & pb_cells$region == rg]
    if (length(idx) > 0) {
      s <- Matrix::rowSums(counts[, idx, drop = FALSE])
      pb_mat[, paste(dn, rg, sep = "_")] <- log2(s / sum(s) * 1e6 + 1)
    }
  }
}

pb_res <- bind_rows(lapply(GENES5, function(g) {
  paired_summary(pb_mat[g, paste0(donors, "_Late")],
                 pb_mat[g, paste0(donors, "_Early")], label = g)
}))
pb_res$q_bh <- p.adjust(pb_res$p_ttest, method = "BH")

# 2. 四种模块评分定义对比
expr5 <- as.matrix(norm_mat[GENES5, , drop = FALSE])

score_within_donor <- rep(NA_real_, ncol(expr5)); names(score_within_donor) <- colnames(expr5)
for (dn in unique(meta$donor)) {
  idx <- rownames(meta)[meta$donor == dn]
  z_m <- t(apply(expr5[, idx, drop = FALSE], 1, function(v) {
    s <- sd(v); if (is.na(s) || s == 0) rep(0, length(v)) else (v - mean(v)) / s
  }))
  score_within_donor[idx] <- colMeans(z_m, na.rm = TRUE)
}

score_balanced_ref <- rep(NA_real_, ncol(expr5)); names(score_balanced_ref) <- colnames(expr5)
for (dn in unique(meta$donor)) {
  idx_all   <- rownames(meta)[meta$donor == dn]
  idx_early <- rownames(meta)[meta$donor == dn & meta$region == "Early"]
  idx_late  <- rownames(meta)[meta$donor == dn & meta$region == "Late"]
  if (length(idx_early) >= 2 && length(idx_late) >= 2) {
    m_e <- rowMeans(expr5[, idx_early, drop = FALSE])
    m_l <- rowMeans(expr5[, idx_late,  drop = FALSE])
    v_e <- apply(expr5[, idx_early, drop = FALSE], 1, var)
    v_l <- apply(expr5[, idx_late,  drop = FALSE], 1, var)
    mu_bal <- 0.5 * (m_e + m_l)
    sd_bal <- sqrt(0.5 * (v_e + v_l) + 0.25 * (m_e - m_l)^2)
    sd_bal[sd_bal == 0 | is.na(sd_bal)] <- 1
    score_balanced_ref[idx_all] <- colMeans((expr5[, idx_all, drop = FALSE] - mu_bal) / sd_bal, na.rm = TRUE)
  }
}

if (has_ucell) {
  uc_out <- UCell::ScoreSignatures_UCell(norm_mat, features = list(Sig5 = GENES5), maxRank = 1500)
  score_rank <- as.numeric(uc_out[, "Sig5_UCell"]); names(score_rank) <- rownames(uc_out)
} else {
  score_rank <- score_rank_ucell_exact(norm_mat, GENES5, maxRank = 1500)
}

score_global_orig <- colMeans(t(apply(expr5, 1, function(v) (v - mean(v)) / sd(v))), na.rm = TRUE)

meta$score_within_donor <- score_within_donor[rownames(meta)]
meta$score_balanced_ref <- score_balanced_ref[rownames(meta)]
meta$score_rank_ucell   <- score_rank[rownames(meta)]
meta$score_global_orig  <- score_global_orig[rownames(meta)]

score_cols <- c(
  "Primary_WithinDonor_Z"  = "score_within_donor",
  "Primary_BalancedRef_Z"  = "score_balanced_ref",
  "Primary_Rank_UCell"     = "score_rank_ucell",
  "Sens_Global_Z_Original" = "score_global_orig"
)

donor_score_tbl <- meta %>%
  filter(region %in% c("Early", "Late")) %>%
  group_by(donor, region) %>%
  summarise(across(all_of(unname(score_cols)), \(x) mean(x, na.rm = TRUE)), .groups = "drop")

module_comparison <- bind_rows(lapply(names(score_cols), function(nm) {
  wide <- donor_score_tbl %>%
    select(donor, region, val = all_of(score_cols[[nm]])) %>%
    pivot_wider(names_from = region, values_from = val)
  paired_summary(wide$Late, wide$Early, label = nm)
}))

# 3. LOGO & LODO 敏感性分析
logo_res <- bind_rows(lapply(GENES5, function(drop_g) {
  keep_g <- setdiff(GENES5, drop_g)
  sc <- rep(NA_real_, ncol(norm_mat)); names(sc) <- colnames(norm_mat)
  for (dn in unique(meta$donor)) {
    idx <- rownames(meta)[meta$donor == dn]
    z_m <- t(apply(as.matrix(norm_mat[keep_g, idx, drop = FALSE]), 1,
                   function(v) if (sd(v) == 0) rep(0, length(v)) else (v - mean(v)) / sd(v)))
    sc[idx] <- colMeans(z_m)
  }
  df_tmp <- data.frame(donor = meta$donor, region = meta$region, sc = sc[rownames(meta)]) %>%
    filter(region %in% c("Early", "Late")) %>%
    group_by(donor, region) %>% summarise(sc = mean(sc), .groups = "drop") %>%
    pivot_wider(names_from = region, values_from = sc)
  paired_summary(df_tmp$Late, df_tmp$Early, label = paste0("LOGO_drop_", drop_g))
}))

wide_wd <- donor_score_tbl %>% select(donor, region, val = score_within_donor) %>%
  pivot_wider(names_from = region, values_from = val)
lodo_res <- bind_rows(lapply(donors, function(drop_d) {
  sub_w <- wide_wd %>% filter(donor != drop_d)
  paired_summary(sub_w$Late, sub_w$Early, label = paste0("LODO_drop_", drop_d))
}))

# 4. 最小可检出效应（MDE）与精度
mde_dz_80 <- stats::power.t.test(n = length(donors), delta = NULL, sd = 1, sig.level = 0.05, power = 0.80, type = "paired")$delta
mde_dz_90 <- stats::power.t.test(n = length(donors), delta = NULL, sd = 1, sig.level = 0.05, power = 0.90, type = "paired")$delta

mde_table <- bind_rows(pb_res, module_comparison) %>%
  mutate(
    mde_80_dz = mde_dz_80, mde_90_dz = mde_dz_90,
    mde_80_raw_unit = mde_dz_80 * sd_diff,
    mde_90_raw_unit = mde_dz_90 * sd_diff,
    obs_exceeds_mde80 = abs(mean_diff) >= mde_80_raw_unit
  )

# 5. 去循环性 DPT
hvg_no5 <- setdiff(hvg_all, GENES5)

compute_dpt <- function(feat_genes) {
  sub_x <- scale(t(as.matrix(norm_mat[feat_genes, , drop = FALSE])))
  sub_x[is.na(sub_x)] <- 0
  emb <- prcomp(sub_x, center = FALSE, scale. = FALSE, rank. = 20)$x[, 1:20, drop = FALSE]
  homc_m <- marker_sets$HomC
  homc_sc <- colMeans(as.matrix(norm_mat[homc_m, , drop = FALSE]))
  s0_idx  <- which(meta$stage == "S0")
  root_i  <- s0_idx[which.max(homc_sc[s0_idx])]
  if (has_destiny) {
    dm <- destiny::DiffusionMap(emb, verbose = FALSE)
    pt <- as.numeric(destiny::DPT(dm, tips = root_i)$dpt)
  } else {
    pt <- sqrt(rowSums((emb - matrix(emb[root_i, ], nrow(emb), ncol(emb), byrow = TRUE))^2))
  }
  names(pt) <- rownames(emb)
  if (mean(pt[meta$stage == "S4"], na.rm = TRUE) < mean(pt[meta$stage == "S0"], na.rm = TRUE)) {
    pt <- max(pt, na.rm = TRUE) - pt
  }
  pt
}

meta$dpt_no5 <- compute_dpt(hvg_no5)[rownames(meta)]
meta$dpt_all <- compute_dpt(hvg_all)[rownames(meta)]

dpt_donor_cor <- meta %>%
  group_by(donor) %>%
  summarise(
    rho_no5_withinZ     = cor(dpt_no5, score_within_donor, method = "spearman", use = "complete.obs"),
    rho_no5_rank        = cor(dpt_no5, score_rank_ucell,   method = "spearman", use = "complete.obs"),
    rho_all_withinZ     = cor(dpt_all, score_within_donor, method = "spearman", use = "complete.obs"),
    rho_dpt_agreement   = cor(dpt_no5, dpt_all, method = "spearman", use = "complete.obs"),
    slope_S0_S4_withinZ = coef(lm(score_within_donor ~ stage_num))[2],
    .groups = "drop"
  )

dpt_summary <- data.frame(
  metric   = c("DPT_no5_vs_WithinDonorZ", "DPT_no5_vs_RankUCell", "DPT_all_vs_WithinDonorZ", "Slope_S0_to_S4_WithinDonorZ"),
  mean_val = c(mean(dpt_donor_cor$rho_no5_withinZ), mean(dpt_donor_cor$rho_no5_rank),
               mean(dpt_donor_cor$rho_all_withinZ), mean(dpt_donor_cor$slope_S0_S4_withinZ)),
  min_val  = c(min(dpt_donor_cor$rho_no5_withinZ), min(dpt_donor_cor$rho_no5_rank),
               min(dpt_donor_cor$rho_all_withinZ), min(dpt_donor_cor$slope_S0_S4_withinZ)),
  max_val  = c(max(dpt_donor_cor$rho_no5_withinZ), max(dpt_donor_cor$rho_no5_rank),
               max(dpt_donor_cor$rho_all_withinZ), max(dpt_donor_cor$slope_S0_S4_withinZ)),
  n_neg    = c(sum(dpt_donor_cor$rho_no5_withinZ < 0), sum(dpt_donor_cor$rho_no5_rank < 0),
               sum(dpt_donor_cor$rho_all_withinZ < 0), sum(dpt_donor_cor$slope_S0_S4_withinZ < 0)),
  p_ttest  = c(t.test(dpt_donor_cor$rho_no5_withinZ)$p.value,
               t.test(dpt_donor_cor$rho_no5_rank)$p.value,
               t.test(dpt_donor_cor$rho_all_withinZ)$p.value,
               t.test(dpt_donor_cor$slope_S0_S4_withinZ)$p.value),
  p_wilcox = c(suppressWarnings(wilcox.test(dpt_donor_cor$rho_no5_withinZ)$p.value),
               suppressWarnings(wilcox.test(dpt_donor_cor$rho_no5_rank)$p.value),
               suppressWarnings(wilcox.test(dpt_donor_cor$rho_all_withinZ)$p.value),
               suppressWarnings(wilcox.test(dpt_donor_cor$slope_S0_S4_withinZ)$p.value))
)

# 6. 状态限制分析 + CR2 Poisson + 单中介分解（已加固空列保护）
pb_st_rows <- list()
for (st in sort(unique(meta$cluster_k7))) {
  sub_m <- meta %>% filter(cluster_k7 == st & region %in% c("Early", "Late"))
  cnt_tbl <- sub_m %>% count(donor, region) %>% filter(n >= 5) %>%
    pivot_wider(names_from = region, values_from = n)
  if (all(c("Early", "Late") %in% colnames(cnt_tbl))) {
    cnt_tbl <- cnt_tbl %>% filter(!is.na(Early) & !is.na(Late))
    if (nrow(cnt_tbl) >= 3) {
      d_ok <- cnt_tbl$donor
      sc_w <- sub_m %>% filter(donor %in% d_ok) %>% group_by(donor, region) %>%
        summarise(m = mean(score_within_donor), .groups = "drop") %>% pivot_wider(names_from = region, values_from = m)
      pb_st_rows[[paste0(st, "_Mod")]] <- paired_summary(sc_w$Late, sc_w$Early, label = paste0(st, "|WithinDonorZ"))
      for (g in GENES5) {
        e_v <- sapply(d_ok, function(dn) { idx <- rownames(sub_m)[sub_m$donor == dn & sub_m$region == "Early"]; log2(sum(counts[g, idx]) / sum(counts[, idx]) * 1e6 + 1) })
        l_v <- sapply(d_ok, function(dn) { idx <- rownames(sub_m)[sub_m$donor == dn & sub_m$region == "Late"];  log2(sum(counts[g, idx]) / sum(counts[, idx]) * 1e6 + 1) })
        pb_st_rows[[paste0(st, "_", g)]] <- paired_summary(l_v, e_v, label = paste0(st, "|", g))
      }
    }
  }
}
state_supp_pb <- bind_rows(pb_st_rows)

cr2_rows <- list()
for (st in c("HomC", "EC", "RegC", "ProC", "FC")) {
  sub_m <- meta %>% filter(cluster_k7 == st & region %in% c("Early", "Late"))
  if (length(unique(sub_m$donor)) >= 4 && nrow(sub_m) >= 30) {
    sub_m$is_late <- as.integer(sub_m$region == "Late")
    for (g in GENES5) {
      sub_m$y <- as.numeric(counts[g, rownames(sub_m)])
      fit <- tryCatch(glm(y ~ is_late + factor(donor) + offset(log(lib_size)), family = poisson(), data = sub_m), error = function(e) NULL)
      if (!is.null(fit)) {
        ct <- tryCatch(clubSandwich::coef_test(fit, vcov = "CR2", cluster = sub_m$donor, test = "Satterthwaite"), error = function(e) NULL)
        if (!is.null(ct) && "is_late" %in% rownames(ct)) {
          b <- ct["is_late", "beta"]; se <- ct["is_late", "SE"]; df <- ct["is_late", "df_Satt"]
          tc <- qt(0.975, df = df)
          cr2_rows[[paste0(st, "_", g)]] <- data.frame(
            state = st, gene = g, n_cells = nrow(sub_m), n_donors = length(unique(sub_m$donor)),
            IRR = exp(b), IRR_lo = exp(b - tc * se), IRR_hi = exp(b + tc * se), df_satt = df, p_cr2 = ct["is_late", "p_Satt"]
          )
        }
      }
    }
  }
}
state_supp_cr2 <- bind_rows(cr2_rows)

comp_df <- meta %>%
  filter(region %in% c("Early", "Late")) %>%
  group_by(donor, region) %>%
  summarise(mod = mean(score_within_donor), f_EC = mean(cluster_k7 == "EC"),
            f_HomC = mean(cluster_k7 == "HomC"), f_FC = mean(cluster_k7 == "FC"), .groups = "drop") %>%
  pivot_wider(names_from = region, values_from = c(mod, f_EC, f_HomC, f_FC)) %>%
  mutate(d_mod = mod_Late - mod_Early, d_EC = f_EC_Late - f_EC_Early,
         d_HomC = f_HomC_Late - f_HomC_Early, d_FC = f_FC_Late - f_FC_Early)

boot_prop <- function(data, indices, col_m) {
  d <- data[indices, ]
  (mean(d[[col_m]], na.rm = TRUE) * coef(lm(d$d_mod ~ d[[col_m]]))[2]) / mean(d$d_mod, na.rm = TRUE)
}
mediation_supp <- bind_rows(lapply(c("d_EC", "d_HomC", "d_FC"), function(cm) {
  bt <- boot::boot(comp_df, statistic = boot_prop, R = 5000, col_m = cm)
  ci <- tryCatch(boot::boot.ci(bt, type = "perc")$percent[4:5], error = function(e) c(NA, NA))
  data.frame(state_shift = cm, prop_explained = bt$t0, ci_lo = ci[1], ci_hi = ci[2])
}))

write.csv(pb_res,            "output/tables/T2a_GSE104782_pseudobulk_5genes.csv", row.names = FALSE)
write.csv(module_comparison, "output/tables/T2b_GSE104782_module_score_comparison.csv", row.names = FALSE)
write.csv(mde_table,         "output/tables/T2c_GSE104782_MDE_precision.csv", row.names = FALSE)
write.csv(dpt_summary,       "output/tables/T2d_GSE104782_DPT_no5_summary.csv", row.names = FALSE)
write.csv(dpt_donor_cor,     "output/supp/S2a_GSE104782_DPT_per_donor.csv", row.names = FALSE)
write.csv(logo_res,          "output/supp/S2b_GSE104782_LOGO_withinDonorZ.csv", row.names = FALSE)
write.csv(lodo_res,          "output/supp/S2c_GSE104782_LODO_withinDonorZ.csv", row.names = FALSE)
if (nrow(state_supp_pb) > 0)  write.csv(state_supp_pb,  "output/supp/S3a_State_restricted_pseudobulk.csv", row.names = FALSE)
if (nrow(state_supp_cr2) > 0) write.csv(state_supp_cr2, "output/supp/S3b_State_restricted_CR2_Poisson.csv", row.names = FALSE)
write.csv(mediation_supp,    "output/supp/S3c_Composition_mediation_bootstrap.csv", row.names = FALSE)

p1a <- ggplot(pb_res, aes(x = reorder(item, mean_diff), y = mean_diff)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.2, linewidth = 0.7) +
  geom_point(size = 3, color = "#1B4F72") + coord_flip() +
  labs(x = NULL, y = expression(log[2]*"FC (More vs Less Damaged, 95% CI)"),
       title = "A. Paired within-knee pseudobulk (n = 10)") + theme_classic(base_size = 11)

p1b <- ggplot(donor_score_tbl, aes(x = region, y = score_within_donor, group = donor)) +
  geom_line(color = "grey60", alpha = 0.8) + geom_point(aes(color = region), size = 2.6) +
  scale_color_manual(values = c("Early" = "#2E86C1", "Late" = "#C0392B")) +
  labs(x = NULL, y = "Within-donor z-scored module",
       title = "B. Unbiased module score (paired)") + theme_classic(base_size = 11) + theme(legend.position = "none")

p1c <- ggplot(meta, aes(x = dpt_no5, y = score_within_donor, color = donor)) +
  geom_point(alpha = 0.25, size = 0.9) + geom_smooth(method = "lm", se = FALSE, linewidth = 0.7) +
  labs(x = "Diffusion pseudotime (5 candidates excluded from HVGs)",
       y = "Within-donor z-scored module", title = "C. Decline along non-circular DPT") +
  theme_classic(base_size = 11) + theme(legend.position = "none")

ggsave("output/figures/Fig1A_pseudobulk.pdf", p1a, width = 4.5, height = 3.5)
ggsave("output/figures/Fig1B_paired_module.pdf", p1b, width = 3.8, height = 3.5)
ggsave("output/figures/Fig1C_noncircular_DPT.pdf", p1c, width = 4.5, height = 3.5)

cat("[01] GSE104782 revised analysis completed.\n")

