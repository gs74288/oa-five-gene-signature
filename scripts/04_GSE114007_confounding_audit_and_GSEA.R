
source("00_setup_and_config.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(pROC)
  library(car)
  library(fgsea)
  library(msigdbr)
})

cat("[04] Loading GSE114007 counts and clinical metadata...\n")
df_n <- read.delim(PATHS$gse114007_normal, check.names = FALSE)
df_o <- read.delim(PATHS$gse114007_oa, check.names = FALSE)

df_n <- df_n[!duplicated(df_n$symbol) & !is.na(df_n$symbol) & df_n$symbol != "", ]
df_o <- df_o[!duplicated(df_o$symbol) & !is.na(df_o$symbol) & df_o$symbol != "", ]
m_all <- inner_join(df_n, df_o, by = "symbol")
rownames(m_all) <- m_all$symbol
expr_raw <- as.matrix(m_all[, -1, drop = FALSE])

norm_key <- function(x) gsub("[^a-z0-9]+", "_", tolower(trimws(x)))

parse_sm_meta <- function(sm_path) {
  lines <- readLines(sm_path, warn = FALSE)
  get_field <- function(prefix) {
    hit <- lines[startsWith(lines, prefix)]
    if (length(hit) == 0) return(NULL)
    lapply(hit, function(ln) {
      vals <- strsplit(ln, "\t")[[1]][-1]
      gsub('^"|"$', "", vals)
    })
  }
  titles <- get_field("!Sample_title")[[1]]
  plats  <- get_field("!Sample_platform_id")[[1]]
  chars  <- get_field("!Sample_characteristics_ch1")
  n_s <- length(titles)
  ages <- rep(NA_real_, n_s)
  sexs <- rep(NA_character_, n_s)
  for (ch_vec in chars) {
    for (i in seq_len(min(n_s, length(ch_vec)))) {
      v <- tolower(ch_vec[i])
      if (grepl("^age:", v)) ages[i] <- as.numeric(gsub("[^0-9.]", "", sub("^age:", "", v)))
      if (grepl("^sex:|^gender:", v)) sexs[i] <- trimws(sub("^(sex|gender):", "", v))
    }
  }
  data.frame(join_key = norm_key(titles), age = ages, sex = sexs, platform = plats)
}

meta_sm <- bind_rows(parse_sm_meta(PATHS$gse114007_sm1), parse_sm_meta(PATHS$gse114007_sm2)) %>%
  distinct(join_key, .keep_all = TRUE)

meta114 <- data.frame(sample_id = colnames(expr_raw), join_key = norm_key(colnames(expr_raw))) %>%
  inner_join(meta_sm, by = "join_key") %>%
  filter(!is.na(age) & !is.na(sex) & !is.na(platform)) %>%
  mutate(
    status = ifelse(grepl("^oa", tolower(sample_id)), "OA", "Normal"),
    status_bin = as.integer(status == "OA")
  )
rownames(meta114) <- meta114$sample_id

# 严格对齐 38 个临床样本的表达矩阵
expr_sub <- expr_raw[, meta114$sample_id, drop = FALSE]
expr114  <- if (max(expr_sub, na.rm = TRUE) > 50) log2(pmax(expr_sub, 0) + 1) else expr_sub
cat(sprintf("[04] Matched %d clinical samples (%d Normal, %d OA).\n",
            nrow(meta114), sum(meta114$status == "Normal"), sum(meta114$status == "OA")))

age_r <- cor(meta114$age, meta114$status_bin, use = "complete.obs")
vif_vals <- car::vif(lm(status_bin ~ age + sex + platform, data = meta114))

ols_5genes <- bind_rows(lapply(GENES5, function(g) {
  df <- meta114
  df$expr <- as.numeric(expr114[g, rownames(meta114)])
  f_full <- lm(expr ~ status_bin + age + sex + platform, data = df)
  f_cov  <- lm(expr ~ age + sex + platform, data = df)
  sm <- summary(f_full)$coefficients["status_bin", ]
  ci <- confint(f_full)["status_bin", ]
  data.frame(
    gene = g, beta_adj = sm["Estimate"], se = sm["Std. Error"],
    ci_lo = ci[1], ci_hi = ci[2], p_val = sm["Pr(>|t|)"],
    r2_cov_only = summary(f_cov)$r.squared,
    r2_full     = summary(f_full)$r.squared,
    delta_r2_status = summary(f_full)$r.squared - summary(f_cov)$r.squared
  )
}))
ols_5genes$q_bh <- p.adjust(ols_5genes$p_val, method = "BH")

resid_mat5 <- sapply(GENES5, function(g) {
  residuals(lm(as.numeric(expr114[g, rownames(meta114)]) ~ age + sex + platform, data = meta114))
})
meta114$score_raw   <- colMeans(t(scale(t(expr114[GENES5, , drop = FALSE]))))
meta114$score_resid <- rowMeans(scale(resid_mat5))

m_cov  <- glm(status_bin ~ age + sex + platform, data = meta114, family = binomial())
m_full <- glm(status_bin ~ score_raw + age + sex + platform, data = meta114, family = binomial())

roc_cov   <- pROC::roc(meta114$status_bin, fitted(m_cov), quiet = TRUE)
roc_resid <- pROC::roc(meta114$status_bin, -meta114$score_resid, direction = "<", quiet = TRUE)
roc_raw   <- pROC::roc(meta114$status_bin, -meta114$score_raw, direction = "<", quiet = TRUE)
roc_full  <- pROC::roc(meta114$status_bin, fitted(m_full), quiet = TRUE)

ci_cov   <- as.numeric(pROC::ci.auc(roc_cov,   method = "bootstrap", boot.n = 1000, quiet = TRUE))
ci_resid <- as.numeric(pROC::ci.auc(roc_resid, method = "bootstrap", boot.n = 1000, quiet = TRUE))
ci_raw   <- as.numeric(pROC::ci.auc(roc_raw,   method = "bootstrap", boot.n = 1000, quiet = TRUE))
delong_p <- pROC::roc.test(roc_cov, roc_resid, method = "delong")$p.value

audit_auc_tbl <- data.frame(
  model = c("Covariates_only (age+sex+platform)", "Residualized_5gene_score", "Raw_5gene_score", "Full_model_overfit"),
  auc   = c(ci_cov[2], ci_resid[2], ci_raw[2], as.numeric(pROC::auc(roc_full))),
  ci_lo = c(ci_cov[1], ci_resid[1], ci_raw[1], NA),
  ci_hi = c(ci_cov[3], ci_resid[3], ci_raw[3], NA),
  note  = c(sprintf("Age-status r = %.2f; Max VIF = %.2f; DeLong vs resid P = %s",
                    age_r, max(vif_vals), fmt_p(delong_p)),
            "Signal after stripping age/sex/platform",
            "Unadjusted (confounded by age)",
            "Severe overfitting (n=38)")
)

sub_age <- meta114 %>% filter(age >= 45 & age <= 60)
age_overlap_res <- bind_rows(lapply(GENES5, function(g) {
  x_oa <- as.numeric(expr114[g, rownames(sub_age)[sub_age$status == "OA"]])
  x_ct <- as.numeric(expr114[g, rownames(sub_age)[sub_age$status == "Normal"]])
  tt <- t.test(x_oa, x_ct)
  data.frame(gene = g, n_ctrl = length(x_ct), n_oa = length(x_oa),
             log2FC = mean(x_oa) - mean(x_ct), ci_lo = tt$conf.int[1], ci_hi = tt$conf.int[2], p_val = tt$p.value)
}))

X_cov <- model.matrix(~ age + sex + platform, data = meta114)
resid_all <- expr114 - expr114 %*% t(X_cov %*% solve(t(X_cov) %*% X_cov) %*% t(X_cov))

X_oa  <- model.matrix(~ status_bin + age + sex + platform, data = meta114)
resid_all_oa <- expr114 - expr114 %*% t(X_oa %*% solve(t(X_oa) %*% X_oa) %*% t(X_oa))

msig_h <- suppressWarnings(msigdbr::msigdbr(species = "Homo sapiens", category = "H"))
msig_r <- suppressWarnings(msigdbr::msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME"))
pathways_h <- split(msig_h$gene_symbol, msig_h$gs_name)
pathways_r <- split(msig_r$gene_symbol, msig_r$gs_name)

run_fgsea_set <- function(resid_mat, pw_list, lib_name) {
  bind_rows(lapply(GENES5, function(g) {
    v_g <- resid_mat[g, ]
    others <- setdiff(rownames(resid_mat), g)
    cors <- sort(apply(resid_mat[others, , drop = FALSE], 1, function(v) cor(v, v_g, method = "spearman")), decreasing = TRUE)
    fg <- suppressWarnings(fgsea::fgseaMultilevel(pathways = pw_list, stats = cors, minSize = 15, maxSize = 500, eps = 0))
    fg %>% mutate(query_gene = g, library = lib_name) %>% select(library, query_gene, pathway, NES, pval, padj, log2err, size)
  }))
}

gsea_hallmark <- run_fgsea_set(resid_all, pathways_h, "Hallmark")
gsea_reactome <- run_fgsea_set(resid_all, pathways_r, "Reactome")
key_pw <- intersect(c("HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_HYPOXIA", "HALLMARK_P53_PATHWAY"), names(pathways_h))
gsea_oa_adj_check <- run_fgsea_set(resid_all_oa, pathways_h[key_pw], "Hallmark_OA_adjusted")

write.csv(ols_5genes,        "output/tables/T4a_GSE114007_OLS_variance_partition.csv", row.names = FALSE)
write.csv(audit_auc_tbl,     "output/tables/T4b_GSE114007_Confounding_Audit_AUC.csv", row.names = FALSE)
write.csv(age_overlap_res,   "output/supp/S5a_GSE114007_age_overlap_45_60.csv", row.names = FALSE)
write.csv(bind_rows(gsea_hallmark, gsea_reactome), "output/supp/S5b_GSE114007_GSEA_full.csv", row.names = FALSE)
write.csv(gsea_oa_adj_check, "output/supp/S5c_GSE114007_GSEA_OA_adjusted_check.csv", row.names = FALSE)

cat("[04] GSE114007 confounding audit & GSEA completed.\n")

