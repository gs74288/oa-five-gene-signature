# Compute GSE117999 AUC and DeLong CI for the 20 complete-probe samples
library(pROC)
sm <- "data_cache/GSE117999_series_matrix.txt.gz"
lines <- readLines(gzfile(sm), warn = FALSE)
b <- grep("^!series_matrix_table_begin", lines); e <- grep("^!series_matrix_table_end", lines)
expr <- read.table(text = lines[(b+1):(e-1)], header = TRUE, sep = "\t", row.names = 1,
                   na.strings = c("NA","null","NULL",""), check.names = FALSE)
sa <- read.csv("output/audit_R12_R19/R17b_GSE117999_24samples_probe_audit.csv")
pmap <- read.csv("output/audit_R12_R19/R17a_GSE117999_probe_mapping.csv")
v_gsm <- sa$GSM[sa$N_Module_Genes_Present == 5]
v_grp <- ifelse(sa$Group[sa$N_Module_Genes_Present == 5] == "TKA_OA", 1, 0)
genes5 <- c("ADM","DUSP1","IFRD1","ETS2","TOB1")
gm20 <- sapply(genes5, function(g) colMeans(as.matrix(expr[pmap$Probe_ID[pmap$Gene == g], v_gsm, drop = FALSE]), na.rm = TRUE))
sc20 <- -rowMeans(scale(gm20))
r <- roc(v_grp, sc20, quiet = TRUE, direction = "<")
print(ci.auc(r))
print(as.numeric(auc(r)))
d <- mean(sc20[v_grp==1]) - mean(sc20[v_grp==0])
cat("delta:", d, "\n")
print(t.test(sc20[v_grp==1], sc20[v_grp==0]))
