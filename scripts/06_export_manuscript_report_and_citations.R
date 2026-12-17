
# ==============================================================================
# 06_export_manuscript_report_and_citations.R
# ==============================================================================
source("00_setup_and_config.R")

out_file <- "output/RESULTS_SUMMARY_FOR_WRITING.txt"
con <- file(out_file, open = "wt", encoding = "UTF-8")

writeLines("==============================================================================", con)
writeLines("OA REVISION ANALYSIS - COMPLETE STATISTICAL SUMMARY FOR MANUSCRIPT WRITING", con)
writeLines("==============================================================================\n", con)

tbl_files <- sort(c(
  list.files("output/tables", pattern = "\\.csv$", full.names = TRUE),
  list.files("output/supp",   pattern = "\\.csv$", full.names = TRUE)
))

for (tf in tbl_files) {
  writeLines(paste0("\n--- TABLE: ", tf, " ---"), con)
  df <- tryCatch(read.csv(tf, check.names = FALSE), error = function(e) NULL)
  if (!is.null(df) && nrow(df) > 0) {
    df_out <- head(df, 60)
    txt <- capture.output(print(df_out, row.names = FALSE, right = FALSE))
    writeLines(txt, con)
  } else {
    writeLines("[Empty or unreadable table]", con)
  }
}

close(con)
cat("[06] Report exported to:", out_file, "\n")

