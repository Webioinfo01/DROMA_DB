#!/usr/bin/env Rscript
# 用 UCSCXenaTools 从 UCSC Xena (tcga.xenahubs.net) 拉取 TCGA clinicalMatrix
# 保存到 Input/raw/ucsc_xena_tcga/<PROJ>_clinicalMatrix.tsv
#   rows = 临床字段, cols = 样本 barcode (sample 级，不是 patient 级)
#
# 与 raw/cbioportal_tcga/ 的分工：
#   Xena    : days_to_death / days_to_last_followup / vital_status / OS_Time_nature2012 /
#             ER_Status / HER2_Final_Status / PAM50Call_RNAseq
#   cBioPortal : AGENT 级用药记录 + OS_MONTHS（1084/1084 全，比 Xena 的 952/1247 更全）
#   Xena 的 targeted_molecular_therapy / additional_pharmaceutical_therapy 只有 Y/N，无药名

suppressMessages({
  library(UCSCXenaTools)
})

HUB <- "https://tcga.xenahubs.net"
BASE <- "/Users/peng/Desktop/Project/phd/droma_1013/Input/raw/ucsc_xena_tcga"
PROJECTS <- c("BRCA", "STAD", "PAAD", "LUAD", "LUSC", "SKCM",
              "COAD", "READ", "BLCA", "LIHC")

dir.create(BASE, showWarnings = FALSE, recursive = TRUE)

for (p in PROJECTS) {
  ds <- sprintf("TCGA.%s.sampleMap/%s_clinicalMatrix", p, p)
  out <- file.path(BASE, sprintf("%s_clinicalMatrix.tsv", p))
  if (file.exists(out) && file.info(out)$size > 1000) {
    cat(sprintf("[skip] %s (%s exists)\n", p, out)); next
  }
  cat(sprintf("[get ] %s ... ", p)); flush.console()
  res <- try(fetch_dense_values(host = HUB, dataset = ds), silent = TRUE)
  if (inherits(res, "try-error")) {
    cat("FAILED\n"); print(res); next
  }
  m <- as.matrix(res)
  utils::write.table(m, out, sep = "\t", quote = FALSE, na = "")
  cat(sprintf("OK  %d fields x %d samples -> %s\n", nrow(m), ncol(m), out))
}
cat("DONE\n")
