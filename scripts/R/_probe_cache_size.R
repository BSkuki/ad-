#!/usr/bin/env Rscript
# _probe_cache_size.R — 只读: 报出各队列 seqtab_nochim 缓存的 ASV 数与 reads 数。
# 用途: 投产前估计 assignTaxonomy 的**查询侧**规模 (参考侧内存由参考库决定, 查询侧另加)。
ROOT <- "D:/AD_brain_gut_project"
accs <- c("PRJEB86129", "PRJNA1028813", "PRJNA1471705", "PRJNA1090543")
for (a in accs) {
  # all.files=TRUE 必须: .cache_* 以点开头, 默认被 list.files 当隐藏文件滤掉 (踩过)。
  d <- list.files(file.path(ROOT, "results/asv", a), pattern = "^\\.cache",
                  full.names = TRUE, all.files = TRUE)
  for (x in d) {
    f <- file.path(x, "seqtab_nochim.rds")
    if (!file.exists(f)) next
    s <- readRDS(f)
    cat(sprintf("%-14s %-30s %7d ASV  %12d reads\n", a, basename(x), ncol(s), sum(s)))
  }
}