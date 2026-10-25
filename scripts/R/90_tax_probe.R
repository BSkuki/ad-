#!/usr/bin/env Rscript
# 90_tax_probe.R — 独立验证: 用**裁剪后的参考库**对某队列已缓存的 seqtab_nochim 跑
#                  assignTaxonomy, 报告峰值内存与注释质量。
#
# 为什么单独成文而不改 22_dada2_denoise.R:
#   主管道是那 4 个队列共用的, 动它要等整个队列空闲并重跑。在**动主管道之前**, 必须先用
#   **最小的查询表**证明"参考库裁剪"这条路真的解决了 `Memory allocation failed`——
#   否则改完主管道再失败, 就分不清是改错了还是路走错了。
#   本脚本只读缓存 .rds + 只读参考库, 写出的产物前缀由参数指定, 不碰流水线产物。
#
# 为什么要报告峰值内存而不是只看成败:
#   因为结论要用来判断"这份库能否给 72,755 ASV 的大表用"。小表过了、但峰值已经接近
#   上限, 大表仍可能挂 —— 那种情况必须提前知道, 不能等主管道跑一半才发现。
#   所以同时给出 gc() 的 max used (Mb) 和跑完后系统空闲内存。
#
# 用法:
#   Rscript --vanilla scripts/R/90_tax_probe.R <seqtab_nochim.rds> <ref.fa.gz> <out_prefix> [threads]
set.seed(42)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("用法: Rscript --vanilla 90_tax_probe.R <seqtab_nochim.rds> <ref.fa.gz> <out_prefix> [threads]\n")
  quit(status = 2)
}
SEQ_RDS  <- args[1]
REF      <- args[2]
OUTPRE   <- args[3]
THREADS  <- if (length(args) >= 4) as.integer(args[4]) else 2L

stopifnot(file.exists(SEQ_RDS), file.exists(REF))

fmt <- function(x) format(x, big.mark = ",", scientific = FALSE)
free_mb <- function() {
  # 用 PowerShell 读系统空闲物理内存; 读不到就返回 NA, 绝不假装是 0
  v <- suppressWarnings(tryCatch(
    system2("powershell", c("-NoProfile", "-Command",
      "[int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1024)"),
      stdout = TRUE, stderr = FALSE), error = function(e) character(0)))
  v <- gsub("[^0-9]", "", paste(v, collapse = ""))
  if (nzchar(v)) as.numeric(v) else NA_real_
}

cat("=== 90_tax_probe: assignTaxonomy 独立验证 ===\n")
cat("查询表:   ", SEQ_RDS, "\n")
cat("参考库:   ", REF, " (", fmt(file.size(REF)), " 字节, ",
    sprintf("%.1f", file.size(REF) / 1024^2), " MB)\n", sep = "")
cat("产出前缀: ", OUTPRE, "\n")
cat("线程:     ", THREADS, "\n")
cat("开始时间: ", format(Sys.time()), "\n")
cat("运行前空闲内存(MB): ", free_mb(), "\n\n")

suppressPackageStartupMessages(library(dada2))
cat("dada2 版本: ", as.character(packageVersion("dada2")), "\n\n")

seqtab <- readRDS(SEQ_RDS)
cat("查询表: ", fmt(nrow(seqtab)), " 样本 x ", fmt(ncol(seqtab)), " ASV\n", sep = "")
cat("总 reads: ", fmt(sum(seqtab)), "\n\n", sep = "")

gc(reset = TRUE)
t0 <- Sys.time()
taxa <- assignTaxonomy(seqtab, REF, multithread = THREADS, verbose = TRUE)
t1 <- Sys.time()
g <- gc()                                   # 第6列是 max used (Mb)
peak_mb <- round(g[1, 6] + g[2, 6])

cat("\n=== 结果 ===\n")
cat("耗时: ", sprintf("%.1f 分钟", as.numeric(difftime(t1, t0, units = "mins"))), "\n", sep = "")
cat("R 层峰值内存(gc max used): ", fmt(peak_mb), " MB\n", sep = "")
cat("运行后空闲内存(MB): ", free_mb(), "\n", sep = "")
cat("输出维度: ", fmt(nrow(taxa)), " x ", fmt(ncol(taxa)), "\n\n", sep = "")

# --- 注释质量小结: 每一级有多少 ASV 拿到注释 ---
cat("各级注释覆盖率 (按 ASV 数):\n")
n_asv <- nrow(taxa)
for (j in seq_len(ncol(taxa))) {
  lab <- colnames(taxa)[j]
  v <- taxa[, j]
  ok <- !is.na(v) & v != "" & !grepl("^uncultured", v)
  cat(sprintf("  %-10s %7s / %7s  (%.1f%%)\n", lab, fmt(sum(ok)), fmt(n_asv),
              sum(ok) / n_asv * 100))
}

# --- 按 reads 加权 (科研上更相关: 多少 reads 能被注释到属) ---
cat("\n各级注释覆盖率 (按 reads 加权):\n")
rs <- colSums(seqtab)[rownames(taxa)]
tot <- sum(rs)
for (j in seq_len(ncol(taxa))) {
  v <- taxa[, j]
  ok <- !is.na(v) & v != "" & !grepl("^uncultured", v)
  cat(sprintf("  %-10s %11s reads  (%.1f%%)\n", colnames(taxa)[j], fmt(sum(rs[ok])),
              sum(rs[ok]) / tot * 100))
}

# --- 属水平 top10 (按 reads): 立刻能看出注释是否合理 ---
gi <- which(colnames(taxa) == "Genus")
if (length(gi) == 1) {
  gen <- taxa[, gi]
  gen[is.na(gen) | gen == ""] <- "NA"
  agg <- tapply(rs, gen, sum)
  agg <- sort(agg, decreasing = TRUE)
  cat("\n属水平 top10 (按 reads):\n")
  for (i in seq_len(min(10, length(agg)))) {
    cat(sprintf("  %-28s %11s  (%.2f%%)\n", names(agg)[i], fmt(round(agg[i])),
                agg[i] / tot * 100))
  }
}

dir.create(dirname(OUTPRE), showWarnings = FALSE, recursive = TRUE)
saveRDS(taxa, paste0(OUTPRE, "_taxonomy.rds"))
write.table(taxa, paste0(OUTPRE, "_taxonomy.tsv"), sep = "\t", quote = FALSE, col.names = NA)
cat("\n已写出: ", OUTPRE, "_taxonomy.rds / _taxonomy.tsv\n", sep = "")
cat("结束时间: ", format(Sys.time()), "\n")