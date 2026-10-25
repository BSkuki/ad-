#!/usr/bin/env Rscript
# 98_mem_scale_probe.R — 直接量 assignTaxonomy 的**内存-参考条数**关系。
#
# 为什么必须量:
#   ②′ 路线 (压缩参考库) 的**全部前提**是"全库 438,185 条装不下 15.2 GB"。
#   但 2026-10-24 这次实测出现了对不上的地方:
#       规则A 19,794 条 -> gc 峰值 1,476 MB
#       规则B 42,273 条 -> gc 峰值 1,601 MB
#   参考条数涨到 2.2 倍, 峰值只涨 8%。若真是"每条约 160 kB"的线性关系, 后者该是 6.8 GB。
#   -> 内存**不是**随条数线性的, 那条"全库需 ~70 GB"的结论可能是从很小的 n 外推出来的,
#      外推错了。若全库其实装得下, 压缩这一整条路线就没有必要, 该直接用全库。
#
# 本脚本给出真数: 在给定的 n 条参考下跑一次 assignTaxonomy, 由外部看门人 (39_watch_mem.py)
# 记录**系统峰值占用**。gc 峰值只反映 R 自己的堆, dada2 的 k-mer 表是 C++ 侧分配的,
# gc 看不见 —— 这就是为什么之前用 gc 峰值得到的关系不可信。
#
# 用法:
#   Rscript --vanilla 98_mem_scale_probe.R <full_ref.fa.gz> <queries.fa> <out_prefix> <n_ref> [threads=4]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  cat("用法: Rscript --vanilla 98_mem_scale_probe.R <full_ref.fa.gz> <queries.fa> <out_prefix> <n_ref> [threads=4]\n")
  quit(status = 2)
}
FULL <- args[1]; FAQ <- args[2]; OUTPRE <- args[3]; N_REF <- as.integer(args[4])
THREADS <- if (length(args) >= 5) as.integer(args[5]) else 4L
set.seed(20261024L)

dir.create(dirname(OUTPRE), showWarnings = FALSE, recursive = TRUE)
say <- function(...) { s <- paste0(...); cat(s, "\n", sep = ""); cat(s, "\n", sep = "", file = paste0(OUTPRE, ".txt"), append = TRUE) }
cat("", file = paste0(OUTPRE, ".txt"))

suppressPackageStartupMessages(library(Biostrings))
suppressPackageStartupMessages(library(dada2))

say("=== 98_mem_scale_probe ===")
say("全库: ", FULL)
say("查询: ", FAQ)
say("本次参考条数: ", N_REF, " | 线程 ", THREADS)
say("开始: ", format(Sys.time()))

# ---- 蓄水池抽样 n_ref 条参考 (只抽样, 不解析: 快) ----
say("\n[1] 从全库蓄水池抽样 ", N_REF, " 条参考...")
t0 <- Sys.time()
con <- gzfile(FULL, "rt"); hdr <- NULL; buf <- character(0); n_all <- 0L
keep_h <- character(0); keep_s <- character(0)
flush_rec <- function(h, s) {
  n_all <<- n_all + 1L
  if (length(keep_h) < N_REF) {
    keep_h[[length(keep_h) + 1L]] <<- h; keep_s[[length(keep_s) + 1L]] <<- s
  } else {
    j <- sample.int(n_all, 1L)
    if (j <= N_REF) { keep_h[[j]] <<- h; keep_s[[j]] <<- s }
  }
}
repeat {
  lines <- readLines(con, n = 200000L)
  if (length(lines) == 0L) break
  idx <- which(substr(lines, 1L, 1L) == ">")
  if (length(idx)) {
    if (!is.null(hdr)) {
      extra <- if (idx[1] > 1L) lines[seq_len(idx[1] - 1L)] else character(0)
      flush_rec(hdr, paste0(c(buf, extra), collapse = ""))
    }
    for (k in seq_along(idx)) {
      s <- idx[k] + 1L; e <- if (k < length(idx)) idx[k + 1L] - 1L else length(lines)
      if (k < length(idx)) flush_rec(lines[idx[k]], paste0(lines[seq.int(s, e)], collapse = ""))
      else { hdr <- lines[idx[k]]; buf <- if (s <= e) lines[seq.int(s, e)] else character(0) }
    }
  } else buf <- c(buf, lines)
}
if (!is.null(hdr)) flush_rec(hdr, paste0(buf, collapse = ""))
close(con)
say(sprintf("  全库 %d 条; 抽中 %d 条; 用时 %.1f 分钟", n_all, length(keep_h),
            as.numeric(difftime(Sys.time(), t0, units = "mins"))))

FA_REF <- paste0(OUTPRE, "_ref.fa")
con <- file(FA_REF, "wt")
for (i in seq_along(keep_h)) {
  writeLines(keep_h[i], con)
  writeLines(keep_s[i], con)
}
close(con)

# ---- 跑 assignTaxonomy, 参数与生产一致 ----
q <- as.character(readDNAStringSet(FAQ))
say(sprintf("\n[2] assignTaxonomy: 参考 %d 条, 查询 %d 条 (tryRC=TRUE, minBoot=50, %d 线程)",
            length(keep_h), length(q), THREADS))
g0 <- gc(); say(sprintf("    调用前 R 堆已用: %d MB", round(sum(g0[, 2]))))
t1 <- Sys.time()
ta <- assignTaxonomy(q, FA_REF, tryRC = TRUE, minBoot = 50, multithread = THREADS, verbose = FALSE)
el <- as.numeric(difftime(Sys.time(), t1, units = "mins"))
g <- gc()
say(sprintf("    用时 %.2f 分钟", el))
say(sprintf("    gc 峰值 (只含 R 堆, **不含** dada2 的 C++ k-mer 表): %d MB", round(g[1, 6] + g[2, 6])))
say(sprintf("    属级有值: %.1f%%", 100 * mean(!is.na(ta[, "Genus"]))))
say("\n★ 真正的内存峰值看同目录下看门人日志的『最低空闲内存』一行。")
say("结束: ", format(Sys.time()))
saveRDS(ta, paste0(OUTPRE, "_taxa.rds"))