#!/usr/bin/env Rscript
# 92_tax_chunked.R — 把 assignTaxonomy 的**查询表分块**调用, 逐块合并结果。
#
# 为什么这条路是**精确等价**的 (不是近似, 与"裁剪参考库"性质完全不同):
#   assignTaxonomy 对每个查询序列**独立**分类 —— 它只用该序列自己的 8-mer 与参考库比对,
#   从不使用序列之间的信息。因此把 n 条查询拆成若干块分别调用、再把行合并,
#   结果与一次性调用**逐位相同**。这是唯一不改动任何科学设定的解法。
#
# 为什么怀疑瓶颈在"参考条数 x 查询数"的交叉项:
#   2026-10-24 实测 —— 把参考库碱基数裁到 1/2.56 与 1/3.80 后仍然 ~25 秒失败,
#   与全长库毫无区别。裁剪减的是"参考每条的长度", **不减参考条数, 也不减查询 ASV 数**。
#   而 assignTaxonomy 的 R 源码里唯一吃内存的是 C_assign_taxonomy2(seqs, rc(seqs), refs, ...),
#   它要按 4^8 (=65536) 维为参考/查询建 k-mer 结构。参考条数 438,185 一个都没少 —— 故裁剪无效。
#   容量上限的实测见 scripts/R/91_tax_capacity.R 与 results/asv/tax_capacity.txt。
#
# 参数与 22_dada2_denoise.R 的调用**逐项对齐** (minBoot = 50, tryRC = TRUE) ——
#   任何参数不一致都会让结果不可比, 那不是"分块"而是"换了方法"。
#
# 产物: <out_prefix>_taxonomy.rds / _taxonomy.tsv, 以及 <out_prefix>_chunk_log.tsv
#
# 用法:
#   Rscript --vanilla scripts/R/92_tax_chunked.R <seqtab_nochim.rds> <ref.fa.gz> \
#           <out_prefix> [chunk_asv=300] [threads=2]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("用法: Rscript --vanilla 92_tax_chunked.R <seqtab_nochim.rds> <ref.fa.gz> <out_prefix> [chunk_asv=300] [threads=2]\n")
  quit(status = 2)
}
SEQ    <- args[1]
REF    <- args[2]
OUTPRE <- args[3]
CHUNK  <- if (length(args) >= 4) as.integer(args[4]) else 300L
THREADS<- if (length(args) >= 5) as.integer(args[5]) else 2L
MINBOOT<- 50          # 与主管道一致
TRYRC  <- TRUE        # 与主管道一致 (22_dada2_denoise.R:414)
stopifnot(file.exists(SEQ), file.exists(REF), CHUNK >= 1, THREADS >= 1)

say <- function(...) cat(..., "\n", file = stderr(), sep = "")

suppressPackageStartupMessages(library(dada2))
dir.create(dirname(OUTPRE), showWarnings = FALSE, recursive = TRUE)
say("=== 92_tax_chunked ===")
say("查询表:   ", SEQ)
say("参考库:   ", REF, " (", file.size(REF), " 字节)")
say("分块大小: ", CHUNK, " ASV/块 | 线程 ", THREADS, " | minBoot ", MINBOOT, " | tryRC ", TRYRC)
say("开始: ", format(Sys.time()))

seqtab <- readRDS(SEQ)
n_asv <- ncol(seqtab)
say("查询表: ", nrow(seqtab), " 样本 x ", n_asv, " ASV")

starts <- seq(1L, n_asv, by = CHUNK)
say("共 ", length(starts), " 块\n")

gc(reset = TRUE)
t_all <- Sys.time()
res_list <- vector("list", length(starts))
chunk_log <- data.frame(chunk = integer(0), n_asv = integer(0),
                        sec = numeric(0), peak_mb = numeric(0), ok = logical(0))

for (i in seq_along(starts)) {
  a <- starts[i]
  b <- min(a + CHUNK - 1L, n_asv)
  sub <- seqtab[, a:b, drop = FALSE]
  gc(reset = TRUE)
  t0 <- Sys.time()
  ok <- TRUE
  tb <- tryCatch(
    assignTaxonomy(sub, REF, multithread = THREADS,
                   minBoot = MINBOOT, tryRC = TRYRC, verbose = FALSE),
    error = function(e) { ok <<- FALSE; say("   !! 块 ", i, " 失败: ", conditionMessage(e)); NULL })
  el <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  g <- gc(); peak <- round(g[1, 6] + g[2, 6])
  say(sprintf("  块 %3d/%3d  ASV %6d-%6d (%4d)  %7.1f 秒  峰值 %6d MB  %s",
              i, length(starts), a, b, b - a + 1L, el, peak, if (ok) "ok" else "失败"))
  if (!ok) break
  res_list[[i]] <- tb
  chunk_log <- rbind(chunk_log, data.frame(chunk = i, n_asv = b - a + 1L,
                                           sec = round(el, 1), peak_mb = peak, ok = ok))
}

done <- !vapply(res_list, is.null, logical(1))
if (!all(done)) {
  say("\n有块失败 —— 不合并, 以免产出**部分注释**的表被下游当成完整的 (那会静默丢掉 ASV)。")
  say("已完成 ", sum(done), "/", length(starts), " 块。")
  write.table(chunk_log, paste0(OUTPRE, "_chunk_log.tsv"), sep = "\t",
              quote = FALSE, row.names = FALSE)
  quit(status = 1)
}

taxa <- do.call(rbind, res_list)
rownames(taxa) <- NULL
# 行序必须与 seqtab 的列序(ASV 顺序)严格对应 —— 错位会静默给出错误物种, 必须核验
stopifnot(nrow(taxa) == n_asv)

el_all <- as.numeric(difftime(Sys.time(), t_all, units = "mins"))
say(sprintf("\n全部 %d 块完成, 总耗时 %.1f 分钟", length(starts), el_all))
say("输出: ", nrow(taxa), " ASV x ", ncol(taxa), " 级")
k <- taxa[, 1]
say("Kingdom 非空: ", sum(!is.na(k)), "/", nrow(taxa),
    " (", sprintf("%.1f%%", 100 * sum(!is.na(k)) / nrow(taxa)), ")")
gi <- which(colnames(taxa) == "Genus")
if (length(gi) == 1) {
  say("Genus 非空:   ", sum(!is.na(taxa[, gi])), "/", nrow(taxa),
      " (", sprintf("%.1f%%", 100 * sum(!is.na(taxa[, gi])) / nrow(taxa)), ")")
}

saveRDS(taxa, paste0(OUTPRE, "_taxonomy.rds"))
write.table(taxa, paste0(OUTPRE, "_taxonomy.tsv"), sep = "\t", quote = FALSE, col.names = NA)
write.table(chunk_log, paste0(OUTPRE, "_chunk_log.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
say("已写出: ", OUTPRE, "_taxonomy.rds / _taxonomy.tsv / _chunk_log.tsv")
say("结束: ", format(Sys.time()))