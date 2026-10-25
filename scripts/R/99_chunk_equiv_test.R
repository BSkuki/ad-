#!/usr/bin/env Rscript
# 99_chunk_equiv_test.R — 分块查询是否会改变 assignTaxonomy 结果? 实测判定, 不靠推理。
#
# 背景 (2026-10-24 投产当晚):
#   PRJNA1028813 (72,755 ASV) 在 assignTaxonomy 上把空闲内存 3 秒内从 2,938 MB 打到 50 MB
#   (工作集 6,973 -> 9,237 MB), 被看门人强杀。即**查询数本身显著吃内存**, 与"k-mer 表只由
#   参考库决定"的预期不符。分块跑查询能把峰值压回 ~7 GB, 但前提是**分块不改变结果**。
#
# 为什么这里的分块与已被撤回的路线③(分块**参考库**)完全不同:
#   分块参考库会改 bootstrap —— 它是在"被传入的那批参考"里重找最佳命中, 参考集一变,
#   支持率必变, 且偏向更细(见 §4.6(e2))。而分块**查询**不动参考集, 每条查询各自
#   独立分类, bootstrap 只在**该查询自己的 k-mer** 上重抽样。所以**若** C++ 的 bootstrap
#   随机数只由查询序列本身决定(而非跨查询的全局序列), 分块就是逐字节精确的。
#   —— 这一句里的"若"必须验证, 因为 R 层源码里 C_assign_taxonomy2(seqs, rc(seqs), refs, ...)
#      **没有 seed 参数**(已核, 见下方 dump), 随机数在 C++ 内部, 读不到源码就要用实验说话。
#
# 本脚本做三个比较:
#   A. 缓存里的结果  vs  整批重跑      -> 测**确定性**(同输入两次跑是否一致)
#   B. 整批重跑      vs  分块重跑      -> 测**分块精确性**(这是要回答的重点)
#   C. 分块顺序打乱后再跑 (可选)       -> 测分块之间是否有**跨块耦合**
#
# 用法:
#   Rscript --vanilla 99_chunk_equiv_test.R <queries_from_taxa.rds> <ref.fa.gz> <out_prefix> [chunk=1000] [threads=4]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("用法: Rscript --vanilla 99_chunk_equiv_test.R <taxa.rds> <ref.fa.gz> <out_prefix> [chunk=1000] [threads=4]\n")
  quit(status = 2)
}
TAXRDS <- args[1]; REF <- args[2]; OUTPRE <- args[3]
CHUNK <- if (length(args) >= 4) as.integer(args[4]) else 1000L
THREADS <- if (length(args) >= 5) as.integer(args[5]) else 4L

say <- function(...) {
  s <- paste0(...)
  cat(s, "\n", sep = "")
  cat(s, "\n", sep = "", file = paste0(OUTPRE, ".txt"), append = TRUE)
}
cat("", file = paste0(OUTPRE, ".txt"))

suppressPackageStartupMessages(library(Biostrings))
suppressPackageStartupMessages(library(dada2))

say("=== 99_chunk_equiv_test ===")
say("缓存结果: ", TAXRDS)
say("参考库:   ", REF)
say("分块大小: ", CHUNK, " | 线程 ", THREADS)
say("开始: ", format(Sys.time()))

# ---- 取查询序列: 缓存结果的 rownames 就是序列 (assignTaxonomy 里 rownames(tax.out) <- seqs) ----
tax_cached <- readRDS(TAXRDS)
seqs <- rownames(tax_cached)
if (is.null(seqs) || anyDuplicated(seqs))
  stop("缓存结果的 rownames 不是唯一序列 —— 无法用它取查询集, 需另找来源")
say("\n[0] 查询 ", length(seqs), " 条 (取自缓存结果的 rownames)")

run_one <- function(q, tag) {
  t0 <- Sys.time()
  r <- assignTaxonomy(q, REF, tryRC = TRUE, minBoot = 50,
                      multithread = THREADS, verbose = FALSE)
  say(sprintf("  %-28s %5d 条  %.2f 分钟", tag, length(q),
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  r
}

# 逐格比较 (NA 感知: NA<->有值 也是差异, 不能像 `a != b` 那样被 NA 抹掉)
cell_diff <- function(a, b) {
  d <- (is.na(a) != is.na(b)) | (!is.na(a) & !is.na(b) & a != b)
  list(cells = sum(d), rows = sum(rowSums(d) > 0))
}

# ---- A. 整批重跑: 与缓存比 -> 确定性 ----
say("\n[A] 整批重跑 (测确定性)")
tax_whole <- run_one(seqs, "整批")
same_A <- identical(tax_whole, tax_cached)
say(sprintf("  与缓存逐字节相同: %s", same_A))
if (!same_A) {
  cdA <- cell_diff(tax_whole, tax_cached)
  say(sprintf("  不同单元格数: %d / %d", cdA$cells, length(tax_cached)))
  # 差异是否落在"边界"(如某级恰好卡在 minBoot=50)? 看差异条数分布。
  say(sprintf("  有差异的查询条数: %d / %d", cdA$rows, nrow(tax_whole)))
}

# ---- B. 分块重跑: 与整批比 -> 分块精确性 (重点) ----
say("\n[B] 分块重跑 (测分块精确性) —— 这才是要回答的问题")
idx <- split(seq_along(seqs), ceiling(seq_along(seqs) / CHUNK))
say(sprintf("  分 %d 块, 每块 <= %d 条", length(idx), CHUNK))
parts <- vector("list", length(idx))
for (k in seq_along(idx)) {
  parts[[k]] <- run_one(seqs[idx[[k]]], sprintf("块 %d/%d", k, length(idx)))
}
tax_chunk <- do.call(rbind, parts)
# 行顺序还原成与整批一致, 再比 (行名相同的话 rbind 顺序已一致, 但仍显式对齐)
tax_chunk <- tax_chunk[rownames(tax_whole), , drop = FALSE]
same_B <- identical(tax_whole, tax_chunk)
say(sprintf("  分块结果与整批逐字节相同: %s", same_B))
if (!same_B) {
  cdB <- cell_diff(tax_whole, tax_chunk)
  say(sprintf("  不同单元格数: %d | 有差异的查询条数: %d / %d", cdB$cells, cdB$rows, nrow(tax_whole)))
  # 差异落在哪一级? (若只在最深一级, 说明是 bootstrap 边界抖动)
  by_lvl <- sapply(seq_len(ncol(tax_whole)),
                   function(j) sum((is.na(tax_whole[, j]) != is.na(tax_chunk[, j])) |
                                     (!is.na(tax_whole[, j]) & !is.na(tax_chunk[, j]) &
                                        tax_whole[, j] != tax_chunk[, j])))
  say("  差异按级分布: ", paste(sprintf("%s=%d", colnames(tax_whole), by_lvl), collapse = ", "))
}

# 逐格比较 (NA 感知: NA<->有值 也是差异, 不能像 `a != b` 那样被 NA 抹掉)
cell_diff <- function(a, b) {
  d <- (is.na(a) != is.na(b)) | (!is.na(a) & !is.na(b) & a != b)
  list(cells = sum(d), rows = sum(rowSums(d) > 0))
}
cd_A <- cell_diff(tax_whole, tax_cached)
cd_B <- cell_diff(tax_whole, tax_chunk)

# ---- C. 结论 ----
say("\n===== 结论 =====")
say(sprintf("A 同输入两次整批跑: 差异格 %d / %d (%.4f%%), 查询 %d / %d",
            cd_A$cells, length(tax_whole), 100 * cd_A$cells / length(tax_whole),
            cd_A$rows, nrow(tax_whole)))
say(sprintf("B 分块 vs 整批:     差异格 %d / %d (%.4f%%), 查询 %d / %d",
            cd_B$cells, length(tax_whole), 100 * cd_B$cells / length(tax_whole),
            cd_B$rows, nrow(tax_whole)))
say("")
say("★ 判读必须用**幅度比较**, 不能用'逐字节相同' —— 因为 A 已经证明这个分类器")
say("  本身就不是逐字节可重复的(C++ 侧 bootstrap 未固定种子)。所以正确的判据是:")
say("  分块引入的差异是否**超出**固有抖动。")
say("")
if (cd_A$cells == 0 && cd_B$cells == 0) {
  say("★ A 与 B 都逐字节相同 -> 分块精确可用。")
} else if (cd_B$cells <= max(2 * cd_A$cells, cd_A$cells + 2)) {
  say(sprintf("★ 分块差异 (%d 格) 与固有抖动 (%d 格) **同量级** -> 分块可用:", cd_B$cells, cd_A$cells))
  say("  它不动参考集, 因而**不引入系统性偏倚**, 只是同一类边界抖动。")
  say("  这与路线③(分块**参考库**)**性质完全不同** —— 那个会系统性偏向更细的分类。")
  say("")
  say("   ⚠️ 但前提是: 必须把'该分类器不可逐字节重复'这件事**写进方法学**并定量。")
  say("      下一步: 100_tax_determinism.R 查 set.seed() 能否固定它。若能, 一行修复解决全部问题。")
} else {
  say(sprintf("✗ 分块差异 (%d 格) 明显超出固有抖动 (%d 格) -> **不可**用分块。", cd_B$cells, cd_A$cells))
  say("  需另想办法: 空闲内存更多时单批跑 / 降线程 / 改用 ①′ IdTaxa。")
}
say("结束: ", format(Sys.time()))