#!/usr/bin/env Rscript
# 100_tax_determinism.R — assignTaxonomy 到底可不可重复? 以及 set.seed() 能否管住它?
#
# 为什么必须查 (2026-10-24 投产当晚发现):
#   99_chunk_equiv_test.R 的 A 步比较"缓存结果 vs 整批重跑", 得到
#   **不同单元格 3 / 27,062 (3 条查询)**, 输入与参考库完全相同。
#   -> assignTaxonomy **不是可重复的**。它的 bootstrap 在 C++ 层做, 而 R 层
#      `C_assign_taxonomy2(seqs, rc(seqs), refs, ref.to.genus, tax.mat.int, tryRC, verbose)`
#      **没有 seed 参数** (已 dump 源码核对), 所以随机数不来自 R 的 RNG 的可能性很大 ——
#      但"可能性很大"不等于已知, 必须实测。
#
# 这件事的性质 (写论文时必须交代):
#   不是 bug, 是**未固定种子的随机过程**。后果是: 同一条流水线重跑一遍, 会有极小比例
#   (本次约 0.08% 的单元格) 的注释发生变化。对"属/种是否显著差异"这类结论通常无影响,
#   但**必须定量**并且**必须写进方法学**, 否则任何"重跑得到同样结果"的说法都不成立。
#
# 本脚本回答三个问题:
#   Q1 不设种子连跑两次, 差异有多大?          (复现 99 号的发现并给出**按级**分布)
#   Q2 设 set.seed(42) 后连跑两次, 是否**逐字节相同**?  (若能 -> 一行修复解决全项目可重复性)
#   Q3 差异落在哪一级、离 minBoot=50 有多远?   (用 outputBootstraps 看边界抖动)
#
# 用法:
#   Rscript --vanilla 100_tax_determinism.R <taxa.rds或.fa> <ref.fa.gz> <out_prefix> [n=1500] [threads=4]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("用法: Rscript --vanilla 100_tax_determinism.R <taxa.rds|queries.fa> <ref.fa.gz> <out_prefix> [n=1500] [threads=4]\n")
  quit(status = 2)
}
QRY <- args[1]; REF <- args[2]; OUTPRE <- args[3]
N <- if (length(args) >= 4) as.integer(args[4]) else 1500L
THREADS <- if (length(args) >= 5) as.integer(args[5]) else 4L
SEED <- 42L

say <- function(...) {
  s <- paste0(...)
  cat(s, "\n", sep = "")
  cat(s, "\n", sep = "", file = paste0(OUTPRE, ".txt"), append = TRUE)
}
cat("", file = paste0(OUTPRE, ".txt"))

suppressPackageStartupMessages(library(Biostrings))
suppressPackageStartupMessages(library(dada2))

say("=== 100_tax_determinism ===")
say("查询来源: ", QRY, " | 参考: ", REF)
say("n = ", N, " | 线程 ", THREADS, " | 测试种子 ", SEED)
say("开始: ", format(Sys.time()))

# ---- 取查询 (支持两种来源) ----
if (grepl("\\.rds$", QRY)) {
  tc <- readRDS(QRY)
  seqs <- rownames(tc)
  if (is.null(seqs)) stop("rds 的 rownames 为空, 取不到序列")
} else {
  seqs <- as.character(readDNAStringSet(QRY))
}
if (length(seqs) > N) seqs <- seqs[seq_len(N)]
say("\n[0] 查询 ", length(seqs), " 条")

run1 <- function(tag, seeded) {
  t0 <- Sys.time()
  if (seeded) set.seed(SEED)
  r <- assignTaxonomy(seqs, REF, tryRC = TRUE, minBoot = 50,
                      outputBootstraps = TRUE, multithread = THREADS, verbose = FALSE)
  say(sprintf("  %-22s %.2f 分钟", tag, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  r
}

lvl_of <- function(m) {
  # 只在**最深非 NA 的级**不同才值得单独看 (浅级不同影响更大, 要分开报)
  m
}

diff_report <- function(a, b, tag) {
  ta <- a$tax; tb <- b$tax
  eq <- identical(ta, tb)
  say(sprintf("\n--- %s ---", tag))
  say(sprintf("  tax 逐字节相同: %s", eq))
  if (!eq) {
    # 注意: 不能写 cell <- ta != tb —— 那样 NA 与"有值"之间会算成 NA, 再被当 FALSE 抹掉,
    # 而"某级从 NA 变成有值"(或反过来)恰恰是最要紧的一类差异。必须显式并上 NA 掩码差异。
    cell <- (is.na(ta) != is.na(tb)) | (!is.na(ta) & !is.na(tb) & ta != tb)
    say(sprintf("  不同单元格: %d / %d  (%.4f%%)",
                sum(cell), length(ta), 100 * sum(cell) / length(ta)))
    nq <- sum(rowSums(cell) > 0)
    say(sprintf("  有差异的查询条数: %d / %d  (%.3f%%)", nq, nrow(ta),
                100 * nq / nrow(ta)))
    by_lvl <- sapply(seq_len(ncol(ta)), function(j) sum(cell[, j]))
    say("  差异按级分布: ", paste(sprintf("%s=%d", colnames(ta), by_lvl), collapse = ", "))
    # 差异查询在那一级的 bootstrap 值 (a 侧): 若集中在 50 附近, 就是 minBoot 边界抖动
    dq <- which(rowSums(cell) > 0)
    if (length(dq)) {
      j <- which(cell[dq, , drop = FALSE])
      rr <- ((j - 1) %% length(dq)) + 1
      cc <- ((j - 1) %/% length(dq)) + 1
      bo <- a$boot[cbind(dq[rr], cc)]
      say(sprintf("  这些差异格的 bootstrap (a 侧): 中位 %.0f, 范围 %s ~ %s, 其中 %.0f%% 落在 45~55",
                  median(bo), min(bo), max(bo),
                  100 * mean(bo >= 45 & bo <= 55)))
      say("  前几个差异: ")
      for (k in seq_len(min(5L, length(dq)))) {
        jj <- cc[k]
        say(sprintf("    第%d条  %s级: a=%s (boot %s) | b=%s (boot %s)",
                    dq[k], colnames(ta)[jj],
                    ifelse(is.na(ta[dq[k], jj]), "NA", ta[dq[k], jj]), bo[k],
                    ifelse(is.na(tb[dq[k], jj]), "NA", tb[dq[k], jj]), b$boot[dq[k], jj]))
      }
    }
  }
  eq
}

# ---- Q1: 不设种子 x2 ----
say("\n[Q1] 不设种子, 连跑两次 (基线抖动)")
n1 <- run1("no-seed #1", FALSE)
n2 <- run1("no-seed #2", FALSE)
q1 <- diff_report(n1, n2, "Q1 不设种子两次之间")

# ---- Q2: 设种子 x2 ----
say("\n[Q2] set.seed(", SEED, ") 后连跑两次 (能否恢复可重复性)")
s1 <- run1("seed #1", TRUE)
s2 <- run1("seed #2", TRUE)
q2 <- diff_report(s1, s2, "Q2 设种子两次之间")

# ---- 交叉: 设种子 vs 不设种子 ----
q3 <- diff_report(n1, s1, "交叉: no-seed #1 vs seed #1")

say("\n===== 结论 =====")
say(sprintf("Q1 不设种子两次一致: %s", q1))
say(sprintf("Q2 设种子两次一致:   %s  <- 若为 TRUE, 则 set.seed 能固定它", q2))
say(sprintf("Q3 设种子与不设种子一致: %s", q3))
if (q2) {
  say("★ **修复方案**: 在每次 assignTaxonomy 调用前 set.seed(42) —— 一行, 恢复可重复性。")
  say("  这也顺带让'分块查询'变成确定性的 (99 号实验的 B 步)。")
} else {
  say("✗ set.seed 管不住它 (C++ 侧用的是独立 RNG, 不受 R 的 RNG 影响)。")
  say("  那么可重复性只能靠另外两条路: (1) 报告抖动幅度并写入方法学;")
  say("  (2) 用 taxa 缓存保证**同一份分析**内部自洽 (缓存已在做这件事), 不宣称重跑逐字节相同。")
}
saveRDS(list(n1 = n1$tax, n2 = n2$tax, s1 = s1$tax, s2 = s2$tax,
             q1 = q1, q2 = q2, q3 = q3),
        paste0(OUTPRE, "_res.rds"))
say("结束: ", format(Sys.time()))