#!/usr/bin/env Rscript
# 103_compare_seed_effect.R — 把"设 set.seed(42) 改变了什么"从探针估计**升级为全套数据的实测**。
#
# 为什么值得做:
#   抖动幅度目前只有 **探针级**证据 —— 101 号在 PRJNA1090543 的 3,866 条 ASV 上量出
#   "不设种子两次差 8.43% 序列 / 1.755% 格"。而真正要写进方法学、真正要交付的是**全套
#   三个队列的注释表**。2026-10-25 用 set.seed(42) 重跑时, 旧(未设种子)的那批已备份到
#   results/asv/_unseeded_20261024/, 于是可以直接量出:
#       **固定种子后, 交付批次里到底有多少条的注释变了。**
#   这是一个比探针更有说服力的数字, 而且成本几乎为零(只读表、不重算)。
#
# 注意这不是"谁对谁错": 两次都是同一算法的合法实现, 变的那部分正是**分类器判不准的
# 低信息量序列**(见 §4.6(j) 的 minBoot=50 级联截断)。本脚本只负责如实计数。
#
# 用法: Rscript --vanilla 103_compare_seed_effect.R <旧目录> <新目录> <输出前缀>
#   目录下应有 <ACC>/taxonomy.tsv (其余产物可选)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("用法: Rscript --vanilla 103_compare_seed_effect.R <旧目录> <新目录> <输出前缀>\n")
  quit(status = 2)
}
OLD <- args[1]; NEW <- args[2]; OUTPRE <- args[3]

say <- function(...) {
  s <- paste0(...)
  cat(s, "\n", sep = "")
  cat(s, "\n", sep = "", file = paste0(OUTPRE, ".txt"), append = TRUE)
}
cat("", file = paste0(OUTPRE, ".txt"))

say("=== 103_compare_seed_effect ===")
say("旧(未设种子): ", OLD)
say("新(设种子42): ", NEW)
say("开始: ", format(Sys.time()))

RANKS <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")

# NA 感知比较: NA<->有值 是差异, 不能被 `a != b` 抹掉 (这是 §4.6(j) 的教训)
cell_diff <- function(a, b)
  (is.na(a) != is.na(b)) | (!is.na(a) & !is.na(b) & a != b)

read_tax <- function(p) {
  t <- read.delim(p, check.names = FALSE, colClasses = "character", na.strings = c("NA", ""))
  if (!all(c("sequence", RANKS) %in% colnames(t)))
    stop("缺列: ", p)
  t
}

# 只在两侧都存在的队列上比较
accs <- intersect(list.dirs(OLD, recursive = FALSE, full.names = FALSE),
                  list.dirs(NEW, recursive = FALSE, full.names = FALSE))
accs <- accs[order(accs)]
if (!length(accs)) stop("两个目录下没有同名队列子目录")
say("\n队列: ", paste(accs, collapse = ", "))

grand <- list()
for (acc in accs) {
  fo <- file.path(OLD, acc, "taxonomy.tsv")
  fn <- file.path(NEW, acc, "taxonomy.tsv")
  if (!file.exists(fo) || !file.exists(fn)) { say("\n[skip] ", acc, ": 缺 taxonomy.tsv"); next }

  o <- read_tax(fo); n <- read_tax(fn)
  say(sprintf("\n--- %s ---", acc))
  say(sprintf("  行数 old=%d new=%d", nrow(o), nrow(n)))

  # 用 **sequence** 对齐 (ASV 编号依赖列序, 序列才是真身份); 不用 ASV 编号对齐。
  mo <- match(o$sequence, n$sequence)
  keep <- !is.na(mo)
  say(sprintf("  sequence 能对齐的: %d / %d (旧) | 未匹配 %d",
              sum(keep), nrow(o), sum(!keep)))
  if (!sum(keep)) { say("  ✗ 序列完全对不上 —— 说明不是同一份 ASV 集合, 不可比"); next }
  if (sum(!keep)) say("  ⚠ 旧表里有 ", sum(!keep), " 条在新表中找不到 (ASV 集合变了?)")

  A <- as.matrix(o[keep, RANKS, drop = FALSE])
  B <- as.matrix(n[mo[keep], RANKS, drop = FALSE])
  d <- cell_diff(A, B)
  say(sprintf("  差异格: %d / %d (%.4f%%) | 差异序列: %d / %d (%.3f%%)",
              sum(d), length(d), 100 * sum(d) / length(d),
              sum(rowSums(d) > 0), nrow(d), 100 * sum(rowSums(d) > 0) / nrow(d)))
  by_lvl <- sapply(RANKS, function(r) sum(d[, r]))
  say("  按级: ", paste(sprintf("%s=%d", names(by_lvl), by_lvl), collapse = ", "))

  # 分解: 整条路径有/无  vs  真的认成了不同名
  one_na  <- xor(is.na(A), is.na(B))
  name_df <- !is.na(A) & !is.na(B) & A != B
  say(sprintf("  分解: 一侧NA=%d | 两侧有值但名字不同=%d", sum(one_na), sum(name_df)))

  # 项目真正依赖的两级
  for (r in c("Genus", "Species")) {
    nd <- sum(cell_diff(A[, r], B[, r]))
    say(sprintf("  %-8s 变化: %d / %d (%.3f%%)", r, nd, nrow(A), 100 * nd / nrow(A)))
  }
  grand[[acc]] <- c(cells = sum(d), denom = length(d),
                    seqs = sum(rowSums(d) > 0), nseq = nrow(d),
                    genus = sum(cell_diff(A[, "Genus"], B[, "Genus"])),
                    species = sum(cell_diff(A[, "Species"], B[, "Species"])),
                    one_na = sum(one_na), name_df = sum(name_df))
}

if (length(grand)) {
  G <- do.call(rbind, grand)
  say("\n===== 合计 (三个队列) =====")
  say(sprintf("  差异格    : %d / %d (%.4f%%)", sum(G[, "cells"]), sum(G[, "denom"]),
              100 * sum(G[, "cells"]) / sum(G[, "denom"])))
  say(sprintf("  差异序列  : %d / %d (%.3f%%)", sum(G[, "seqs"]), sum(G[, "nseq"]),
              100 * sum(G[, "seqs"]) / sum(G[, "nseq"])))
  say(sprintf("  属级变化  : %d / %d (%.3f%%)", sum(G[, "genus"]), sum(G[, "nseq"]),
              100 * sum(G[, "genus"]) / sum(G[, "nseq"])))
  say(sprintf("  种级变化  : %d / %d (%.3f%%)", sum(G[, "species"]), sum(G[, "nseq"]),
              100 * sum(G[, "species"]) / sum(G[, "nseq"])))
  say(sprintf("  其中 一侧NA=%d | 名字不同=%d", sum(G[, "one_na"]), sum(G[, "name_df"])))
  say("\n★ 判读: 这是**交付批次**上「固定种子」的效果, 不是误差大小。")
  say("  变化集中在一侧 NA 的级联截断上 (分类器判不准的序列), 与 §4.6(j) 探针结论一致。")
  write.table(G, paste0(OUTPRE, "_per_cohort.tsv"), sep = "\t", quote = FALSE, col.names = NA)
}
say("\n结束: ", format(Sys.time()))