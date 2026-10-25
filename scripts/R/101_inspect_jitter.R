#!/usr/bin/env Rscript
# 101_inspect_jitter.R — 开箱检查 100 号实验保存的四份结果, 把"差异格"具体是什么看清楚。
#
# 为什么要开箱:
#   99 号测出"缓存 vs 整批重跑"差 3 格, 100 号的 Q1 测出"两次整批重跑"差 475 格 —— 差 150 倍。
#   而且 100 号打印出来的差异格长这样:
#       第45条 Phylum级: a=Bacteroidota (boot 45) | b=Bacteroidota (boot 100)
#   两侧**名字相同**却被判为差异, 说明比较或打印的索引算错了。数字不可信, 必须直接看数据。
#
# 用法: Rscript --vanilla 101_inspect_jitter.R <taxdet_res.rds>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) { cat("用法: Rscript --vanilla 101_inspect_jitter.R <taxdet_res.rds>\n"); quit(status = 2) }
r <- readRDS(args[1])
n1 <- r$n1; n2 <- r$n2; s1 <- r$s1; s2 <- r$s2

cat("=== 维度 ===\n")
for (nm in c("n1", "n2", "s1", "s2")) {
  m <- get(nm)
  cat(sprintf("  %s: %d x %d  class=%s  colnames=%s\n", nm, nrow(m), ncol(m),
              class(m)[1], paste(colnames(m), collapse = ",")))
}
cat(sprintf("  dimnames 一致: %s\n",
            identical(dimnames(n1), dimnames(n2)) && identical(dimnames(n1), dimnames(s1))))

na_count <- function(m) sum(is.na(m))
cat("\n=== 各结果里 NA 的个数 ===\n")
for (nm in c("n1", "n2", "s1", "s2"))
  cat(sprintf("  %s: NA %d / %d\n", nm, na_count(get(nm)), length(get(nm))))

# ---- 逐格比较, 三种口径分开数 ----
cmp <- function(a, b, tag) {
  both_na <- is.na(a) & is.na(b)
  one_na  <- xor(is.na(a), is.na(b))
  both_ok <- !is.na(a) & !is.na(b)
  name_diff <- both_ok & (a != b)
  cat(sprintf("\n--- %s ---\n", tag))
  cat(sprintf("  两侧都 NA:%8d | 一侧 NA 一侧有值:%8d | 两侧都有值但名字不同:%8d | 真差异合计:%8d / %d (%.4f%%)\n",
              sum(both_na), sum(one_na), sum(name_diff),
              sum(one_na) + sum(name_diff), length(a),
              100 * (sum(one_na) + sum(name_diff)) / length(a)))
  d <- one_na | name_diff
  cat(sprintf("  有差异的查询条数: %d / %d (%.3f%%)\n", sum(rowSums(d) > 0), nrow(a),
              100 * sum(rowSums(d) > 0) / nrow(a)))
  by_lvl <- sapply(seq_len(ncol(a)), function(j) sum(d[, j]))
  cat("  按级: ", paste(sprintf("%s=%d", colnames(a), by_lvl), collapse = ", "), "\n")
  invisible(d)
}

d12 <- cmp(n1, n2, "n1 vs n2 (不设种子两次)")
d11 <- cmp(n1, s1, "n1 vs s1 (不设种子 vs 设种子)")
dss <- cmp(s1, s2, "s1 vs s2 (设种子两次)")

# ---- 开箱: 看 n1 vs n2 的前若干个差异格到底长什么样 ----
cat("\n=== 开箱: n1 vs n2 的前 12 个差异格 (逐格打印, 并给出两侧整行) ===\n")
which_d <- which(d12)
for (k in seq_len(min(12L, length(which_d)))) {
  idx <- which_d[k]
  i <- ((idx - 1) %% nrow(n1)) + 1
  j <- ((idx - 1) %/% nrow(n1)) + 1
  cat(sprintf("\n[%d] 查询 #%d  级=%s   (矩阵索引 i=%d, j=%d)\n", k, i, colnames(n1)[j], i, j))
  cat(sprintf("    n1 整行: %s\n", paste(ifelse(is.na(n1[i, ]), "NA", n1[i, ]), collapse = " | ")))
  cat(sprintf("    n2 整行: %s\n", paste(ifelse(is.na(n2[i, ]), "NA", n2[i, ]), collapse = " | ")))
  cat(sprintf("    该格: n1=%s  n2=%s   (%s)\n",
              ifelse(is.na(n1[i, j]), "NA", n1[i, j]), ifelse(is.na(n2[i, j]), "NA", n2[i, j]),
              if (is.na(n1[i, j]) != is.na(n2[i, j])) "一侧 NA" else "名字不同"))
}

# ---- 关键判定: 差异是否只是"更深一级从 NA 变成有值" ----
cat("\n=== 关键判定: 差异格分布按'最深非 NA 级'汇总 ===\n")
deepest <- function(m) apply(m, 1, function(x) { k <- which(!is.na(x)); if (length(k)) max(k) else 0L })
d_n1 <- deepest(n1); d_n2 <- deepest(n2)
cat("  n1 各查询的最深非 NA 级 分布: ", paste(sprintf("%s=%d", c("无", colnames(n1)),
                                                     c(sum(d_n1 == 0), table(factor(d_n1, levels = 1:7)))), collapse = ", "), "\n")
cat("  n2 同上:                       ", paste(sprintf("%s=%d", c("无", colnames(n1)),
                                                     c(sum(d_n2 == 0), table(factor(d_n2, levels = 1:7)))), collapse = ", "), "\n")
cat(sprintf("  最深级发生变化的查询条数: %d\n", sum(d_n1 != d_n2)))

# ---- 对项目真正要紧的: 属级 / 种级"叫什么"变了吗 ----
cat("\n=== 对项目真正要紧的判据: 属名/种名 变了吗 ===\n")
for (lv in c("Genus", "Species")) {
  j <- match(lv, colnames(n1))
  if (is.na(j)) next
  a <- n1[, j]; b <- n2[, j]
  nd <- sum((is.na(a) != is.na(b)) | (!is.na(a) & !is.na(b) & a != b))
  cat(sprintf("  %-8s: 变化的查询 %d / %d (%.3f%%)\n", lv, nd, length(a), 100 * nd / length(a)))
  if (nd) {
    ii <- which((is.na(a) != is.na(b)) | (!is.na(a) & !is.na(b) & a != b))
    cat("     例: ")
    for (k in seq_len(min(5L, length(ii))))
      cat(sprintf("\n        #%d  n1=%s  ->  n2=%s", ii[k],
                  ifelse(is.na(a[ii[k]]), "NA", a[ii[k]]), ifelse(is.na(b[ii[k]]), "NA", b[ii[k]])))
    cat("\n")
  }
}