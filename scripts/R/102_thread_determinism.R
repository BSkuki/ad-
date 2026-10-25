#!/usr/bin/env Rscript
# 102_thread_determinism.R — 多线程是不是 assignTaxonomy 不可重复的原因? 实测判定。
#
# 动机 (来自 101 号开箱):
#   101 号把 100 号的四份结果拆开看, 得到:
#     * 差异主体不是「认错名字」, 而是「整条路径有/没有」—— 472/475 格是一侧 NA 一侧有值,
#       只有 3 格是两侧都有值但名字不同。原因是 minBoot=50 的**级联截断**: 门级投票率
#       卡在 50 附近时, 一次过线给全路径, 一次不过线就从此往下全断。
#     * **set.seed(42) 把差异从 475 格降到 62 格 (约 7 倍)**, 且 Class 级从 28 降到 0
#       —— 级联截断的影响基本消失。
#
#   这两件事合起来只有一个自洽解释: **dada2 的随机数确实部分来自 R 的 RNG (所以
#   set.seed 有效), 但多线程下各线程取数的**顺序**不确定 (所以设了种子还剩 62 格)。**
#   若这个解释成立, 那么**单线程 + set.seed 应当逐字节可重复**, 而这是一个可以一行
#   解决全项目可重复性问题的修复。
#
#   —— 但这只是**解释**, 不是事实。100 号已经证明过「听起来很合理」的推理会错
#      (当时我认为 set.seed 一定无效)。所以这里用实验说话。
#
# 设计 (同 1,000 条查询, **全部设种子**, 只变线程数):
#   A1 / A2: 1 线程  跑两次
#   B1 / B2: 4 线程  跑两次
# 判读:
#   若 A1==A2 且 B1!=B2  -> 线程数是原因, 修复 = 生产时用 1 线程
#   若 A1==A2 且 B1==B2  -> 线程数无关, 只需 set.seed
#   若 A1!=A2             -> 种子管不住全部, 只能报告抖动幅度并写入方法学
#
# 用法:
#   Rscript --vanilla 102_thread_determinism.R <asv_table.tsv|queries.fa> <ref.fa.gz> <out_prefix> [n=1000] [seed=42]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("用法: Rscript --vanilla 102_thread_determinism.R <asv_table.tsv|queries.fa> <ref.fa.gz> <out_prefix> [n=1000] [seed=42]\n")
  quit(status = 2)
}
QRY <- args[1]; REF <- args[2]; OUTPRE <- args[3]
N <- if (length(args) >= 4) as.integer(args[4]) else 1000L
SEED <- if (length(args) >= 5) as.integer(args[5]) else 42L

say <- function(...) {
  s <- paste0(...)
  cat(s, "\n", sep = "")
  cat(s, "\n", sep = "", file = paste0(OUTPRE, ".txt"), append = TRUE)
}
cat("", file = paste0(OUTPRE, ".txt"))

suppressPackageStartupMessages(library(Biostrings))
suppressPackageStartupMessages(library(dada2))

say("=== 102_thread_determinism ===")
say("查询来源: ", QRY)
say("参考库:   ", REF)
say("n = ", N, " | 种子 = ", SEED)
say("开始: ", format(Sys.time()))

# ---- 取查询序列 ----
if (grepl("\\.fa$|\\.fasta$|\\.fna$", QRY, ignore.case = TRUE)) {
  seqs <- as.character(readDNAStringSet(QRY))
} else {
  tb <- read.delim(QRY, check.names = FALSE, colClasses = "character")
  scol <- intersect(c("sequence", "seq", "Sequence", "ASV"), colnames(tb))
  if (length(scol) == 0) {
    say("✗ 表里找不到 sequence/ASV 列, 现有列: ", paste(head(colnames(tb), 8), collapse = ", "))
    quit(status = 2)
  }
  seqs <- as.character(tb[[scol[1]]])
  say("序列列: ", scol[1])
}
seqs <- unique(seqs[!is.na(seqs) & nchar(seqs) > 0])
# 固定取样, 保证两次的运行集合相同
if (length(seqs) > N) { set.seed(1); seqs <- seqs[sort(sample.int(length(seqs), N))] }
say("[0] 查询 ", length(seqs), " 条 (去重后, 取样固定)")

# ---- 一次运行 ----
run_once <- function(tag, threads) {
  set.seed(SEED)                      # 每一次都在调用前重设, 保证起点相同
  t0 <- Sys.time()
  r <- assignTaxonomy(seqs, REF, tryRC = TRUE, minBoot = 50,
                      multithread = threads, verbose = FALSE)
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  say(sprintf("  %-16s 线程=%d  %.2f 分钟", tag, threads, mins))
  list(tax = r, mins = mins)
}

# NA 感知比较 (NA<->有值 也是差异; `a != b` 会把这类抹成 NA 再当 FALSE 丢掉)
cell_diff <- function(a, b) {
  d <- (is.na(a) != is.na(b)) | (!is.na(a) & !is.na(b) & a != b)
  list(cells = sum(d), rows = sum(rowSums(d) > 0),
       by_lvl = sapply(seq_len(ncol(a)), function(j) sum(d[, j])),
       levels = colnames(a))
}
report <- function(ra, rb, tag) {
  cd <- cell_diff(ra, rb)
  say(sprintf("\n--- %s ---", tag))
  say(sprintf("  逐字节相同: %s", identical(ra, rb)))
  say(sprintf("  差异格 %d / %d (%.4f%%) | 差异查询 %d / %d (%.3f%%)",
              cd$cells, length(ra), 100 * cd$cells / length(ra),
              cd$rows, nrow(ra), 100 * cd$rows / nrow(ra)))
  if (cd$cells > 0)
    say("  按级: ", paste(sprintf("%s=%d", cd$levels, cd$by_lvl), collapse = ", "))
  cd
}

# ---- A: 1 线程 x2 ----
say("\n[A] 1 线程, 设种子, 跑两次")
a1 <- run_once("A1", 1L)
a2 <- run_once("A2", 1L)
cdA <- report(a1$tax, a2$tax, "A1 vs A2 (1 线程两次)")

# ---- B: 4 线程 x2 ----
say("\n[B] 4 线程, 设种子, 跑两次")
b1 <- run_once("B1", 4L)
b2 <- run_once("B2", 4L)
cdB <- report(b1$tax, b2$tax, "B1 vs B2 (4 线程两次)")

# ---- C: 跨线程数 (1 线程 vs 4 线程) ----
cdC <- report(a1$tax, b1$tax, "跨线程数: A1 (1线程) vs B1 (4线程)")

# ---- 结论 ----
say("\n===== 结论 =====")
say(sprintf("A 1 线程两次:  差异格 %d | 差异查询 %d", cdA$cells, cdA$rows))
say(sprintf("B 4 线程两次:  差异格 %d | 差异查询 %d", cdB$cells, cdB$rows))
say(sprintf("C 跨线程数:    差异格 %d | 差异查询 %d", cdC$cells, cdC$rows))
say("")
if (cdA$cells == 0 && cdB$cells == 0) {
  say("★ 单线程与多线程**都**逐字节可重复 -> 修复只需在每次调用前 set.seed(SEED)。")
  say("  线程数无关。生产脚本加一行 set.seed 即可, 不必降线程。")
} else if (cdA$cells == 0 && cdB$cells > 0) {
  say("★ 1 线程逐字节可重复, 4 线程不可 -> **原因就是线程级取数顺序不确定**。")
  say("  修复: 生产时 (a) 调用前 set.seed(SEED), 且 (b) multithread = 1。")
  say("  代价: 时间约 x4~6。三个队列现在 6 线程共 ~59 分钟 -> 单线程约 4~6 小时。")
  say("  这是**为了可重复性值得付的代价** (可后台跑, 不阻塞其它工作)。")
} else {
  say("✗ 1 线程也还原不了 -> 种子只能减少抖动, 不能消除。")
  say("  那么可重复性只能靠: (1) 把抖动幅度写进方法学; (2) 用 taxa 缓存保证")
  say("  **同一份分析**内部自洽, 不宣称重跑逐字节相同。")
  say("  这是完全站得住的做法, 但必须在方法学里写明, 不能沉默。")
}
say("结束: ", format(Sys.time()))

saveRDS(list(a1 = a1$tax, a2 = a2$tax, b1 = b1$tax, b2 = b2$tax,
             n = length(seqs), seed = SEED,
             cells_A = cdA$cells, cells_B = cdB$cells, cells_C = cdC$cells),
        paste0(OUTPRE, "_res.rds"))