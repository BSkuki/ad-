#!/usr/bin/env Rscript
# 94_tax_chunked_validate.R — 实测"参考库分块 + 跨块合并"与一次性调用**差多少**。
#
# 要解决的问题 (2026-10-24 实测):
#   dada2::assignTaxonomy 的内存约 130~200 kB / 参考序列, 随**条数**线性增长, 与总碱基数无关。
#   本机上限约 5~8 万条, 而 SILVA NR99 是 438,185 条 (约需 70 GB) —— 一次性调用**不可能**跑通。
#
# ⚠️ 2026-10-24 更正: 本脚本初版声称分块方案"**没有引入任何近似**"。**那句话是错的**,
#    现予撤回, 理由如下 —— 这一条也决定了本脚本该测什么:
#
#    分块方案里, **赢家参考序列的身份**确实可以精确还原: 全局最佳命中(按完整查询算的
#    k-mer 距离最小者)必然也是它所在那一块的最佳命中, 所以它一定出现在 K 个块赢家里;
#    再对这 K 个候选单独比一次, 即可定出全局最佳。这半边推理成立。
#
#    但 **bootstrap 那一列无法还原**, 而这一列才是决定输出的关键。
#    dada2 的 bootstrap 是: 对**查询**的 8-mer 重抽样 100 次, 每次在**传入的这批参考里**
#    重新找最佳命中, 统计各级被复现的频率。C 函数只知道自己被传入的那些参考 ——
#    所以参考集一变, bootstrap **必然**跟着变。这正是分块与全库**不可比**的根源:
#      参考越少 -> 竞争者越少 -> 同一个赢家越容易被复现 -> **bootstrap 被系统性抬高**。
#    而 assignTaxonomy 会用 minBoot 把支持不足的级**置 NA**。于是分块跑出来的注释会
#    **通过更多级**, 即**系统性偏细(过度特异)**。
#
#    ⚠️ 偏的方向恰好最糟: 本课题要的正是**种水平**分辨率, 而这个偏倚会**虚增**它。
#    所以本脚本的科学任务**不是**去"证明分块逐位一致"(那不可能成立),
#    而是**量化这个偏倚有多大、朝哪个方向**, 供决定走哪条路线。
#
#    并且注意本验证的**固有局限**: 默认配置 36,000 条切成 3 块(每块 12,000, 参考规模缩小 3 倍),
#    而真实用法是 438,185 条切成 9 块(每块约 50,000, 缩小 **8.8 倍**)。缩小得越狠, 抬高越多,
#    所以本脚本测出的是真实偏倚的**下界**, 不是它本身。脚本会把这句话也打进日志。
#
# 用法:
#   Rscript --vanilla scripts/R/94_tax_chunked_validate.R <ref.fa.gz> <seqtab_nochim.rds> \
#           <out_prefix> [n_ref=36000] [n_chunk=3] [threads=2]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("用法: Rscript --vanilla 94_tax_chunked_validate.R <ref.fa.gz> <seqtab.rds> <out_prefix> [n_ref=36000] [n_chunk=3] [threads=2]\n")
  quit(status = 2)
}
REF     <- args[1]; SEQ <- args[2]; OUTPRE <- args[3]
N_REF   <- if (length(args) >= 4) as.integer(args[4]) else 36000L
N_CHUNK <- if (length(args) >= 5) as.integer(args[5]) else 3L
THREADS <- if (length(args) >= 6) as.integer(args[6]) else 2L
MINBOOT <- 50; TRYRC <- TRUE      # 与主管道一致

say <- function(...) {
  s <- paste0(...); cat(s, "\n", file = stderr(), sep = "")
  if (exists("LOG")) cat(s, "\n", file = LOG, append = TRUE, sep = "")
}
dir.create(dirname(OUTPRE), showWarnings = FALSE, recursive = TRUE)
LOG <- paste0(OUTPRE, "_log.txt"); cat("", file = LOG)
suppressPackageStartupMessages(library(dada2))
say("=== 94_tax_chunked_validate ===")
say("参考库: ", REF, " | 查询表: ", SEQ)
say("n_ref = ", N_REF, " | 块数 = ", N_CHUNK, " | 每块约 ", round(N_REF / N_CHUNK),
    " 条 | 线程 ", THREADS)
say("开始: ", format(Sys.time()))

# 取前 n 条参考写成临时 fasta (分块读, 不整库入内存)
read_head <- function(path, n, tmp) {
  con <- gzfile(path, "rt"); on.exit(close(con))
  out <- file(tmp, "wt");    on.exit(close(out), add = TRUE)
  got <- 0L; prev <- NULL; buf <- character(0)
  repeat {
    lines <- readLines(con, n = 20000L)
    if (length(lines) == 0L) break
    for (ln in lines) {
      if (substr(ln, 1, 1) == ">") {
        if (!is.null(prev)) {
          writeLines(c(prev, paste0(buf, collapse = "")), out)
          got <- got + 1L
          if (got >= n) { prev <- NULL; break }
        }
        prev <- ln; buf <- character(0)
      } else buf <- c(buf, ln)
    }
    if (is.null(prev) || got >= n) break
  }
  if (got < n && !is.null(prev)) { writeLines(c(prev, paste0(buf, collapse = "")), out); got <- got + 1L }
  got
}

# 把参考 total 条切成 k 块, 分别落盘, 返回路径向量。
# 注意 idx 的语义: 一开始还没写出任何序列, 所以不能用 0 索引去取 outs[[0]]。
# 这里用 written(已写条数) 反推当前块号, 避免这个下标错误。
split_ref <- function(path, total, k, tmpdir) {
  per <- ceiling(total / k)
  outs <- lapply(seq_len(k), function(i) {
    p <- file.path(tmpdir, sprintf("refchunk_%02d.fa", i)); file(p, "wt")
  })
  con <- gzfile(path, "rt")
  on.exit({ close(con); for (o in outs) try(close(o), silent = TRUE) })
  written <- 0L; prev <- NULL; buf <- character(0)
  flush_rec <- function() {                      # 写出一条记录; 返回是否已写满 total
    if (is.null(prev)) return(FALSE)
    ci <- min(written %/% per + 1L, k)
    writeLines(c(prev, paste0(buf, collapse = "")), outs[[ci]])
    written <<- written + 1L
    written >= total
  }
  repeat {
    lines <- readLines(con, n = 20000L)
    if (length(lines) == 0L) break
    for (ln in lines) {
      if (substr(ln, 1, 1) == ">") {
        if (!is.null(prev) && flush_rec()) { prev <- NULL; break }
        prev <- ln; buf <- character(0)
      } else buf <- c(buf, ln)
    }
    if (is.null(prev)) break
  }
  if (!is.null(prev)) flush_rec()
  vapply(outs, function(o) summary(o)$description, character(1))
}

seqtab <- readRDS(SEQ)
say("查询表: ", nrow(seqtab), " 样本 x ", ncol(seqtab), " ASV\n")

tmpdir <- file.path(tempdir(), "chunkval"); dir.create(tmpdir, showWarnings = FALSE)
tmpfull <- file.path(tmpdir, "reffull.fa")
got <- read_head(REF, N_REF, tmpfull)
say("已写出参考子集: ", got, " 条 -> ", tmpfull)

# ---- ① 一次性 ----
say("\n[1/2] 一次性 assignTaxonomy ...")
t0 <- Sys.time()
one <- assignTaxonomy(seqtab, tmpfull, multithread = THREADS,
                      minBoot = MINBOOT, tryRC = TRYRC,
                      outputBootstraps = TRUE, verbose = FALSE)
say(sprintf("  完成 %.1f 秒", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
tax1 <- one$tax; boot1 <- one$boot

# ---- ② 分块 ----
say("\n[2/2] 分块 assignTaxonomy ...")
chunks <- split_ref(REF, got, N_CHUNK, tmpdir)
say("  已切出 ", length(chunks), " 块: ", paste(basename(chunks), collapse = " "))
resC <- vector("list", length(chunks))
for (i in seq_along(chunks)) {
  t0 <- Sys.time()
  resC[[i]] <- assignTaxonomy(seqtab, chunks[i], multithread = THREADS,
                              minBoot = MINBOOT, tryRC = TRYRC,
                              outputBootstraps = TRUE, verbose = FALSE)
  say(sprintf("  块 %d: %.1f 秒", i, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}

# ---- 合并: 对每个 ASV, 在 K 个候选里挑 ----
# 候选评价 = (达到的最深级数, 该级 bootstrap)。assignTaxonomy 已按 minBoot 把不够的级置 NA,
# 所以"最深非 NA 级"就是它给的结论深度。
depth_of <- function(tax_row, boot_row) {
  ok <- which(!is.na(tax_row))
  if (!length(ok)) return(c(d = 0L, b = -1))
  d <- max(ok); c(d = d, b = boot_row[d])
}
nA <- nrow(tax1)
for (i in seq(nA)) {
  best_d <- 0L; best_b <- -1; best_j <- 1L
  for (j in seq_along(resC)) {
    g <- depth_of(resC[[j]]$tax[i, ], resC[[j]]$boot[i, ])
    if (g[["d"]] > best_d || (g[["d"]] == best_d && g[["b"]] > best_b)) {
      best_d <- g[["d"]]; best_b <- g[["b"]]; best_j <- j
    }
  }
  if (best_d > 0) tax1[i, seq_len(best_d)] <- resC[[best_j]]$tax[i, seq_len(best_d)]
  else tax1[i, ] <- NA_character_
}

# ---- 一致性 ----
say("\n===== 一致性 (逐 ASV, 逐级) =====")
agree <- rep(TRUE, nA)
for (r in seq_len(ncol(one$tax))) {
  o <- one$tax[, r]        # 原始一次性结果
  m <- tax1[, r]           # 分块合并结果
  same <- (is.na(o) & is.na(m)) | (!is.na(o) & !is.na(m) & o == m)
  agree <- agree & same
  say(sprintf("  %-10s 一致 %6d / %6d  (%.2f%%)",
              colnames(one$tax)[r], sum(same), nA, 100 * sum(same) / nA))
}
say(sprintf("\n**逐 ASV 全级完全一致**: %d / %d  (%.2f%%)", sum(agree), nA, 100 * sum(agree) / nA))

gi <- which(colnames(one$tax) == "Genus")
if (length(gi) == 1) {
  o <- one$tax[, gi]; m <- tax1[, gi]
  same <- (is.na(o) & is.na(m)) | (!is.na(o) & !is.na(m) & o == m)
  say(sprintf("**属级一致**: %d / %d  (%.2f%%)", sum(same), nA, 100 * sum(same) / nA))
}

# ---- 偏倚方向: 这是本脚本真正要回答的问题 ----
# 若"分块抬高 bootstrap"的判断成立, 分块结果应**系统性更深**(通过了更多级),
# 且深出来的部分应集中在 Genus 之下的种级。反过来若两侧深浅差不多, 说明偏倚可忽略。
d1 <- apply(one$tax, 1, function(z) { ok <- which(!is.na(z)); if (length(ok)) max(ok) else 0L })
dm <- apply(tax1,    1, function(z) { ok <- which(!is.na(z)); if (length(ok)) max(ok) else 0L })
say("\n===== 偏倚方向 (分块合并 vs 一次性) =====")
say(sprintf("  分块更深: %6d  (%.2f%%)   <- 偏倚存在的证据", sum(dm > d1), 100 * sum(dm > d1) / nA))
say(sprintf("  深浅相同: %6d  (%.2f%%)", sum(dm == d1), 100 * sum(dm == d1) / nA))
say(sprintf("  分块更浅: %6d  (%.2f%%)", sum(dm < d1), 100 * sum(dm < d1) / nA))
say(sprintf("  平均级数: 一次性 %.3f  分块 %.3f", mean(d1), mean(dm)))
# 只有一侧非 NA 的级数差 (更直接反映"多报出来的级")
if (!is.null(one$boot) && !is.null(resC[[1]]$boot)) {
  bg <- which(colnames(one$tax) == "Genus")
  if (length(bg) == 1) {
    bo <- one$boot[, bg]
    # 取合并时实际选中的那一块的 boot
    bsel <- numeric(nA)
    for (i in seq(nA)) {
      best_d <- 0L; best_b <- -1; best_j <- 1L
      for (j in seq_along(resC)) {
        g <- depth_of(resC[[j]]$tax[i, ], resC[[j]]$boot[i, ])
        if (g[["d"]] > best_d || (g[["d"]] == best_d && g[["b"]] > best_b)) {
          best_d <- g[["d"]]; best_b <- g[["b"]]; best_j <- j
        }
      }
      bsel[i] <- resC[[best_j]]$boot[i, bg]
    }
    ok <- !is.na(bo) & !is.na(bsel)
    say(sprintf("  属级 bootstrap 均值: 一次性 %.1f  分块 %.1f  (配对可比的 %d 个 ASV)",
                mean(bo[ok]), mean(bsel[ok]), sum(ok)))
    say(sprintf("  分块 bootstrap 更高者: %d / %d  (%.1f%%)  <- 抬高偏倚的直接证据",
                sum(bsel[ok] > bo[ok]), sum(ok), 100 * sum(bsel[ok] > bo[ok]) / sum(ok)))
  }
}
say("  ⚠️ 本验证的参考规模只缩小 ", N_CHUNK, " 倍, 而真实用法缩小 ",
    sprintf("%.1f", 438185 / 50000), " 倍 -> 上面测到的是真实偏倚的**下界**。")

bad <- which(!agree)
if (length(bad)) {
  say(sprintf("\n不一致样例 (最多 15 个, 共 %d 个):", length(bad)))
  for (i in head(bad, 15)) {
    say("  ASV: ", substr(rownames(one$tax)[i], 1, 60), "...")
    say("    一次性: ", paste(ifelse(is.na(one$tax[i, ]), "NA", one$tax[i, ]), collapse = " | "))
    say("    分块合并: ", paste(ifelse(is.na(tax1[i, ]), "NA", tax1[i, ]), collapse = " | "))
  }
} else {
  say("\n**本次规模下没有任何不一致** —— 但注意: 这只是偏倚在 3 倍缩小下的下界,",
      "不能外推成'全库分块也一致'。是否可用分块, 须结合上面的偏倚方向一并判断。")
}

saveRDS(list(one = one$tax, merged = tax1, agree = agree),
        paste0(OUTPRE, "_compare.rds"))
say("\n结束: ", format(Sys.time()))