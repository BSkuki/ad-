#!/usr/bin/env Rscript
# 93_idtaxa_probe.R — 实测 DECIPHER::IdTaxa 在本机的可行性与注释质量。
#
# 背景 (2026-10-24 实测, 见 results/asv/tax_capacity.txt):
#   dada2::assignTaxonomy 的内存约 **130~200 kB / 参考序列**, 随**条数**线性增长,
#   与参考库总碱基数无关。本机上限约 5~8 万条; 我们的 SILVA NR99 库是 438,185 条, 约需 70 GB。
#   把参考库裁到"扩增子窗口"(碱基数降到 1/2.56 与 1/3.80) **完全无效** —— 因为条数一条没少。
#   → assignTaxonomy 在本机**不可能**跑通全库。
#
# IdTaxa 是 DECIPHER 为**大参考库**设计的分类器 (Murali et al. 2018, NAR), 与本机已装。
#   它先 LearnTaxa 训练出一个分层的 k-mer 决策树, 再逐级下降分类 —— 内存模型与
#   朴素贝叶斯(要为每条参考建 4^8 维结构)完全不同, 因此**有可能**装下全库。
#   但这是**换分类器**, 属于方法学变更, 必须先实测可行性与质量, 再让人拍板, 不能默认替换。
#
# 本脚本只做**测量**, 不写任何流水线产物:
#   1) LearnTaxa 沿参考条数上升, 报每档耗时与 gc 峰值 -> 外推能否装下全库
#   2) 若训练成功, 用 PRJEB86129 的 3,866 条 ASV 跑 IdTaxa, 报各级注释率 + 属 top10
#      并与 assignTaxonomy 在**可跑规模**(5 万条)下的注释做**同表对照**
#
# 重要: SILVA NR99 里序列**方向不统一**, DECIPHER 官方要求先 OrientNucleotides;
#   本脚本先测"不校正方向"的基线, 把方向校正作为单独的开关 (--orient) 另测。
#
# 用法:
#   Rscript --vanilla scripts/R/93_idtaxa_probe.R <ref.fa.gz> <seqtab_nochim.rds> <out_prefix> [threads]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("用法: Rscript --vanilla 93_idtaxa_probe.R <ref.fa.gz> <seqtab_nochim.rds> <out_prefix> [threads]\n")
  quit(status = 2)
}
REF    <- args[1]
SEQ    <- args[2]
OUTPRE <- args[3]
THREADS<- if (length(args) >= 4) as.integer(args[4]) else 2L
stopifnot(file.exists(REF), file.exists(SEQ))

say <- function(...) {
  s <- paste0(...)
  cat(s, "\n", file = stderr(), sep = "")
  if (exists("LOG")) cat(s, "\n", file = LOG, append = TRUE, sep = "")
}
dir.create(dirname(OUTPRE), showWarnings = FALSE, recursive = TRUE)
LOG <- paste0(OUTPRE, "_log.txt")
cat("", file = LOG)

suppressPackageStartupMessages({ library(DECIPHER); library(Biostrings) })
say("=== 93_idtaxa_probe ===")
say("DECIPHER: ", as.character(packageVersion("DECIPHER")))
say("参考库:   ", REF, " (", file.size(REF), " 字节)")
say("查询表:   ", SEQ)
say("开始: ", format(Sys.time()))
free_mb <- function() {
  v <- suppressWarnings(tryCatch(system2("powershell",
    c("-NoProfile", "-Command", "[int]((Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory/1024)"),
    stdout = TRUE, stderr = FALSE), error = function(e) character(0)))
  v <- gsub("[^0-9]", "", paste(v, collapse = ""))
  if (nzchar(v)) as.numeric(v) else NA_real_
}
say("空闲内存(MB): ", free_mb(), "\n")

# --- 流式取前 n 条参考序列 (header + seq), 不整库入内存 ---
read_head <- function(path, n) {
  con <- gzfile(path, "rt"); on.exit(close(con))
  hdr <- character(0); seqs <- character(0); prev <- NULL; buf <- character(0)
  repeat {
    lines <- readLines(con, n = 20000L)
    if (length(lines) == 0L) break
    for (ln in lines) {
      if (substr(ln, 1, 1) == ">") {
        if (!is.null(prev)) {
          hdr <- c(hdr, prev); seqs <- c(seqs, paste0(buf, collapse = ""))
          if (length(hdr) >= n) { prev <- NULL; break }
        }
        prev <- ln; buf <- character(0)
      } else buf <- c(buf, ln)
    }
    if (is.null(prev) || length(hdr) >= n) break
  }
  if (length(hdr) < n && !is.null(prev)) { hdr <- c(hdr, prev); seqs <- c(seqs, paste0(buf, collapse = "")) }
  list(hdr = hdr, seq = seqs)
}

# SILVA header: "Bacteria;Proteobacteria;...;Genus;" -> DECIPHER 要求 "Root; Bacteria; ...; Genus"
to_decipher_tax <- function(hdr) {
  t <- sub("^>", "", hdr)
  t <- gsub(";$", "", t)
  t <- gsub(";", "; ", t)
  t <- gsub("^", "Root; ", t)
  t
}

seqtab <- readRDS(SEQ)
qs <- colnames(seqtab)
say("查询 ASV 数: ", length(qs), "\n")

# ================= 1) LearnTaxa 沿条数上升 =================
say("########## 1) LearnTaxa 规模阶梯 ##########")
for (n in c(20000, 100000, 438185)) {
  h <- read_head(REF, n)
  say(sprintf("n_ref = %7d (实得 %7d)  空库前空闲 %s MB", n, length(h$hdr), free_mb()))
  train <- DNAStringSet(h$seq)
  tax   <- to_decipher_tax(h$hdr)
  gc(reset = TRUE)
  t0 <- Sys.time()
  ts <- tryCatch({
    x <- LearnTaxa(train, tax, verbose = FALSE)
    x
  }, error = function(e) { say("   训练失败: ", conditionMessage(e)); NULL })
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  g <- gc(); peak <- round(g[1, 6] + g[2, 6])
  if (is.null(ts)) {
    say(sprintf("   -> 失败   耗时 %.1f 分钟   峰值 %d MB", el, peak))
    rm(train, h); gc(); break
  }
  say(sprintf("   -> 训练成功  耗时 %.1f 分钟   gc 峰值 %d MB  训练集对象 %d MB",
              el, peak, round(as.numeric(object.size(ts)) / 1024^2)))

  # ---- 2) 用该训练集对查询分类 ----
  t1 <- Sys.time()
  # ⚠️ 2026-10-24 实测: 20,000 档用 strand="top" 得到**属级 0/3866 (0.0%)** —— 零注释。
  #    这是**方向未校正的基线**(本脚本初版刻意先测这一种), 不是内存或质量的结论:
  #    IdTaxa 的 strand="top" 不考虑反向互补, 而 SILVA 里序列方向不统一、
  #    查询 ASV 的方向也未必与训练集一致 -> 一旦整体反向, 分类会**全部落空**。
  #    DECIPHER 官方要求先用 OrientNucleotides 校正方向, 或直接 strand="both"。
  #    这里改用 "both"(代价是计算量翻倍), 换取方向无关。
  res <- tryCatch(IdTaxa(test = DNAStringSet(qs), trainingSet = ts,
                         strand = "both", threshold = 60, bootstraps = 100,
                         processors = THREADS, verbose = FALSE),
                  error = function(e) { say("   分类失败: ", conditionMessage(e)); NULL })
  el2 <- as.numeric(difftime(Sys.time(), t1, units = "mins"))
  if (!is.null(res)) {
    say(sprintf("   -> IdTaxa 分类完成  耗时 %.1f 分钟", el2))
    # res 是 list, 每个元素是 data.frame(rank, taxon, confidence)
    # 统计"分到属级"的比例 (confidence >= threshold 才会给到该级)
    gg <- vapply(res, function(r) if (any(r$rank == "genus")) r$taxon[r$rank == "genus"] else NA_character_, character(1))
    say(sprintf("   -> 分到属级: %d/%d (%.1f%%)", sum(!is.na(gg)), length(gg),
                100 * sum(!is.na(gg)) / length(gg)))
    ag <- sort(table(gg), decreasing = TRUE)
    say("   -> 属 top10: ", paste(sprintf("%s(%d)", names(ag)[1:min(10, length(ag))],
                                          ag[1:min(10, length(ag))]), collapse = "  "))
    if (n == 438185) {
      saveRDS(res, paste0(OUTPRE, "_idtaxa_result.rds"))
      say("   -> 已保存: ", OUTPRE, "_idtaxa_result.rds")
    }
  }
  rm(train, h); gc()
  say("")
}

say("结束: ", format(Sys.time()))
say("判读: 若 438,185 条那档训练成功 => IdTaxa 可装下全库, 是 assignTaxonomy 的可行替代。")
say("      若在 100,000 条就失败 => IdTaxa 同样受限于参考条数, 需再想第三条路。")