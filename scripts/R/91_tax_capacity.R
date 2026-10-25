#!/usr/bin/env Rscript
# 91_tax_capacity.R — 测出 assignTaxonomy 在本机能承受的**参考库条数**与**查询表规模**上限。
#
# 为什么需要这一步 (2026-10-24 实测得到的硬事实):
#   把参考库碱基数裁到 1/2.56 (V3-V4 库) 与 1/3.80 (V4 库) 之后, assignTaxonomy **仍然**
#   在 ~25 秒内 `Error: Memory allocation failed.`, 与全长库一模一样。
#   → 内存需求**不随参考库总碱基数缩放**。原来"裁掉窗口外的 k-mer 就能救"的模型是错的。
#
# 从 assignTaxonomy 的 R 源码 (本机 dada2 1.30.0) 看, 唯一吃内存的是:
#     C_assign_taxonomy2(seqs, rc(seqs), refs, ref.to.genus, tax.mat.int, tryRC, verbose)
#   它要为**参考**与**查询**各建 k-mer 结构(维度 4^8 = 65536)。裁剪只减"参考每条的长度",
#   **不减参考条数, 也不减查询 ASV 数** —— 这就是裁剪无效的原因。
#
# 两种候选模型, 本脚本的**全部目的就是把它们分开**:
#   H1  峰值 ∝ 参考条数 n_ref           (与查询无关)
#   H2  峰值 ∝ n_ref × n_query          (稠密交叉项)
# 判据: 用**极小查询**(200 ASV)沿 n_ref 阶梯上升 ——
#   若全库 438,185 条能过 => H1 被否, 说明查询侧参与 => 支持 H2。
#   若在小条数就挂        => 支持 H1。
# 随后再做**查询阶梯**(固定全库, 沿 n_query 上升)交叉印证。
#
# 为什么要多这一步而不是直接改流水线: 结论决定**该切参考库还是该切查询表**,
#   切错方向会白跑几小时。M1 = 沿 n_ref 上升; M2 = 固定全库沿 n_query 上升。
#
# 产物: results/asv/tax_capacity.txt (写 stderr 同时也写文件; stderr 无缓冲,
#       万一随后崩掉, 已打印的档位不会丢)
#
# 用法: Rscript --vanilla scripts/R/91_tax_capacity.R <ref.fa.gz> <seqtab_nochim.rds> [out.txt]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  cat("用法: Rscript --vanilla 91_tax_capacity.R <ref.fa.gz> <seqtab_nochim.rds> [out.txt]\n")
  quit(status = 2)
}
REF  <- args[1]
SEQ  <- args[2]
OUT  <- if (length(args) >= 3) args[3] else "results/asv/tax_capacity.txt"
stopifnot(file.exists(REF), file.exists(SEQ))

say <- function(...) {
  s <- paste0(...)
  cat(s, "\n", file = stderr(), sep = "")            # stderr 无缓冲
  cat(s, "\n", file = OUT, append = TRUE, sep = "")
}

suppressPackageStartupMessages(library(dada2))
say("=== 91_tax_capacity: assignTaxonomy 容量上限 ===")
say("R: ", R.version.string, " | 指针 ", .Machine$sizeof.pointer, " 字节")
say("参考库: ", REF, " (", file.size(REF), " 字节)")
say("查询表: ", SEQ)
say("开始: ", format(Sys.time()), "\n")

seqtab <- readRDS(SEQ)
say("原始查询表: ", nrow(seqtab), " 样本 x ", ncol(seqtab), " ASV")

# 取前 n 条参考序列写成临时 fasta。**分块读**, 不整库读进 R (否则自己先吃满内存)。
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
  if (got < n && !is.null(prev)) {
    writeLines(c(prev, paste0(buf, collapse = "")), out); got <- got + 1L
  }
  got
}

try_one <- function(sub, refpath, mt = 2L) {
  t0 <- Sys.time()
  res <- tryCatch({
    tx <- assignTaxonomy(sub, refpath, multithread = mt, verbose = FALSE)
    ng <- suppressWarnings(sum(!is.na(tx[, "Genus"])))
    sprintf("通过 (属注释 %d/%d)", ng, nrow(tx))
  }, error = function(e) paste0("失败: ", conditionMessage(e)))
  list(res = res, sec = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

# ============ M1: 固定极小查询 (200 ASV), 沿参考条数上升 ============
N_ASV_TINY <- 200
tiny <- seqtab[seq_len(min(5, nrow(seqtab))),
               seq_len(min(N_ASV_TINY, ncol(seqtab))), drop = FALSE]
say("\n########## M1: 固定极小查询 ", nrow(tiny), " 样本 x ", ncol(tiny),
    " ASV, 沿参考库条数上升 ##########", sep = "")

ladder_ref <- c(1000, 5000, 20000, 50000, 100000, 200000, 438185)
ref_fail <- NA_integer_
for (n in ladder_ref) {
  tmp <- tempfile(fileext = ".fa")
  got <- read_head(REF, n, tmp)
  if (got == 0L) { say(sprintf("n_ref = %7d  读不到序列, 跳过", n)); file.remove(tmp); next }
  r <- try_one(tiny, tmp)
  say(sprintf("n_ref = %7d (实得 %7d)  %6.1f 秒  %s", n, got, r$sec, r$res))
  file.remove(tmp)
  if (grepl("^失败", r$res)) { ref_fail <- got; break }
}
say(">>> M1 结论: ",
    if (is.na(ref_fail)) paste0("全库 ", max(ladder_ref), " 条 + 极小查询 **通过** => H1(峰值∝n_ref) 被否, 查询侧参与")
    else paste0("上限落在 ", ref_fail, " 条处 => 支持 H1"))

# ============ M2: 固定全库参考, 沿查询 ASV 数上升 ============
say("\n########## M2: 固定全库参考, 沿查询 ASV 数上升 ##########")
tmpfull <- tempfile(fileext = ".fa")
ntot <- read_head(REF, 1e9, tmpfull)
say("已写出全库临时 fasta: ", ntot, " 条")

q_fail <- NA_integer_
for (na in c(200, 1000, 2000, 4000, 8000, 16000)) {
  if (na > ncol(seqtab)) break
  sub <- seqtab[seq_len(min(5, nrow(seqtab))), seq_len(na), drop = FALSE]
  r <- try_one(sub, tmpfull)
  say(sprintf("n_query = %6d ASV  %6.1f 秒  %s", na, r$sec, r$res))
  if (grepl("^失败", r$res)) { q_fail <- na; break }
}
file.remove(tmpfull)
say(">>> M2 结论: ",
    if (is.na(q_fail)) "超大查询均通过"
    else paste0("查询上限落在 ", q_fail, " ASV 处"))

say("\n结束: ", format(Sys.time()))
say("判读: 若 M1 全通过而 M2 在小查询数就挂 => 峰值 ∝ n_ref x n_query (H2),",
    " 修法是**切查询表**(分块调用), 不是切参考库。")
say("      若 M1 在小条数就挂              => 峰值 ∝ n_ref (H1), 修法是**切参考库条数**。")