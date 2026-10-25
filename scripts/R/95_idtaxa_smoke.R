#!/usr/bin/env Rscript
# 95_idtaxa_smoke.R — IdTaxa 后端冒烟测试 (走**与生产完全相同**的 lib_idtaxa.R)。
#
# 目的 (都不涉及本课题的最终数值):
#   (1) 确认官方预训练集能 load、能识别出 Taxa 对象、**秩名齐不齐、最深到不到种** ——
#       最后一条是本课题的要害: 若最深只到 genus, 则这个后端撑不起种水平分析。
#   (2) 用同一批真实 ASV 跑一遍, 确认每一级的注释率都**非零**且呈"越深越低"的正常形状,
#       并确认输出形状与 assignTaxonomy 一致 (这是下游 22 号脚本不出静默错位的前提)。
#   (3) 顺便回答 93 号探测留下的疑问: `strand="top"` 与 `"both"` 差多少。
#       注意 SILVA 库内序列方向并不统一, 生产**必须**用 both。
#
# ⚠️ 本脚本报出的注释率**不是**本课题的结论, 只用于验证通路。
# ⚠️ 自训练路径 (LearnTaxa) **不在本脚本里**: 实测不传 rank=(taxid data.frame) 时 ts$ranks 为空,
#    输出无名, 而 SILVA 路径不等长 -> 位置法会错位。故自训练要另配 taxid, 不属于冒烟范围。
#
# 用法:
#   Rscript --vanilla scripts/R/95_idtaxa_smoke.R <ts.RData> <seqtab_nochim.rds> \
#           <out_prefix> [threads=2] [n_top=500]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("用法: Rscript --vanilla 95_idtaxa_smoke.R <ts.RData> <seqtab.rds> <out_prefix> [threads=2] [n_top=500]\n")
  quit(status = 2)
}
TS_RDATA <- args[1]; SEQ <- args[2]; OUTPRE <- args[3]
THREADS  <- if (length(args) >= 4) as.integer(args[4]) else 2L
N_TOP    <- if (length(args) >= 5) as.integer(args[5]) else 500L

dir.create(dirname(OUTPRE), showWarnings = FALSE, recursive = TRUE)
LOG <- paste0(OUTPRE, "_log.txt"); cat("", file = LOG)
say <- function(...) {
  s <- paste0(...); cat(s, "\n", sep = ""); cat(s, "\n", sep = "", file = LOG, append = TRUE)
}

suppressPackageStartupMessages(library(Biostrings))
suppressPackageStartupMessages(library(DECIPHER))
# 与生产代码共用同一份后端 —— 测的就是要用的
SCRIPT_DIR <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(SCRIPT_DIR, "lib_idtaxa.R"))

say("=== 95_idtaxa_smoke ===")
say("训练集: ", TS_RDATA)
say("查询表: ", SEQ)
say("线程 ", THREADS, " | top 对照用 ", N_TOP, " 条")
say("开始: ", format(Sys.time()))

if (!file.exists(TS_RDATA)) stop("找不到训练集: ", TS_RDATA)

# ---------- (1) 载入并体检 ----------
gc(reset = TRUE); t0 <- Sys.time()
ts <- load_idtaxa_ts(TS_RDATA, verbose = TRUE)
say(sprintf("载入用时 %.2f 分钟; gc 峰值 %d MB; 对象 %d MB",
            as.numeric(difftime(Sys.time(), t0, units = "mins")),
            { g <- gc(); round(g[1, 6] + g[2, 6]) },
            round(as.numeric(object.size(ts)) / 1024^2)))
say("训练集对象成员: ", paste(names(ts), collapse = ", "))
if (!is.null(ts$taxonomy)) {
  say(sprintf("taxonomy 元素数: %d (应为训练序列条数)", length(ts$taxonomy)))
  say("taxonomy 前两条:\n  ", ts$taxonomy[1], "\n  ", ts$taxonomy[2])
}
say("ts$ranks 长度: ", length(ts$ranks))

# ---------- (2) 生产路径: 全量 ASV, strand=both ----------
seqtab <- readRDS(SEQ)
say(sprintf("查询表: %d 样本 x %d ASV", nrow(seqtab), ncol(seqtab)))

say("\n----- strand = both (生产设置) -----")
m_both <- tryCatch(idtaxa_assign(seqtab, ts, threads = THREADS, threshold = 60,
                                 strand = "both", verbose = TRUE),
                   error = function(e) { say("  失败: ", conditionMessage(e)); NULL })

# ---------- (3) 方向对照: 只取前 N_TOP 条, 省时间 ----------
say(sprintf("\n----- strand = top (仅前 %d 条 ASV, 作对照) -----", N_TOP))
sub <- seqtab[, seq_len(min(N_TOP, ncol(seqtab))), drop = FALSE]
m_top <- tryCatch(idtaxa_assign(sub, ts, threads = THREADS, threshold = 60,
                                strand = "top", verbose = TRUE),
                  error = function(e) { say("  失败: ", conditionMessage(e)); NULL })

# ---------- 汇总 ----------
say("\n===== 各级注释率 (strand=both, 生产设置) =====")
if (!is.null(m_both)) {
  for (k in seq_len(ncol(m_both))) {
    ok <- !is.na(m_both[, k])
    say(sprintf("  %-8s 有值 %6d / %6d (%5.1f%%)   read 加权 %5.1f%%", colnames(m_both)[k],
                sum(ok), nrow(m_both), 100 * sum(ok) / nrow(m_both),
                100 * sum(seqtab[, ok, drop = FALSE]) / sum(seqtab)))
  }
  say(sprintf("  形状自检: rownames 等于 ASV 序列? %s ; 列名 %s",
              identical(rownames(m_both), colnames(seqtab)),
              paste(colnames(m_both), collapse = "/")))
  saveRDS(m_both, paste0(OUTPRE, "_taxa_both.rds"))
}

if (!is.null(m_top) && !is.null(m_both)) {
  say("\n===== strand 对照 (同一训练集, 同一批 ASV 的前若干条) =====")
  b <- m_both[rownames(m_top), , drop = FALSE]
  for (k in seq_len(ncol(b))) {
    a <- !is.na(m_top[, k]); d <- !is.na(b[, k])
    say(sprintf("  %-8s top %5.1f%%  both %5.1f%%   仅 top 有 %d, 仅 both 有 %d",
                colnames(b)[k], 100 * sum(a) / length(a), 100 * sum(d) / length(d),
                sum(a & !d), sum(!a & d)))
  }
  gi <- match("Genus", colnames(b))
  if (!is.na(gi)) {
    a <- m_top[, gi]; d <- b[, gi]
    ok <- !is.na(a) & !is.na(d)
    say(sprintf("  属名两者皆非空时相同者: %d / %d", sum(a[ok] == d[ok]), sum(ok)))
  }
  say("  (若 top 明显更差, 说明方向未校正会实质性掉注释 —— 生产必须用 both)")
}
say("\n⚠️ 上面这些比例**不是**课题结论, 只用于验证通路。")
say("结束: ", format(Sys.time()))