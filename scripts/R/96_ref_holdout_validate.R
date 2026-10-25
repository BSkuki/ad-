#!/usr/bin/env Rscript
# 96_ref_holdout_validate.R — 验证"规则 A 压缩参考库"在**检索层面**损失了多少。
#
# 为什么必须做这一步:
#   assignTaxonomy 有硬内存墙 (约 130~200 kB/参考序列), 全库 438,185 条需约 70 GB, 本机装不下。
#   规则 A 把库压到 21,087 条 (保 100% 属名 + 100% 种名), 这是 ②′ 路线的基础。
#   但**留一条代表**意味着查询与该种其他株共享的 8-mer 变少, 可能被误判到**别的属**
#   —— 这正是本课题要的种水平上最怕的失败模式。故必须量化, 未通过则此路线不上。
#
# 设计 (要说清, 否则数字没有意义):
#   - 从全库随机抽查询, 它们**自己的分类学标签**当真相。
#   - 查询一律**裁到扩增子窗口** (模拟真实 ASV 是片段, 而参考是全长) ——
#     若不裁, 全长查询共享的 8-mer 多得多, 会把准确率**虚高**, 验证就失去意义。
#   - 两个参考库都要**剔除与查询逐字相同的序列** (否则精确匹配泄漏, 结果毫无意义)。
#   - 对照两组:
#       (1) 规则 A 压缩库 (分类学感知)
#       (2) **同样条数**的随机子集 (蓄水池抽样; **绝不能用"每 N 条取一条"** ——
#           SILVA 库是按分类学排序的, 等距抽样会系统性偏向某些类群, 对照就废了)
#     两组条数相同 -> 差异只能归因于"挑代表的方式", 而不是库大小。
#   - 指标: 属级"命中 / 空 / 判错(串到别的属)" 与 种级精确命中率。
#     "判错"比"空"更危险 (空可解释为分辨率不足, 错会直接污染下游富集分析)。
#
# 性能注意 (踩过): 起初对**每条记录**都跑正则裁窗口 -> 43.8 万次正则调用, 太慢。
#   改为**先随机抽样、再只对抽中的几百条裁窗口**, 采样阶段不做任何字符串解析。
#
# 用法:
#   Rscript --vanilla scripts/R/96_ref_holdout_validate.R <full_ref.fa.gz> <compressA.fa.gz> \
#           <out_prefix> [n_holdout=800] [threads=4] [seed=1] [n_random=0(同压缩库条数)] [run_random=1]
#
# 输出:
#   <out_prefix>_report.txt   最终对照表 (人读)
#   <out_prefix>_truth.tsv    查询的真相标签与两组判定 (可复查)
#   <out_prefix>_called.rds   两组原始 assignTaxonomy 输出

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("用法: Rscript --vanilla 96_ref_holdout_validate.R <full_ref.fa.gz> <compressA.fa.gz> <out_prefix>",
      "[n_holdout=800] [threads=4] [seed=1] [n_random=0] [run_random=1]\n")
  quit(status = 2)
}
FULL <- args[1]; COMP <- args[2]; OUTPRE <- args[3]
N_HOLD   <- if (length(args) >= 4) as.integer(args[4]) else 800L
THREADS  <- if (length(args) >= 5) as.integer(args[5]) else 4L
SEED     <- if (length(args) >= 6) as.integer(args[6]) else 1L
N_RAND   <- if (length(args) >= 7) as.integer(args[7]) else 0L
RUN_RAND <- !(length(args) >= 8 && args[8] == "0")
DEDUP_WIN <- !(length(args) >= 9 && args[9] == "0")   # 查询按窗口去重 (默认开; 关掉可复现旧数)
set.seed(SEED)

dir.create(dirname(OUTPRE), showWarnings = FALSE, recursive = TRUE)
LOG <- paste0(OUTPRE, "_log.txt"); cat("", file = LOG)
say <- function(...) {
  s <- paste0(...); cat(s, "\n", sep = "")
  cat(s, "\n", sep = "", file = LOG, append = TRUE)
}
suppressPackageStartupMessages(library(Biostrings))
suppressPackageStartupMessages(library(dada2))

# ---------- 与 32_trim_ref_region.py / 35_build_compressed_ref.py **同一套锚点** ----------
F515     <- "GTG[CT]CAGC[AC]GCCGCGGTAA"
F515CORE <- "CCAGCAGCCGCGGTAA"
F341     <- "CCTACGGG[ACGT]GGC[AT]GCAG"
R806FULL <- "ATTAGA[AT]ACCC[ACGT][ACGT]GTAGTCC"
R806WIDE <- "ATTAGA[AT]ACCC"
R806CORE <- "GTAGTCC"
LEN_MIN <- 150; LEN_MAX <- 700
# 占位串表。★ 首跑漏了 "organism" -> "uncultured organism" 的末位词被当成了有效种名 (q23/q46),
#   真值侧凭空多出几条"种", 分母虚高。补上。
PLACE <- c("uncultured", "unidentified", "bacterium", "bacteria", "sp", "spp", "metagenome",
           "environmental", "unknown", "cf", "aff", "symbiont", "organism", "endosymbiont")

levels_of <- function(hdr) {
  p <- strsplit(sub("^>", "", hdr), ";", fixed = TRUE)[[1]]
  while (length(p) && p[length(p)] == "") p <- p[-length(p)]
  p
}
genus_of <- function(p) if (length(p) >= 6) trimws(p[6]) else ""

#' 种级字段 -> 种加词。**真值与预报必须都走这一个口子。**
#' 首跑 0.0% 的根因就在这: 真值侧只取种加词 ("coli"), 预报侧 assignTaxonomy 返回完整种级
#' 字段 ("Escherichia coli"), 而 canon_name() 直接拼接比较 -> 永远不相等。不是生物学结论。
#' SILVA 的写法很杂: "coli" / "Escherichia coli" / "Nostoc sp. MGCY297" / "uncultured organism"。
epithet_of <- function(field) {
  if (length(field) != 1L || is.na(field) || !nzchar(trimws(field))) return(NA_character_)
  t <- strsplit(trimws(field), "[[:space:]]+")[[1]]
  if (!length(t)) return(NA_character_)
  w <- tolower(sub("\\.$", "", t[length(t)]))
  w <- gsub("^\\[|\\]$", "", w)
  if (w %in% PLACE || !grepl("^[a-z][a-z-]{2,}$", w)) return(NA_character_)   # 株号如 MGCY297 在此被挡掉
  w
}

species_of <- function(p) {          # L2 口径, 与 §4.5 / 35 号一致: 只认"两词双名"字段
  if (length(p) < 7) return(NA_character_)
  t <- strsplit(trimws(p[7]), "[[:space:]]+")[[1]]
  if (length(t) != 2) return(NA_character_)
  epithet_of(t[2])
}
window_of <- function(s) {           # 终点锚三级特异性优先
  m <- regexpr(F515, s, perl = TRUE)
  if (m < 0) m <- regexpr(F515CORE, s, perl = TRUE)
  if (m < 0) m <- regexpr(F341, s, perl = TRUE)
  if (m < 0) return(NA_character_)
  f <- as.integer(m)
  tail_str <- substr(s, f + 1L, nchar(s))
  for (pt in list(c(R806FULL, "0"), c(R806WIDE, "8"), c(R806CORE, "0"))) {
    r <- regexpr(pt[1], tail_str, perl = TRUE)
    if (r > 0) {
      end <- f + as.integer(r) + attr(r, "match.length") - 1L + as.integer(pt[2])
      if (end - f + 1L >= LEN_MIN && end - f + 1L <= LEN_MAX) return(substr(s, f, end))
    }
  }
  NA_character_
}

#' 流式遍历 fasta(.gz), 对每条记录调用 fn(hdr, seq); 分块读行以降低开销
iter_recs <- function(path, fn) {
  con <- gzfile(path, "rt"); on.exit(close(con))
  hdr <- NULL; buf <- character(0); n <- 0L
  repeat {
    lines <- readLines(con, n = 200000L)
    if (length(lines) == 0L) break
    idx <- which(substr(lines, 1L, 1L) == ">")
    if (length(idx)) {
      if (!is.null(hdr)) {
        extra <- if (idx[1] > 1L) lines[seq_len(idx[1] - 1L)] else character(0)
        fn(hdr, paste0(c(buf, extra), collapse = "")); n <- n + 1L
      }
      for (k in seq_along(idx)) {
        s <- idx[k] + 1L
        e <- if (k < length(idx)) idx[k + 1L] - 1L else length(lines)
        if (k < length(idx)) {
          fn(lines[idx[k]], paste0(lines[seq.int(s, e)], collapse = "")); n <- n + 1L
        } else {
          hdr <- lines[idx[k]]; buf <- if (s <= e) lines[seq.int(s, e)] else character(0)
        }
      }
    } else buf <- c(buf, lines)
  }
  if (!is.null(hdr)) { fn(hdr, paste0(buf, collapse = "")); n <- n + 1L }
  n
}

write_fa <- function(path, hdrs, seqs) {
  con <- file(path, "wt"); on.exit(close(con))
  for (i in seq_along(hdrs)) {
    writeLines(hdrs[i], con)
    s <- seqs[i]
    for (j in seq(1L, nchar(s), by = 70L))
      writeLines(substr(s, j, min(j + 69L, nchar(s))), con)
  }
}

canon_name <- function(g, sp) {      # 与 25/26/29 号脚本同源的归一化
  x <- tolower(paste(g, sp))
  gsub("[^a-z0-9]", "", x)
}

# ================= 第一遍: 随机抽查询 (不做解析, 只抽样) =================
say("=== 96_ref_holdout_validate ===")
say("全库: ", FULL, "\n压缩库: ", COMP)
say(sprintf("留出 %d 条 | 线程 %d | 种子 %d | 随机对照 %s | 查询按窗口去重 %s",
            N_HOLD, THREADS, SEED, if (RUN_RAND) "开" else "关", if (DEDUP_WIN) "开" else "关"))
say("开始: ", format(Sys.time()))

N_SAMPLE <- as.integer(ceiling(N_HOLD * 1.4))   # 多抽一些, 留给"提不出窗口/没属名"的损耗
say(sprintf("\n[第一遍] 从全库随机抽 %d 条记录 (蓄水池抽样, 不解析)...", N_SAMPLE))
sh <- character(0); ss <- character(0); n_all <- 0L
t0 <- Sys.time()
invisible(iter_recs(FULL, function(hd, sq) {
  n_all <<- n_all + 1L
  if (length(sh) < N_SAMPLE) {
    sh[[length(sh) + 1L]] <<- hd; ss[[length(ss) + 1L]] <<- sq
  } else {
    j <- sample.int(n_all, 1L)
    if (j <= N_SAMPLE) { sh[[j]] <<- hd; ss[[j]] <<- sq }
  }
}))
say(sprintf("  全库 %d 条; 抽中 %d 条; 用时 %.1f 分钟",
            n_all, length(sh), as.numeric(difftime(Sys.time(), t0, units = "mins"))))

# ---- 只对抽中的这几百条解析 + 裁窗口 ----
res_h <- character(0); res_s <- character(0); res_g <- character(0); res_sp <- character(0)
res_raw <- character(0)   # ★ 未裁窗口的**原始全长**序列 —— 泄漏检查必须用它
n_nogenus <- 0L; n_nowin <- 0L
for (i in seq_along(sh)) {
  p <- levels_of(sh[i]); g <- genus_of(p)
  if (!nzchar(g)) { n_nogenus <- n_nogenus + 1L; next }
  w <- window_of(ss[i])
  if (is.na(w)) { n_nowin <- n_nowin + 1L; next }
  res_h <- c(res_h, sh[i]); res_s <- c(res_s, w); res_raw <- c(res_raw, ss[i])
  res_g <- c(res_g, g);     res_sp <- c(res_sp, species_of(p))
}
say(sprintf("  可用查询 %d 条 (丢: 无属名 %d, 提不出窗口 %d)",
            length(res_h), n_nogenus, n_nowin))
say(sprintf("  其中带 L2 种名 %d 条 (%.1f%%); 查询窗口长度中位 %d bp",
            sum(!is.na(res_sp)), 100 * sum(!is.na(res_sp)) / length(res_h),
            as.integer(median(nchar(res_s)))))

# ★ 查询去重: 按**窗口**去重。
#   96 的查询是从全库"按条"均匀抽的, 而 SILVA 冗余极重 (平均每种 ~26 条), 于是少数冗余
#   类群贡献了大量近乎相同的查询。不去重的话, 指标会被这些"同一条序列问了很多遍"的样本主导。
#   生产里 ASV 本身是去重的唯一序列, 所以"按窗口去重"比"按条"更贴近实际。
if (DEDUP_WIN) {
  n_before <- length(res_s)
  keep <- !duplicated(res_s)
  res_h <- res_h[keep]; res_s <- res_s[keep]; res_raw <- res_raw[keep]
  res_g <- res_g[keep]; res_sp <- res_sp[keep]
  say(sprintf("  按窗口去重: %d -> %d 条 (重复 %d 条)", n_before, length(res_s), n_before - length(res_s)))
}
if (length(res_h) < 100) stop("可用查询太少 (", length(res_h), "), 验证无意义, 请提高 n_holdout。")

# ★ 泄漏剔除必须按**窗口**做, 不能只按全长。
#   查询是裁到扩增子窗口的, 而**同一个窗口可以由不同的全长记录提供** —— 只比全长序列时,
#   库里那些"窗口与查询逐字相同、但全长不同"的参考不会被剔掉, 于是查询与参考的窗口
#   完全一致, 8-mer 完美命中 -> 分数虚高。这属于**背下了答案**, 不是检索能力。
#   实测: 只按全长剔, 只剔掉 56 条; 按窗口剔, 剔掉的量级完全不同 (见下方两行日志)。
hold_env <- new.env(hash = TRUE, size = 4096L)
for (i in seq_along(res_raw)) assign(res_raw[i], TRUE, envir = hold_env)
has_hold <- function(s) !is.null(get0(s, envir = hold_env, inherits = FALSE))
hold_win <- new.env(hash = TRUE, size = 4096L)
for (w in unique(res_s)) assign(w, TRUE, envir = hold_win)
has_hold_win <- function(s) {
  w <- window_of(s)
  if (is.na(w)) return(FALSE)
  !is.null(get0(w, envir = hold_win, inherits = FALSE))
}

# ================= 组装参考库 =================
say("\n[第二遍] 组装参考库...")
tmpdir <- dirname(OUTPRE)
fa_comp <- file.path(tmpdir, "_refA.fa"); fa_rand <- file.path(tmpdir, "_refR.fa")
fa_q <- file.path(tmpdir, "_queries.fa")

ch <- character(0); cs <- character(0); n_comp_in <- 0L; n_comp_drop <- 0L; n_comp_drop_w <- 0L
invisible(iter_recs(COMP, function(hd, sq) {
  n_comp_in <<- n_comp_in + 1L
  if (has_hold(sq)) { n_comp_drop <<- n_comp_drop + 1L; return(invisible()) }
  if (has_hold_win(sq)) { n_comp_drop_w <<- n_comp_drop_w + 1L; return(invisible()) }
  ch[[length(ch) + 1L]] <<- hd; cs[[length(cs) + 1L]] <<- sq
}))
say(sprintf("  参考库: 读入 %d 条; 因**全长**与查询相同剔除 %d 条; 因**窗口**与查询相同剔除 %d 条 -> 用 %d 条",
            n_comp_in, n_comp_drop, n_comp_drop_w, length(ch)))
write_fa(fa_comp, ch, cs)
n_comp <- length(ch)

if (N_RAND <= 0) N_RAND <- n_comp
if (RUN_RAND) {
  rh <- character(0); rs <- character(0); n_el2 <- 0L
  t1 <- Sys.time()
  invisible(iter_recs(FULL, function(hd, sq) {
    if (has_hold(sq)) return(invisible())
    if (has_hold_win(sq)) return(invisible())
    n_el2 <<- n_el2 + 1L
    if (length(rh) < N_RAND) {
      rh[[length(rh) + 1L]] <<- hd; rs[[length(rs) + 1L]] <<- sq
    } else {
      j <- sample.int(n_el2, 1L)
      if (j <= N_RAND) { rh[[j]] <<- hd; rs[[j]] <<- sq }
    }
  }))
  say(sprintf("  随机对照库: 从 %d 条候选蓄水池抽样 %d 条 (用时 %.1f 分钟)",
              n_el2, length(rh), as.numeric(difftime(Sys.time(), t1, units = "mins"))))
  write_fa(fa_rand, rh, rs)
}

# ★ 库内**有没有**该属/该种, 必须单列出来: 库里根本不存在时答不对, 属于"覆盖缺口",
#   与"检索失败(有参考却判错)"是两回事, 混在一起会把压缩的代价说过头。
lab_sets <- function(hdrs) {
  gv <- character(0); sv <- character(0)
  for (h in hdrs) {
    p <- levels_of(h); g <- genus_of(p)
    if (!nzchar(g)) next
    gv <- c(gv, canon_name(g, ""))
    sp <- species_of(p)
    if (!is.na(sp)) sv <- c(sv, canon_name(g, sp))
  }
  list(g = unique(gv), s = unique(sv))
}
LA <- lab_sets(ch)
say(sprintf("  库内命名空间: 压缩库 属 %d / 种 %d", length(LA$g), length(LA$s)))
LR <- NULL
if (RUN_RAND) { LR <- lab_sets(rh); say(sprintf("                随机库 属 %d / 种 %d",
                                                length(LR$g), length(LR$s))) }

write_fa(fa_q, paste0(">q", seq_along(res_s), " ", res_g, " ",
                      ifelse(is.na(res_sp), "", res_sp)), res_s)

# ================= 两组：assignTaxonomy =================
# 参数与生产 (22_dada2_denoise.R) 保持一致: tryRC=TRUE, minBoot=50
# ★ 参考库必须用**文件路径**传入 (生产也是传路径)。传 DNAStringSet 会走 readFasta 报
#   "unable to find an inherited method for function 'readFasta' for signature DNAStringSet"。
run_at <- function(reffa, tag, n_ref) {
  q <- as.character(readDNAStringSet(fa_q))
  say(sprintf("\n--- assignTaxonomy: %s (参考 %d 条, 查询 %d 条) ---", tag, n_ref, length(q)))
  gc(reset = TRUE); t <- Sys.time()
  ta <- assignTaxonomy(q, reffa, tryRC = TRUE, minBoot = 50, multithread = THREADS,
                       verbose = FALSE)
  el <- as.numeric(difftime(Sys.time(), t, units = "mins")); g <- gc()
  say(sprintf("    用时 %.1f 分钟, gc 峰值 %d MB", el, round(g[1, 6] + g[2, 6])))
  gc()
  ta
}

# 标签用**实际传进来的库名**, 不能硬写"规则 A" —— 换库跑时日志会把规则 B 的结果标成规则 A,
# 而这些日志就是结论的证据。
TAG_COMP <- basename(COMP)
taxA <- run_at(fa_comp, paste0("压缩库 ", TAG_COMP), n_comp)
taxR <- if (RUN_RAND) run_at(fa_rand, "随机同规模对照库", length(rh)) else NULL

# ================= 比对 =================
gcol <- match("Genus", colnames(taxA)); scol <- match("Species", colnames(taxA))
truth_g  <- canon_name(res_g, "")
truth_gs <- ifelse(is.na(res_sp), NA_character_, canon_name(res_g, res_sp))

metric <- function(tax, tag, labs) {
  cg <- if (!is.na(gcol)) tax[, gcol] else rep(NA_character_, nrow(tax))
  cs <- if (!is.na(scol)) tax[, scol] else rep(NA_character_, nrow(tax))
  cg_c <- canon_name(cg, "")
  # ★ 预报侧必须走**同一个**种加词归一化。首跑直接 canon_name(cg, cs) 拿完整双名与真值的
  #   种加词比较 -> 恒不相等 -> 假 0.0%。这一行就是那次错误的修复点。
  e_p  <- vapply(cs, epithet_of, character(1))
  cs_c <- ifelse(is.na(e_p), NA_character_, canon_name(cg, e_p))
  ok_g <- !is.na(cg) & nzchar(cg)
  hit_g <- ok_g & cg_c == truth_g
  wrong_g <- ok_g & cg_c != truth_g
  has_sp <- !is.na(res_sp)
  ok_s <- !is.na(e_p)          # 占位串 ("uncultured organism") 与株号不算"报了种名"
  hit_s <- has_sp & ok_s & !is.na(truth_gs) & cs_c == truth_gs
  # 属对但**种未给出** —— 这是规则 A 的主导失败模式 (属对、种退回 NA)
  gok_nosp <- has_sp & ok_g & cg_c == truth_g & !ok_s
  # 属对但**报了一个错的种** —— 这才是最危险的 (自信地给出错误的种)
  gok_wrongsp <- has_sp & ok_g & cg_c == truth_g & ok_s & !hit_s
  # 库内是否存在该属/该种 -> 分开"覆盖缺口"与"检索失败"
  in_g <- truth_g %in% labs$g
  in_s <- has_sp & (truth_gs %in% labs$s)
  n_g_absent <- sum(!in_g)
  nsp <- sum(has_sp); nsp_in <- sum(in_s)
  # ★ 分层指标: 按真属取平均, 再平均。
  #   96 的查询是"按条"从全库均匀抽的, 而 SILVA 冗余极重 -> 少数冗余属贡献大量查询,
  #   于是"按条"的命中率其实偏向那些在库里冗余度高的类群。按真属分层平均能剥离这个偏倚,
  #   更贴近本项目真正的问题: "出现在样本里的类群, 有多少能被认出来"。
  strat <- function(hit, valid) {
    if (!any(valid)) return(NA_real_)
    m <- tapply(hit[valid], truth_g[valid], mean)
    c(mean = mean(hit[valid]), n_genus = length(m), by_genus = mean(m))
  }
  sg <- strat(hit_g, rep(TRUE, length(hit_g)))
  ss <- strat(hit_s, has_sp)
  parts <- c(
    sprintf("  [%s] 属级: 有值 %d/%d (%.1f%%) | 命中 %d (%.1f%%) | **判到别的属** %d (%.1f%%) | 空 %d (%.1f%%)",
            tag, sum(ok_g), length(ok_g), 100 * mean(ok_g), sum(hit_g), 100 * mean(hit_g),
            sum(wrong_g), 100 * mean(wrong_g), sum(!ok_g), 100 * mean(!ok_g)),
    sprintf("        属级精度 (有值中命中): %.1f%%",
            100 * sum(hit_g) / max(1, sum(ok_g))),
    sprintf("        按真属分层平均命中: %.1f%% (%d 个属; 按条 %.1f%% <- 两者差得多就说明偏倚大)",
            100 * sg["by_genus"], sg["n_genus"], 100 * sg["mean"]),
    sprintf("        真属不在库内: %d 条 (%.1f%%) —— 这些**不可能答对**, 属「覆盖缺口」不计入检索失败",
            n_g_absent, 100 * n_g_absent / length(in_g)),
    sprintf("        只看真属在库内的 %d 条: 命中 %.1f%% (逐条明细见 tsv)",
            sum(in_g), 100 * sum(hit_g & in_g) / max(1, sum(in_g))),
    sprintf("  [%s] 种级 (带 L2 真种名 %d 条; 其中真种在库内 %d 条):",
            tag, nsp, nsp_in),
    sprintf("        报了有效种名 %.1f%% | **属+种精确命中 %.1f%%** | 属对但种未给出 %.1f%% | 属对但报错种 %.1f%%  (分母=%d, 真种在库内者)",
            100 * sum(ok_s & in_s) / max(1, nsp_in),
            100 * sum(hit_s & in_s) / max(1, nsp_in),
            100 * sum(gok_nosp & in_s) / max(1, nsp_in),
            100 * sum(gok_wrongsp & in_s) / max(1, nsp_in), nsp_in),
    sprintf("        种级按真属分层平均命中: %.1f%% (%d 个属; 按条 %.1f%%)",
            100 * ss["by_genus"], ss["n_genus"], 100 * ss["mean"])
  )
  list(parts = parts, cg = cg, cs = cs, hit_g = hit_g, wrong_g = wrong_g,
       hit_s = hit_s, ok_g = ok_g, in_g = in_g, in_s = in_s)
}
mA <- metric(taxA, "压缩库", LA)
say("\n===== 结果 =====")
for (x in mA$parts) say(x)
mR <- NULL
if (!is.null(taxR)) { mR <- metric(taxR, "随机对照", LR); for (x in mR$parts) say(x) }

if (!is.null(mR)) {
  say("\n===== 关键判定: 压缩库 vs 同规模随机库 =====")
  nsp <- sum(!is.na(res_sp))
  # ★ 属级: 必须**同时**看"按条"和"按真属分层平均"。
  #   查询是从全库按条均匀抽的, SILVA 冗余极重 -> 少数冗余属被反复问到, 而随机库恰好保留了
  #   它们的近重复副本, 于是"按条"天然偏袒随机库。本次实测就是这个形状:
  #       按条 55.3 vs 70.1 (差 -14.6) 但 按属分层 62.9 vs 64.5 (差 -1.6)
  #   即"属级上规则 A 的劣势绝大部分是基准偏倚, 不是规则 A 本身差"。
  say(sprintf("  属级命中 按条: %.1f%% vs %.1f%%  (差 %+.1f 个百分点)",
              100 * mean(mA$hit_g), 100 * mean(mR$hit_g),
              100 * (mean(mA$hit_g) - mean(mR$hit_g))))
  say(sprintf("  属级命中 按真属分层平均: %.1f%% vs %.1f%%  (差 %+.1f 个百分点)  <- 剥离冗余偏倚的口径",
              100 * mean(tapply(mA$hit_g, truth_g, mean)),
              100 * mean(tapply(mR$hit_g, truth_g, mean)),
              100 * (mean(tapply(mA$hit_g, truth_g, mean)) - mean(tapply(mR$hit_g, truth_g, mean)))))
  say(sprintf("  真属不在库内 (覆盖缺口): %.1f%% vs %.1f%%",
              100 * mean(!mA$in_g), 100 * mean(!mR$in_g)))
  if (nsp > 0) {
    nA_in <- sum(mA$in_s); nR_in <- sum(mR$in_s)
    say(sprintf("  种级真种在库内: 压缩库 %d / %d (%.1f%%)  vs  随机 %d / %d (%.1f%%)",
                nA_in, nsp, 100 * nA_in / nsp, nR_in, nsp, 100 * nR_in / nsp))
    say("     ^ 这一栏本身就是结论: 窗口留出后, 库内还剩多少「这个种还能被叫出名字」。")
    say("       规则 A (每种 1 条代表) 在此会大掉 —— 查询那条被剔掉, 该种往往直接消失;")
    # ★ 共同子集: 两组的真种都在库内, 分母一致, 命中率才可比。
    common <- mA$in_s & mR$in_s
    if (sum(common) >= 10) {
      say(sprintf("  ★ 种级**共同子集** (%d 条, 两组真种都在库内): 压缩库 %.1f%%  vs  随机 %.1f%%",
                  sum(common), 100 * sum(mA$hit_s & common) / sum(common),
                  100 * sum(mR$hit_s & common) / sum(common)))
      say(sprintf("     属对但种未给出: 压缩库 %.1f%%  vs  随机 %.1f%%",
                  100 * sum(!mA$hit_s & common & !is.na(mA$cg)) / sum(common),
                  100 * sum(!mR$hit_s & common & !is.na(mR$cg)) / sum(common)))
    } else {
      say(sprintf("  (共同子集只有 %d 条, 太少, 不足以比种级命中率)", sum(common)))
    }
  }
  say(sprintf("  同一条查询两组属名一致: %.1f%%", 100 * mean(mA$cg == mR$cg, na.rm = TRUE)))
  say("\n  判读要点:")
  say("   * 属级: 看**按真属分层平均**, 不看按条 (按条偏袒随机库, 见上)。")
  say("   * 种级: 看**共同子集**, 不看各自的分母 (两组'真种在库内'的条数不同, 不可直接比)。")
  say("   * **判到别的属**的比例才是压缩最危险的失败模式 (错 > 空)。")
}

df <- data.frame(query = paste0("q", seq_along(res_s)), truth_genus = res_g,
                 truth_species = ifelse(is.na(res_sp), "", res_sp),
                 A_genus = mA$cg, A_species = mA$cs,
                 A_hit_genus = mA$hit_g, A_wrong_genus = mA$wrong_g,
                 A_hit_species = mA$hit_s, stringsAsFactors = FALSE)
if (!is.null(mR)) {
  df$R_genus <- mR$cg; df$R_species <- mR$cs
  df$R_hit_genus <- mR$hit_g; df$R_hit_species <- mR$hit_s
}
write.table(df, paste0(OUTPRE, "_truth.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, fileEncoding = "UTF-8")
saveRDS(list(A = taxA, R = taxR, truth_g = res_g, truth_sp = res_sp),
        paste0(OUTPRE, "_called.rds"))
say("\n明细: ", paste0(OUTPRE, "_truth.tsv"))
say("结束: ", format(Sys.time()))