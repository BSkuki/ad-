# 22_dada2_denoise.R — 单队列 DADA2 去噪 -> ASV 表 -> 分类 -> 属水平丰度表
#
# 用法 (Git Bash):
#   Rscript scripts/R/22_dada2_denoise.R PRJNA1471705
#   Rscript scripts/R/22_dada2_denoise.R PRJNA1090543 --threads 6
#   Rscript scripts/R/22_dada2_denoise.R PRJNA1090543 --runs PRJNA1090543_16S_only.tsv
#
# --runs <file>: 只跑清单里列出的 run (文件在 data/public/manifests/ 下, 至少含 run 列)。
#   用于**混合扩增子项目**: PRJNA1090543 的 156 个 run 里只有 78 个是细菌 16S
#   (39 散发AD + 39 对照), 另 78 个是真菌 ITS (39 家族性AD + 39 家族性对照)。
#   若不拆分而整体跑 SILVA 注释, 两侧结果会互相污染。run 类型由
#   28_amplicon_type_qc.py 按引物序列判定, 见 results/tables/amplicon_type_per_run.tsv。
#
# 设计要点:
#  * 引物已在提交数据中去除(已用 reads 头 25bp 扫描确认), 故 trimLeft = 0。
#  * truncLen 默认 c(0,0): 由 maxEE/truncQ 按质量自适应截断, 保留足够重叠供 mergePairs
#    使用(2x250 读长下若盲目 truncLen 会丢掉重叠区, 反而不合库)。
#  * 参考库 = SILVA 138.1 SSU NR99 (由 20_silva_reformat.py 转成 DADA2 训练集格式)。
#  * 输出: results/asv/<ACC>/{asv_table.tsv, taxonomy.tsv, genus_relab.tsv, read_tracking.tsv}

suppressPackageStartupMessages({
  library(dada2)
  library(Biostrings)
})

# ---- 检测"恒定质量"数据 ---------------------------------------------------
# PRJNA1090543 全部 reads 的 Phred 恒为 Q30 (质量字符恒为 '?'), 即 FASTQ 里
# **根本没有质量信息**。后果很隐蔽: dada() 用 loessErrfun 对 (Q -> 错误率) 做
# loess 拟合, 只有一个 Q 取值时无从拟合, 拟合函数直接抛错; 而 dada() 用
# tryCatch 把这个错**吞掉** (读 dada2 1.30.0 源码 dada() 第 245-256 行确认),
# 只在最后抛出误导性的 "Error in getErrors(err, enforce = TRUE) : Error matrix
# is NULL"。实测确实如此: PRJNA1090543 报 Error matrix is NULL, 而同样 V3-V4
# 双端、同样过滤参数的 PRJNA1471705 (29 个 Q 取值) 顺利跑完 6 轮 selfConsist。
#
# 正确做法不是"修 bug", 而是承认这批数据没有质量信息: 令 USE_QUALS = FALSE,
# dada() 会自动把 errorEstimationFunction 换成 noqualErrfun (只按丰度估错,
# 不看质量)。这在 dada2 里是官方支持的模式。
detect_flat_qual <- function(f, n_reads = 2000L, max_distinct = 2L,
                             top_frac = 0.99) {
  con <- gzfile(f, "rt")
  on.exit(close(con))
  qs <- character(0)
  for (i in seq_len(n_reads)) {
    ln <- readLines(con, n = 4L, warn = FALSE)
    if (length(ln) < 4L) break
    qs <- c(qs, ln[4L])
  }
  if (!length(qs)) return(list(flat = FALSE, n_distinct = NA_integer_, top = NA_real_))
  tb <- sort(table(strsplit(paste(qs, collapse = ""), "")[[1L]]), decreasing = TRUE)
  list(flat = length(tb) <= max_distinct || tb[[1L]] / sum(tb) >= top_frac,
       n_distinct = length(tb), top = as.numeric(tb[[1L]] / sum(tb)))
}

ROOT <- "D:/AD_brain_gut_project"
# 参考库可用环境变量覆盖 (2026-10-24)。默认仍是**全库** SILVA 138.1 NR99, 行为不变。
#   REF_FA=data/public/ref/silva_138.1_dada2_train_compressA.fa.gz  -> 走 ②′ 规则 A 压缩库
# 注意: 换库会改变注释结果, 故 fp_tax 指纹里已并入参考库的 名称:字节数:mtime (见下),
#       避免换库却静默复用旧注释。
REF_FA <- Sys.getenv("REF_FA",
  file.path(ROOT, "data/public/ref/silva_138.1_dada2_train.fa.gz"))
# ---- 分类注释后端可切换 (2026-10-24) ----
# dada2::assignTaxonomy 的内存**只随参考序列条数增长**(实测约 130~200 kB/条, 与碱基数无关),
# 全库 SILVA NR99 (438,185 条) 需约 70 GB -> 本机 (15.2 GB) 跑不通; 裁剪碱基数无效。
# 故提供 DECIPHER::IdTaxa 后端: 用**一次性训练好的决策树**分类, 分类阶段与库大小基本无关,
# 可保留**完整参考库**。用环境变量选择:
#   TAX_BACKEND=idtaxa  且 IDTAXA_RDATA 指向官方预训练集 (SILVA SSU r138.2, 299 MB):
#     Rscript --vanilla scripts/R/22_dada2_denoise.R <ACC>
#   默认仍是 dada2, 行为不变。
TAX_BACKEND <- tolower(Sys.getenv("TAX_BACKEND", "dada2"))
IDTAXA_RDATA <- Sys.getenv("IDTAXA_RDATA",
  file.path(ROOT, "data/public/ref/decipher_pretrained/SILVA_SSU_r138_2_2024.RData"))
IDTAXA_THRESHOLD <- as.integer(Sys.getenv("IDTAXA_THRESHOLD", "60"))
MAN_DIR <- file.path(ROOT, "data/public/manifests")
RAW_DIR <- file.path(ROOT, "data/public/raw")
OUT_DIR <- file.path(ROOT, "results/asv")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("需要队列 accession, 例如 PRJNA1471705")
ACC <- args[1]
THREADS <- 4L
if ("--threads" %in% args) THREADS <- as.integer(args[which(args == "--threads") + 1L])

# --seed: 分类注释前的随机数种子。默认 42, 且**默认启用** —— 见下方注释里的实测数据。
# 允许显式传 "none" 关掉 (只为了复现 2026-10-24 之前那批未设种子的旧结果)。
SEED <- 42L
if ("--seed" %in% args) {
  sv <- args[which(args == "--seed") + 1L]
  SEED <- if (tolower(sv) %in% c("none", "na", "off")) NA_integer_ else as.integer(sv)
}

# --min-ram: 峰值阶段的建议性内存阈值 (GB)。默认 1, 不是 4 —— 见 with_lock() 里
# 关于本机空闲内存长期只有 0.8 GB 的实测说明。低内存只警告、不阻塞。
MIN_RAM <- 1
if ("--min-ram" %in% args) MIN_RAM <- as.numeric(args[which(args == "--min-ram") + 1L])

# --no-cache: 关闭阶段缓存, 强制从过滤重跑。默认**开启**缓存 —— 这台机器已经因为
# 关机/打断丢过两次整轮计算 (每次损失约 1.5 小时: 过滤 + 两轮 selfConsist 全部作废,
# 而 DADA2 只在全部跑完才写产物)。缓存让"被打断"最多只损失当前那一步。
USE_CACHE <- !("--no-cache" %in% args)

man <- read.delim(file.path(MAN_DIR, paste0(ACC, ".tsv")), stringsAsFactors = FALSE)

# --runs: 限制到指定 run 子集 (混合扩增子项目用)
subset_tag <- "all"
if ("--runs" %in% args) {
  rf <- args[which(args == "--runs") + 1L]
  rp <- if (grepl("[/\\\\]", rf)) rf else file.path(MAN_DIR, rf)
  keep_runs <- read.delim(rp, stringsAsFactors = FALSE)$run
  n_before <- nrow(man)
  man <- man[man$run %in% keep_runs, , drop = FALSE]
  subset_tag <- sub("\\.tsv$", "", basename(rp))
  cat(sprintf("[%s] 应用 run 子集 %s: %d -> %d 个 run\n",
              ACC, basename(rp), n_before, nrow(man)))
}

cat(sprintf("[%s] 清单 %d 个 run, 分组: %s\n", ACC, nrow(man),
            paste(names(table(man$group)), table(man$group), sep = "=", collapse = " ")))
if (!is.null(man$group_detail)) {
  cat(sprintf("        细分: %s\n",
              paste(names(table(man$group_detail)), table(man$group_detail),
                    sep = "=", collapse = " ")))
}

# 清单里 R1/R2 是 ENA 的 URL; 转成本地已下载路径, 并剔除缺失(未下载完)的 run
rawdir <- file.path(RAW_DIR, ACC)
to_local <- function(u) ifelse(is.na(u) | u == "", NA_character_,
                               file.path(rawdir, basename(u)))
man$R1 <- to_local(man$R1)
man$R2 <- to_local(man$R2)
have <- !is.na(man$R1) & file.exists(man$R1)
if (any(man$layout == "PAIRED")) {
  have <- have & !is.na(man$R2) & file.exists(man$R2)
}
if (sum(!have)) cat(sprintf("[warn] %d 个 run 本地缺文件, 已跳过\n", sum(!have)))
man <- man[have, , drop = FALSE]
if (nrow(man) < 8) stop("本地可用样本过少, 终止")

# 布局一致性硬检查。下面判断模式用的是 all(man$layout == "PAIRED"), 属于"全有全无":
# 清单里若混入单端与双端, paired 会取 FALSE, 于是 filterAndTrim 的 rev=NULL、后续也不做
# mergePairs —— **R2 被静默丢弃**, 一个错都不报, 结果照常产出。
# 单端队列 (PRJEB86129 / PRJNA1028813) 和双端队列 (PRJNA1090543 / PRJNA1471705) 都合法,
# 但两者混在一张清单里必是配置错误, 只能停。
lay <- unique(man$layout)
if (length(lay) > 1L) {
  stop(sprintf("清单 layout 混合 (%s): 会导致 R2 被静默丢弃。请拆成两张清单分别跑",
               paste(sort(lay), collapse = ",")))
}

outdir <- file.path(OUT_DIR, ACC)
# 过滤目录**按 run 子集分目录**。
# 教训: PRJNA1090543 先跑过一次全清单 (78 ITS + 78 16S), 之后带 --runs 只跑 16S,
# 但 filtered/ 里两种扩增子的文件同时留下 (312 个, 其中 156 个 _1.fastq.gz)。
# 结果任何"按 glob 读 filtered/ 第一个文件"的代码都会抽到 ITS 样本, 从而对错的
# 数据估错、甚至误判失败原因。分子目录后不再可能混淆。
filtdir <- file.path(outdir, if (subset_tag == "all") "filtered"
                     else paste0("filtered_", subset_tag))
dir.create(filtdir, recursive = TRUE, showWarnings = FALSE)

# ---- 阶段缓存 -------------------------------------------------------------
# 为什么需要: DADA2 只在**全部跑完**才写产物, 所以任何一次中断 (关机、OOM、
# 手动 kill) 都会让"过滤 + 两轮 selfConsist + 去噪"整体作废。实测已发生两次。
# 缓存把这条流水线切成可恢复的段落。
#
# **指纹是必需的, 不是锦上添花**: 同一个 outdir 下会用不同 --runs 子集跑同一个
# 项目 (PRJNA1090543 就是 16S 子集)。若只按文件名命中缓存, 拿 ITS 子集或全清单
# 的缓存去喂 16S 子集会**静默产出错误结果**, 而且看不出错。故每个缓存都带一个
# 由"队列 + 子集标签 + run 列表 + 输入文件大小"构成的指纹, 不符就重建。
CACHE <- file.path(outdir, paste0(".cache_", subset_tag))
dir.create(CACHE, recursive = TRUE, showWarnings = FALSE)

fp_make <- function(what, ...) paste(c(what, ACC, subset_tag, ...), collapse = "|")

cache_get <- function(name, fp) {
  if (!USE_CACHE) return(NULL)
  p <- file.path(CACHE, paste0(name, ".rds"))
  q <- file.path(CACHE, paste0(name, ".fp"))
  if (!file.exists(p) || !file.exists(q)) return(NULL)
  if (!identical(readLines(q, warn = FALSE)[1L], fp)) {
    cat(sprintf("[cache] %s 指纹不符 (子集或输入已变), 重建\n", name)); return(NULL)
  }
  x <- tryCatch(readRDS(p), error = function(e) NULL)
  if (is.null(x)) { cat(sprintf("[cache] %s 读取失败, 重建\n", name)); return(NULL) }
  cat(sprintf("[cache] %s 命中, 跳过该步\n", name))
  x
}

cache_put <- function(name, fp, obj, allow_fail = FALSE) {
  if (!USE_CACHE) return(invisible(NULL))
  p <- file.path(CACHE, paste0(name, ".rds"))
  q <- file.path(CACHE, paste0(name, ".fp"))
  tmp <- paste0(p, ".tmp")
  ok <- tryCatch({ saveRDS(obj, tmp); file.rename(tmp, p) },
                 error = function(e) { if (!allow_fail) cat(sprintf("[cache] %s 写入失败: %s\n", name, conditionMessage(e))); FALSE })
  # 先落 .rds 再写 .fp: 反过来的话, 进程若在两者之间被杀, 会留下"指纹在但数据残缺"
  # 的组合, 下次就会拿着一半的缓存继续跑。顺序必须是这样。
  if (file.exists(p)) writeLines(fp, q)
  invisible(NULL)
}

# 过滤产物是本流程真正的输入。若缓存命中了 ft 但 filtered/ 里的文件被删了或残缺,
# 后面的 learnErrors 会读到错的东西或直接报错, 故必须逐个核对存在性。
files_ok <- function(paths) {
  paths <- paths[!is.na(paths)]
  length(paths) > 0 && all(file.exists(paths)) && all(file.size(paths) > 0)
}

# ---- 1. 过滤与截断 -------------------------------------------------------
filtF <- file.path(filtdir, basename(man$R1))
filtR <- ifelse(!is.na(man$R2), file.path(filtdir, basename(man$R2)), NA_character_)
names(filtF) <- man$run
paired <- all(man$layout == "PAIRED") && all(!is.na(man$R2))

cat(sprintf("模式: %s | 线程 %d\n", if (paired) "paired-end" else "single-end", THREADS))

fp_filt <- fp_make("ft", nrow(man), paste(man$run, collapse = ","),
                   paste(file.size(man$R1), collapse = ","))

ft <- NULL
ft_c <- cache_get("ft", fp_filt)
if (!is.null(ft_c)) {
  # 缓存里的行是**过滤后仍保留**的样本, 用它反推 filtF/filtR 的检查对象
  keep_c <- rownames(ft_c)
  chk <- filtF[man$run %in% keep_c]
  if (paired) chk <- c(chk, filtR[man$run %in% keep_c])
  if (files_ok(chk)) ft <- ft_c
  else cat("[cache] ft 命中但 filtered/ 文件缺失或为空, 改为重新过滤\n")
}

if (is.null(ft)) {
  ft <- filterAndTrim(
    fwd = man$R1, filt = filtF,
    rev = if (paired) man$R2 else NULL, filt.rev = if (paired) filtR else NULL,
    truncLen = 0,          # 自适应: 由质量决定实际截断位置
    # 单端时 maxEE 必须是长度 1 的向量, 双端才是 c(F,R)
    maxN = 0, maxEE = if (paired) c(2, 2) else 2, truncQ = 2, rm.phix = TRUE,
    compress = TRUE, multithread = THREADS, verbose = TRUE
  )
  rownames(ft) <- man$run
  cache_put("ft", fp_filt, ft)
}
cat("\n过滤保留 reads:\n"); print(head(ft, 5))
cat(sprintf("中位保留率: %.1f%%\n", 100 * median(ft[, 2] / pmax(ft[, 1], 1))))

keep <- ft[, 2] >= 1000
if (sum(keep) < nrow(man)) cat(sprintf("[warn] %d 个样本 reads<1000, 已剔除\n", sum(!keep)))
if (sum(keep) < 8) stop("可用样本过少, 终止")
man <- man[keep, , drop = FALSE]
filtF <- filtF[keep]; if (paired) filtR <- filtR[keep]

# ---- 1b. 质量信息可用性判定 ----------------------------------------------
qd <- detect_flat_qual(filtF[1L])
USE_QUALS <- !qd$flat
cat(sprintf("质量分: %d 个取值, 最常见占 %.1f%% -> %s\n",
            qd$n_distinct, 100 * qd$top,
            if (USE_QUALS) "有质量信息, USE_QUALS=TRUE"
            else "恒定质量(无质量信息), 切换 USE_QUALS=FALSE / noqualErrfun"))
if (!USE_QUALS) {
  cat("  [note] 本队列 FASTQ 质量字符恒定, maxEE/truncQ 实际不起作用;\n",
      "         去噪改按丰度估错。读长分布与 mergePairs 不受影响。\n", sep = "")
}

# ---- 2. 学习错误率 ------------------------------------------------------
# USE_QUALS 通过 ... 透传给 dada() —— learnErrors 的形参表里没有它,
# 但它把 ... 原样传给 dada (dada2 1.30.0 learnErrors 第 41-43 行)。
# 指纹含 USE_QUALS: 它决定走 loessErrfun 还是 noqualErrfun, 是实打实的算法开关,
# 不含它的缓存指纹会在质量信息判定改变时错误命中。
fp_err <- fp_make("err", USE_QUALS, length(filtF), sum(file.size(filtF)),
                  if (paired) sum(file.size(filtR)) else 0)
set.seed(42)
errF <- cache_get("errF", fp_err)
if (is.null(errF)) {
  errF <- learnErrors(filtF, multithread = THREADS, verbose = 1, USE_QUALS = USE_QUALS)
  cache_put("errF", fp_err, errF)
}
if (paired) {
  errR <- cache_get("errR", fp_err)
  if (is.null(errR)) {
    set.seed(42)
    errR <- learnErrors(filtR, multithread = THREADS, verbose = 1, USE_QUALS = USE_QUALS)
    cache_put("errR", fp_err, errR)
  }
}

# ---- 3. 去噪 -------------------------------------------------------------
# seqtab 缓存最值钱: 命中它等于把过滤 + 两轮 selfConsist + 去噪 + 合并一起跳过,
# 只剩峰值阶段。它是**确定性**的 (set.seed(42) + pool="pseudo" + 固定参数),
# 故在输入指纹一致时复用是安全的。
fp_seq <- fp_make("seqtab", USE_QUALS, length(filtF), sum(file.size(filtF)),
                  if (paired) sum(file.size(filtR)) else 0)
# ddF/merged 只在**缓存未命中**时被创建。必须先声明成 NULL, 否则缓存命中时它们
# 根本不存在, 而读段追踪表要引用它们 -> `object 'ddF' not found` (见下 read_tracking)。
ddF <- NULL; merged <- NULL
seqtab <- cache_get("seqtab", fp_seq)
if (is.null(seqtab)) {
  set.seed(42)
  ddF <- dada(filtF, err = errF, pool = "pseudo", multithread = THREADS, USE_QUALS = USE_QUALS)
  if (paired) ddR <- dada(filtR, err = errR, pool = "pseudo", multithread = THREADS, USE_QUALS = USE_QUALS)

  if (paired) {
    merged <- mergePairs(ddF, filtF, ddR, filtR, minOverlap = 12,
                         maxMismatch = 0, verbose = TRUE)
    seqtab <- makeSequenceTable(merged)
  } else {
    seqtab <- makeSequenceTable(ddF)
  }
  cache_put("seqtab", fp_seq, seqtab)
  # 顺手把"每样本去噪后读段数"也缓存下来 (read_tracking 的 denoised 列)。
  # 为什么要单独存这个小东西: seqtab 命中缓存时 ddF/merged 不复存在, denoised 在**双端**
  # 情形下无法从任何现存对象还原 (它指的是正向读去噪后的保留量, 不是合并后的量)。
  # 这个向量每样本只有一个数, 几百字节, 存下来换回该列永远完整 —— 很划算。
  cache_put("denoised", fp_seq,
            if (paired) sapply(merged, function(x) sum(x$abundance))
            else sapply(ddF, function(x) sum(x$abundance)))
}
cat(sprintf("\nASV 表: %d 样本 x %d ASV\n", nrow(seqtab), ncol(seqtab)))

# ---- 跨进程互斥锁: 内存峰值阶段 -------------------------------------------
# removeBimeraDenovo / assignTaxonomy 是本流程的内存峰值 (SILVA 138.1 NR99
# 训练集加载后每个进程要多占数 GB)。本机 15 GB, 同时跑多个队列时 3 个 Rscript
# 常驻就已占 ~5 GB, 实测可用内存只剩 1.9 GB —— 一起进入这一段必然打满。
# 故加一个跨进程锁: 同一时刻只允许一个队列进入, 其余原地等待。
LOCK <- file.path(OUT_DIR, ".peak_stage_lock")

# 可用物理内存 (GB)。取不到返回 NA (此时不做拦截, 只靠锁)。
free_ram_gb <- function() {
  out <- tryCatch(
    system2("powershell",
            c("-NoProfile", "-Command",
              "(Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory"),
            stdout = TRUE, stderr = FALSE),
    error = function(e) character(0), warning = function(w) character(0))
  v <- suppressWarnings(as.numeric(out))
  v <- v[!is.na(v)]
  if (!length(v)) NA_real_ else v[[1L]] / 1048576   # KB -> GB
}

with_lock <- function(expr, timeout_min = 240, poll_s = 20, stale_min = 90,
                      need_gb = 1, ram_wait_min = 10) {
  # 锁才是**真正的**互斥手段: 保证同一时刻只有一个队列在做去嵌合体/注释。
  # 内存检查只作**建议性**提示, 且必须在有限时间内放行 —— 这一条是踩出来的:
  #
  #   实测本机 (15.18 GB 物理内存) 已提交 21.5 GB、真正空闲仅 0.77 GB、待机缓存
  #   仅 0.48 GB。三队列并行时合计工作集 5.4 GB, 非 R 基线约 11 GB。
  #   原先写的 need_gb = 4 **在这台机器上永远不可能满足**, 于是每个队列都会在
  #   selfConsist 之后卡在第一次 with_lock(), 等满 timeout_min=240 分钟后 stop()。
  #   结果是三个队列在跑了 1 个多小时后**全部失败且不产出任何结果** ——
  #   而"等待"本身毫无收益, 因为空闲内存不回升, 唯一能释放内存的方式就是进程退出,
  #   但进程正因为这条检查而无法前进。
  #
  # 故: 低内存等待超过 ram_wait_min 分钟就**带警告放行**。代价是峰值阶段可能走页文件
  # (本机 commit limit 28.8 GB, 尚有约 7 GB 余量), 变慢但不失败 —— 比整轮报废好得多。
  # 要让内存真正够用, 应该减少并行队列数 (见 ANALYSIS_PLAN §4.1), 而不是在这里死等。
  t0 <- Sys.time()
  ram_low_since <- NULL
  warned <- FALSE
  repeat {
    fr <- free_ram_gb()
    locked <- dir.exists(LOCK)
    if (!is.na(fr) && fr < need_gb) {
      if (is.null(ram_low_since)) ram_low_since <- Sys.time()
      waited <- as.numeric(difftime(Sys.time(), ram_low_since, units = "mins"))
      if (waited > ram_wait_min) {
        if (!warned) {
          cat(sprintf(paste0("[ram] 可用内存 %.2f GB 已低于 %.1f GB 达 %.0f 分钟, ",
                             "**带警告放行** —— 峰值阶段可能走页文件而变慢。\n",
                             "      要根治请减少并行队列数。\n"),
                      fr, need_gb, waited))
          warned <- TRUE
        }
        if (locked) {
          # 仍在等锁: 这时不能放行, 否则两个队列会同时进峰值
          mt <- file.info(LOCK)$mtime
          if (!is.na(mt) &&
              as.numeric(difftime(Sys.time(), mt, units = "mins")) > stale_min) {
            cat("[lock] 发现超过", stale_min, "分钟的陈旧锁, 接管\n")
            unlink(LOCK, recursive = TRUE)
          } else {
            cat(sprintf("[lock] 另一队列正在做去嵌合体/注释, 等待中 (%s)\n",
                        format(Sys.time(), "%H:%M:%S")))
          }
        } else if (dir.create(LOCK, showWarnings = FALSE)) {
          break
        }
      } else {
        # 先看锁: 若别人正握着锁, 低内存其实与自己无关, 不必重复打印内存警告
        if (locked) {
          mt <- file.info(LOCK)$mtime
          if (!is.na(mt) &&
              as.numeric(difftime(Sys.time(), mt, units = "mins")) > stale_min) {
            cat("[lock] 发现超过", stale_min, "分钟的陈旧锁, 接管\n")
            unlink(LOCK, recursive = TRUE)
          } else {
            cat(sprintf("[lock] 另一队列正在做去嵌合体/注释, 等待中 (%s)\n",
                        format(Sys.time(), "%H:%M:%S")))
          }
        } else {
          cat(sprintf("[ram] 可用内存仅 %.2f GB (<%.1f GB), 等待中 (最多 %.0f 分钟) (%s)\n",
                      fr, need_gb, ram_wait_min, format(Sys.time(), "%H:%M:%S")))
        }
      }
    } else {
      ram_low_since <- NULL          # 内存已恢复, 重置计时
      if (locked) {
        # 进程被强杀时锁目录会残留 -> 超过 stale_min 视为死锁, 强制接管
        mt <- file.info(LOCK)$mtime
        if (!is.na(mt) &&
            as.numeric(difftime(Sys.time(), mt, units = "mins")) > stale_min) {
          cat("[lock] 发现超过", stale_min, "分钟的陈旧锁, 接管\n")
          unlink(LOCK, recursive = TRUE)
        } else {
          cat(sprintf("[lock] 另一队列正在做去嵌合体/注释, 等待中 (%s)\n",
                      format(Sys.time(), "%H:%M:%S")))
        }
      } else if (dir.create(LOCK, showWarnings = FALSE)) {
        break
      }
    }
    if (as.numeric(difftime(Sys.time(), t0, units = "mins")) > timeout_min)
      stop("等待内存峰值阶段锁超时 (>", timeout_min, " 分钟)")
    Sys.sleep(poll_s)
  }
  on.exit(unlink(LOCK, recursive = TRUE), add = TRUE)
  force(expr)
}

# ---- 4. 去嵌合体 ---------------------------------------------------------
# 这两个峰值步骤也缓存: assignTaxonomy 是全流程最贵的一步 (要加载 SILVA NR99 大库),
# 若在它中途被打断, 没有缓存就得连去嵌合体一起重做。指纹里带 seqtab 的维度与
# 总 reads —— seqtab 变了就说明上游没接上, 必须重建。
fp_nc <- paste0("nochim|", ACC, "|", subset_tag, "|", ncol(seqtab), "|", sum(seqtab))
n_asv_pre <- ncol(seqtab); reads_pre <- sum(seqtab)
seqtab_nc <- cache_get("seqtab_nochim", fp_nc)
if (is.null(seqtab_nc)) {
  seqtab_nc <- with_lock(removeBimeraDenovo(seqtab, method = "consensus",
                                            multithread = THREADS, verbose = TRUE),
                         need_gb = MIN_RAM)
  cache_put("seqtab_nochim", fp_nc, seqtab_nc)
}
# 保留**去嵌合体前**的表: read_tracking 的 denoised 列在缓存命中时要用它算行和。
seqtab_pre <- seqtab
seqtab <- seqtab_nc
cat(sprintf("去嵌合体: ASV %d -> %d | 保留 reads %.1f%%\n",
            n_asv_pre, ncol(seqtab), 100 * sum(seqtab) / max(reads_pre, 1)))

# ---- 5. 分类注释 ---------------------------------------------------------
# 缓存指纹**必须**含参考库身份 (2026-10-24 修复):
#   原指纹只有 "taxa|ACC|subset|ncol|sum(seqtab)", **不含参考库**。后果是: 换一个参考库
#   (如换成区域裁剪版, 或将来换 SILVA 版本) 时指纹不变 -> 静默命中旧缓存 -> 下游拿到的
#   注释其实来自另一个参考库, 而且**完全不报错**。这类污染最难发现, 必须堵死。
#   参考库身份用"文件名 + 字节数 + 修改时间"; 对 100 MB 级 gz 库三者同时巧合相同的概率可忽略,
#   也比每次跑 md5sum 整库(会在 4 个队列 × 多次重跑里反复付)更划算。
ref_id <- sprintf("%s:%s:%s", basename(REF_FA), file.size(REF_FA),
                  format(file.mtime(REF_FA), "%Y%m%d%H%M"))
if (TAX_BACKEND == "idtaxa") {
  # IdTaxa 的"参考库"其实是训练好的决策树 -> 指纹要盯**训练集文件**, 不是 REF_FA。
  # 训练集不存在时**立刻报错**, 不允许静默退回其他后端 —— 否则会悄悄产出一批
  # 方法不同的注释表, 而下游无从分辨。
  if (!file.exists(IDTAXA_RDATA))
    stop("TAX_BACKEND=idtaxa 但找不到训练集: ", IDTAXA_RDATA,
         "\n  请先用 scripts/python/34_fetch_decipher_trainingset.py 下载 (需能访问 Google Drive)。")
  ref_id <- sprintf("%s:%s:%s", basename(IDTAXA_RDATA), file.size(IDTAXA_RDATA),
                    format(file.mtime(IDTAXA_RDATA), "%Y%m%d%H%M"))
  TAXMETHOD <- sprintf("IdTaxa/threshold%d/strand_both/boot100/seed%s",
                       IDTAXA_THRESHOLD,
                       if (is.na(SEED)) "none" else as.character(SEED))
} else {
  # assignTaxonomy 的**算法身份 + 随机数状态**都要进指纹。
  #
  # 为什么必须把 seed 进指纹 (2026-10-25 补):
  #   101 号开箱实测: assignTaxonomy 的 bootstrap 是**未固定种子的随机过程**, 两次同输入
  #   重跑有 475/27,062 格 (8.432% 的查询) 变化, 且以 minBoot=50 的**级联截断**为主
  #   (门级投票率卡在 50 附近 -> 一次过线给全路径, 一次不过线往下全断)。
  #   设 set.seed(42) 后降到 62 格 (约 1/7, 且 Class 级以上归零) —— 所以**必须设种子**,
  #   否则"重跑一遍会不会得到同样结论"这个问题无法回答。
  #
  #   而 set.seed 本身**不会改变旧指纹** —— 若只加 set.seed 不改 TAXMETHOD, 旧 taxa.rds
  #   会被静默命中, 实际拿到的仍是未设种子的注释, 且**完全不报错**。这与 §4.6(f) 换参考库
  #   那个坑是同一个类别, 已在报告里并案 (见 §6.10)。
  TAXMETHOD <- sprintf("assignTaxonomy/silva138.1/minBoot50/tryRC/seed%s",
                       if (is.na(SEED)) "none" else as.character(SEED))
}
fp_tax <- paste0("taxa|", ACC, "|", subset_tag, "|", ncol(seqtab), "|", sum(seqtab),
                 "|", TAXMETHOD, "|", ref_id)
taxa <- cache_get("taxa", fp_tax)
if (is.null(taxa)) {
  if (TAX_BACKEND == "idtaxa") {
    source(file.path(ROOT, "scripts/R/lib_idtaxa.R"))
    cat("IdTaxa — 训练集: ", ref_id, "\n", sep = "")
    if (!is.na(SEED)) set.seed(SEED)   # IdTaxa 的 bootstrap 同样吃 R 全局 RNG, 也没有 seed 参数
    ts <- load_idtaxa_ts(IDTAXA_RDATA, verbose = TRUE)
    taxa <- with_lock(idtaxa_assign(seqtab, ts, threads = THREADS,
                                    threshold = IDTAXA_THRESHOLD, strand = "both"),
                      need_gb = MIN_RAM)
  } else {
    cat("assignTaxonomy — 参考库: ", ref_id, "\n", sep = "")
    # 设种子的位置**必须在调用之前、且每次调用都重设**: R 层源码里
    # C_assign_taxonomy2(seqs, rc(seqs), refs, ref.to.genus, tax.mat.int, tryRC, verbose)
    # **没有 seed 参数**, 随机数取的是 R 全局 RNG 的当前状态, 所以"这次调用前 RNG 停在哪"
    # 就是唯一可控量。设一次种子不会跨调用保持 (中间别的函数也会消耗 RNG)。
    if (!is.na(SEED)) set.seed(SEED)
    cat(sprintf("随机种子: %s (多线程下仍可能有极小残留抖动, 见 §4.6(j))\n",
                if (is.na(SEED)) "未设" else as.character(SEED)))
    taxa <- with_lock(assignTaxonomy(seqtab, REF_FA, multithread = THREADS,
                                     minBoot = 50, tryRC = TRUE, verbose = TRUE),
                      need_gb = MIN_RAM)
  }
  cache_put("taxa", fp_tax, taxa)
} else {
  cat(TAXMETHOD, ": 命中缓存, 跳过 (", ref_id, ")\n", sep = "")
}
taxa.print <- taxa
rownames(taxa.print) <- NULL
cat(sprintf("注释成功 ASV: %d/%d\n", sum(!is.na(taxa[, 1])), nrow(taxa)))

# ---- 6. 输出 -------------------------------------------------------------
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
seqs <- colnames(seqtab)
asv_ids <- paste0("ASV", seq_along(seqs))

asv_tab <- t(seqtab); rownames(asv_tab) <- asv_ids
write.table(data.frame(ASV = asv_ids, sequence = seqs,
                       asv_tab, check.names = FALSE),
            file.path(outdir, "asv_table.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

tax_out <- data.frame(ASV = asv_ids, sequence = seqs, taxa,
                      check.names = FALSE, stringsAsFactors = FALSE)
write.table(tax_out, file.path(outdir, "taxonomy.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

# 属水平: 取 Genus (第 6 级); 无 Genus 的退到 family + "_unclassified"
#
# 命名对齐 (关键): GMLP 用的是 SILVA 138 体系, 与本参考库大部分属名逐字相同
# (如 "[Eubacterium] eligens group"、"Christensenellaceae R-7 group"、
#  "Lachnospiraceae NK4A136 group" 都完全一致)。唯一系统性的差异是:
# SILVA 把 Ruminococcaceae 的 UCG 类属名写成**裸名** "UCG-004",
# 而 GMLP 写成带科前缀的 "Ruminococcaceae UCG-004"。
# 因此这里对裸 UCG-/NK4 类属名补上科前缀, 使两侧可直接按属名取交集。
lvl <- colnames(taxa)
genus <- if (length(lvl) >= 6) taxa[, 6] else taxa[, ncol(taxa)]
fam <- if (length(lvl) >= 5) taxa[, 5] else rep(NA_character_, nrow(taxa))

needs_prefix <- !is.na(genus) & grepl("^(UCG-[0-9]+|NK4[AB][0-9]* group)$", genus)
genus_fixed <- ifelse(needs_prefix & !is.na(fam), paste(fam, genus), genus)

glab <- ifelse(!is.na(genus_fixed) & genus_fixed != "",
               genus_fixed,
               ifelse(!is.na(fam) & fam != "", paste0(fam, "_unclassified"), "unclassified"))
glab[is.na(glab)] <- "unclassified"
cat(sprintf("  属名补科前缀的 ASV: %d 条 (%s ...)\n", sum(needs_prefix),
            paste(head(unique(paste(fam[needs_prefix], genus[needs_prefix])), 4), collapse = ", ")))

cat(sprintf("\n属水平标签数: %d | 未注释 ASV 占比: %.1f%%\n",
            length(unique(glab)), 100 * sum(seqtab[, glab == "unclassified"]) / sum(seqtab)))

# 合并同属 ASV (按样本求和 -> 相对丰度)
genus_mat <- t(rowsum(t(seqtab), group = glab))
relab <- sweep(genus_mat, 1, rowSums(genus_mat), "/")
write.table(data.frame(Sample = rownames(relab), relab, check.names = FALSE),
            file.path(outdir, "genus_relab.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# reads 追踪
#
# ⚠️ denoised 列在**缓存命中**时的口径 (2026-10-24 首次投产时踩到并修复):
#   原写法是 `if (paired) sapply(merged, ...) else sapply(ddF, ...)`, 但 ddF/merged 只在
#   `seqtab` 缓存**未命中**的分支里创建。四个队列的 seqtab 全在缓存里, 于是这一行必然
#   报 `object 'ddF' not found`, 而且是在 asv_table/taxonomy/genus_relab **都写完之后**
#   才崩 —— 前面三个文件是对的, 只丢最后这张追踪表, 且退出码为 1。
#   修法按优先级取四种来源, 都不写"看着像真数的错数":
#     1) `denoised` 缓存 (本轮起新增): 缓存未命中的那次跑完就把它存下, 之后永远拿得到。**最可靠**。
#     2) ddF/merged 还在 (本次没走缓存): 直接算。
#     3) 单端 + 缓存命中: denoised = **去嵌合体前** seqtab 的行和。这是**精确**的
#        (makeSequenceTable(ddF) 不丢 reads, 行和 == sum(ddF 的丰度))。
#     4) 双端 + 缓存命中 + 无 denoised 缓存 (只可能是 2026-10-24 之前就已缓存的老队列):
#        置 NA 并在日志里明说。**宁可空着, 不要一个来源不明的数。**
denoised_v <- cache_get("denoised", fp_seq)
denoised_src <- "denoised缓存"
if (is.null(denoised_v)) {
  if (!is.null(ddF)) {
    denoised_v <- if (paired) sapply(merged, function(x) sum(x$abundance))
                  else sapply(ddF, function(x) sum(x$abundance))
    denoised_src <- "ddF/merged 直算"
  } else if (!paired) {
    denoised_v <- rowSums(seqtab_pre)
    denoised_src <- "去嵌合体前表行和(单端, 精确)"
  } else {
    denoised_v <- stats::setNames(rep(NA_real_, nrow(seqtab_pre)), rownames(seqtab_pre))
    denoised_src <- "**NA —— 双端且无 denoised 缓存, 无法还原**"
  }
}
cat(sprintf("  read_tracking 的 denoised 列来源: %s\n", denoised_src))
# 名字对不上会导致整列静默变 NA —— 必须出声, 不能让它悄悄过去。
miss_nm <- setdiff(rownames(seqtab), names(denoised_v))
if (length(miss_nm))
  cat(sprintf("  [警告] denoised 有 %d 个样本名字对不上, 该列可能整列为 NA: %s\n",
              length(miss_nm), paste(head(miss_nm, 3), collapse = ", ")))
n_na <- sum(is.na(denoised_v[rownames(seqtab)]))
if (n_na) cat(sprintf("  [警告] denoised 有 %d/%d 个样本为空\n", n_na, nrow(seqtab)))
track <- data.frame(
  run = rownames(seqtab),
  input = ft[rownames(seqtab), 1],
  filtered = ft[rownames(seqtab), 2],
  denoised = denoised_v[rownames(seqtab)],
  merged = rowSums(seqtab),
  stringsAsFactors = FALSE
)
track$group <- man$group[match(track$run, man$run)]
track$group_detail <- man$group_detail[match(track$run, man$run)]
write.table(track, file.path(outdir, "read_tracking.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

cat(sprintf("\n完成 -> %s\n", outdir))
cat("  asv_table.tsv / taxonomy.tsv / genus_relab.tsv / read_tracking.tsv\n")