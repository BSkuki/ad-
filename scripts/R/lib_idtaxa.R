# lib_idtaxa.R — DECIPHER::IdTaxa 分类后端 (被 22_dada2_denoise.R 与 95_idtaxa_smoke.R 共用)
#
# 为什么要这个后端:
#   dada2::assignTaxonomy 的内存约 130~200 kB / 参考序列 -> 全库 SILVA NR99 (438,185 条)
#   需约 70 GB, 本机 (15.2 GB) 跑不通; 而**参考资料序列数**是唯一的瓶颈 (2026-10-24 实测,
#   裁剪碱基数完全无效)。IdTaxa 把成本移到**一次性训练**上, 分类阶段走决策树、与库大小基本无关。
#   官方已备好预训练集 (SILVA SSU r138.2) -> 连训练都能跳过。
#
# ★ 关于 IdTaxa 的**真实返回结构** (2026-10-24 实测确认, 之前猜错过一次, 记在这里免得再犯):
#   res 是 class "Test" 的 list, 每个元素是**一个 list**, 只有两个成员:
#       $taxon      字符向量, 长度 = 该条命中的分类级数 (第 1 位是 "Root"),
#                   **若训练集带秩名, 这个向量就带 names() = 逐级秩名**;
#                   若训练集没有秩名 (例如自己 LearnTaxa 且未传 rank=), 则**无名**。
#       $confidence 等长的数值向量 (百分制)。
#   它不是 data.frame, 也不是 matrix。此前把它当"rank/taxon/confidence 三列的表"来解析,
#   于是取到的是"级名本身"当分类名, 每一级都匹配不上 -> 全部 NA (表面看像"注释率 0%")。
#   -> 所以: **按 names($taxon) 的秩名取值, 绝不按位置猜**。
#
# 设计原则 (把自己当生产代码写, 而不是一次性探针):
#   1. 输出**必须**与 assignTaxonomy 的返回形状一致: rownames = ASV 序列, 列为
#      Kingdom/Phylum/Class/Order/Family/Genus(+Species)。下游 22 号脚本按 taxa[,6]=Genus
#      和 taxa[,5]=Family 取值, 形状一变就会静默错位。
#   2. **不硬编码"级数=位置"**。SILVA 的分类路径**不等长**(有的序列直接从 phylum 跳到 genus),
#      所以位置法本身就是错的。只在**秩名缺失且级数完全一致**时才允许位置回退;
#      否则**报错退出**, 宁可停也不静默错位。
#   3. 置信度不足的级, DECIPHER 会给 "unclassified_XXX" / "unidentified" 占位串
#      -> 一律转成 NA, 与 assignTaxonomy 用 minBoot 置 NA 的语义对齐 (两边都是"不够格就不报")。
#
# ⚠️ 关于输入的 .RData: 它是从外部下载的**不可信数据**。本文件只做 load() 反序列化
#    (RData 不是脚本, 不会被当成代码执行), 并把它装进一个 parent=emptyenv() 的隔离环境,
#    不使用其中的任何函数对象。仍需记住: 数据来源的可信度决定结论的可信度。

# 秩名 -> 输出列名。**精确匹配**(大小写不敏感), 不做部分匹配 ——
# 否则 "subclass" 会被 "class" 吃掉, "suborder" 会被 "order" 吃掉, 整条路径错位一级。
RANK_ALIASES <- list(
  Kingdom = c("kingdom", "domain", "superkingdom", "regnum"),
  Phylum  = c("phylum", "division"),
  Class   = c("class"),
  Order   = c("order"),
  Family  = c("family"),
  Genus   = c("genus"),
  Species = c("species")
)
# 位置回退时假定的阶梯 (仅在秩名缺失**且**所有序列级数一致时启用)
LEVEL_LADDER <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")

#' 载入 DECIPHER 预训练集 .RData, 返回其中的 Taxa 对象
#'
#' @param path .RData 路径 (实测为 XZ 压缩, load() 可透明读取)
#' @param verbose 打印对象清单与结构摘要
load_idtaxa_ts <- function(path, verbose = TRUE) {
  if (!file.exists(path)) stop("找不到训练集文件: ", path)
  e <- new.env(parent = emptyenv())          # 隔离环境: 不让里面任何东西进入全局
  objs <- load(path, envir = e)
  if (verbose) {
    cat(sprintf("训练集文件: %s (%.1f MiB)\n", basename(path), file.size(path) / 1024^2))
    cat("  内含对象: ", paste(objs, collapse = ", "), "\n", sep = "")
  }
  # 找出训练集对象: 优先 class 含 Taxa 者, 否则取看起来像 (含 taxonomy) 的 list
  ts <- NULL; pick <- NA_character_
  for (nm in objs) {
    o <- get(nm, envir = e)
    if (inherits(o, "Taxa")) { ts <- o; pick <- nm; break }
  }
  if (is.null(ts)) {
    for (nm in objs) {
      o <- get(nm, envir = e)
      if (is.list(o) && length(o) > 0 && any(grepl("taxonomy", names(o), ignore.case = TRUE))) {
        ts <- o; pick <- nm; break
      }
    }
  }
  if (is.null(ts)) stop("在 ", basename(path), " 里没找到 Taxa 训练集对象; 对象清单: ",
                        paste(objs, collapse = ", "))
  if (verbose) {
    cat(sprintf("  选用对象: %s (class=%s)\n", pick, paste(class(ts), collapse = "/")))
    cat(sprintf("  含成员: %s\n", paste(utils::head(names(ts), 8), collapse = ", ")))
    # ★ 秩名清单是本课题的要害: 若最深一级只到 genus, 则拿不到种水平注释。
    rk <- ts$ranks
    if (is.null(rk) || !length(rk)) {
      cat("  ⚠️ 该训练集**不带秩名** (ts$ranks 为空) -> IdTaxa 输出将无名, 只能位置回退。\n")
    } else {
      u <- sort(unique(tolower(as.character(rk))))
      cat(sprintf("  ★ 秩名种类 (%d): %s\n", length(u), paste(u, collapse = ", ")))
      cat(sprintf("  ★ 是否含种水平: %s\n",
                  if (any(u %in% RANK_ALIASES$Species)) "是" else "**否** (只能注释到属)"))
    }
  }
  ts
}

#' 取一条 IdTaxa 结果的 (秩名, 分类名) 对
#'
#' @return list(rank = 字符向量(可能 NULL), taxon = 字符向量)
parse_one_idtaxa <- function(x) {
  if (is.null(x) || !length(x)) return(list(rank = NULL, taxon = character(0)))
  if (is.list(x) && !is.null(x$taxon)) {
    return(list(rank = names(x$taxon), taxon = as.character(x$taxon)))
  }
  if (is.data.frame(x) || is.matrix(x)) {          # 防御: 万一以后版本改成表
    cn <- colnames(x)
    if (!is.null(cn) && all(c("rank", "taxon") %in% cn))
      return(list(rank = as.character(x[, "rank"]), taxon = as.character(x[, "taxon"])))
    return(list(rank = NULL, taxon = as.character(x[, 1])))
  }
  if (!is.null(names(x))) return(list(rank = names(x), taxon = as.character(x)))
  list(rank = NULL, taxon = as.character(x))
}

#' 判定一个值是不是"没结论"的占位串
is_placeholder <- function(v) {
  is.na(v) | !nzchar(v) |
    grepl("^unclassified", v, ignore.case = TRUE) |
    grepl("^unidentified$", v, ignore.case = TRUE) |
    grepl("^unknown", v, ignore.case = TRUE) |
    grepl("^incertae", v, ignore.case = TRUE) |
    grepl("^root$", v, ignore.case = TRUE)
}

#' 把 IdTaxa 的逐序列结果转成 assignTaxonomy 形状的矩阵
#'
#' @param res IdTaxa 返回值 (class "Test" 的 list)
#' @param seqs ASV 序列 (作为 rownames, 与 seqtab 的列名一致)
#' @param drop_species 是否丢掉 Species 列 (默认保留: 种水平是本课题要害)
#' @param verbose 打印秩名与回退模式等诊断
idtaxa_to_matrix <- function(res, seqs, drop_species = FALSE, verbose = TRUE) {
  stopifnot(length(res) == length(seqs))

  cols <- names(RANK_ALIASES)
  if (drop_species) cols <- setdiff(cols, "Species")

  # --- 先看清这一批结果到底有没有秩名 ---
  parsed <- lapply(res, parse_one_idtaxa)
  has_name <- vapply(parsed, function(p) !is.null(p$rank), logical(1))
  n_named <- sum(has_name)
  if (verbose) {
    cat(sprintf("  秩名情况: 有条目 %d / %d (无名者靠位置回退)\n", n_named, length(res)))
    if (n_named > 0) {
      u <- sort(unique(tolower(unlist(lapply(parsed[has_name], `[[`, "rank")))))
      cat(sprintf("  实际出现的秩名 (%d): %s\n", length(u), paste(u, collapse = ", ")))
      cat(sprintf("  其中能映射到输出列的: %s\n",
                  paste(intersect(u, unlist(RANK_ALIASES)), collapse = ", ")))
    }
    lens <- vapply(parsed, function(p) length(p$taxon), integer(1))
    cat(sprintf("  各级数分布: %s%s\n",
                paste(sprintf("%d级x%d", as.integer(names(table(lens))), as.integer(table(lens))),
                      collapse = ", "),
                if (length(unique(lens)) > 1) "   <- 路径不等长, 位置法在此**不可用**" else ""))
  }

  # --- 位置回退的安全闸: 只有"无名**且**级数完全一致"时才允许 ---
  use_positional <- FALSE
  if (n_named < length(res)) {
    lens <- vapply(parsed, function(p) length(p$taxon), integer(1))
    if (length(unique(lens[!has_name])) > 1L) {
      stop("IdTaxa 结果没有秩名, 且各条分类路径**级数不一致** —— 位置法会静默错位, ",
           "因此拒绝继续。请用带秩名的预训练集 (ts$ranks 非空), ",
           "或给 LearnTaxa 传 rank= (taxid data.frame) 以生成秩名。")
    }
    if (max(lens[!has_name]) > length(LEVEL_LADDER) + 1L) {
      stop("位置回退假定最多 ", length(LEVEL_LADDER) + 1L, " 级 (Root + ",
           length(LEVEL_LADDER), "), 实测出现 ", max(lens[!has_name]), " 级, 不敢按位置映射。")
    }
    use_positional <- TRUE
    if (verbose) cat(sprintf("  [回退] 无名且级数一致 (%d 级) -> 按 Root + %s 位置映射\n",
                             max(lens[!has_name]), paste(LEVEL_LADDER, collapse = "/")))
  }

  n <- length(res)
  m <- matrix(NA_character_, nrow = n, ncol = length(cols), dimnames = list(seqs, cols))
  for (i in seq_len(n)) {
    p <- parsed[[i]]
    if (!length(p$taxon)) next
    if (!is.null(p$rank)) {
      rk <- tolower(p$rank); tx <- p$taxon
    } else {
      rk <- c("root", tolower(LEVEL_LADDER))[seq_along(p$taxon)]  # 第 1 位视为 Root
      tx <- p$taxon
    }
    for (k in seq_along(cols)) {
      j <- which(rk %in% RANK_ALIASES[[cols[k]]])
      if (!length(j)) next
      v <- tx[j[1]]
      if (is_placeholder(v)) next
      m[i, k] <- v
    }
  }
  m[!is.na(m) & m == ""] <- NA_character_
  m
}

#' 一行到位: 对 seqtab 跑 IdTaxa, 返回 assignTaxonomy 形状的分类矩阵
#'
#' @param seqtab samples x ASVs 矩阵 (列名 = ASV 序列)
#' @param ts 预训练集 (load_idtaxa_ts 的返回) 或 .RData 路径
#' @param threads 线程数
#' @param threshold 置信度阈值 (DECIPHER 默认 60; 比 dada2 的 minBoot=50 更保守)
#' @param strand "both" 表示方向无关。SILVA 库内序列方向不统一, 必须用 both,
#'               否则会像 93 号探测那样出现异常的极低注释率。
idtaxa_assign <- function(seqtab, ts, threads = 4L, threshold = 60,
                          strand = "both", drop_species = FALSE, verbose = TRUE) {
  suppressPackageStartupMessages(library(DECIPHER))
  suppressPackageStartupMessages(library(Biostrings))
  if (is.character(ts)) ts <- load_idtaxa_ts(ts, verbose = verbose)
  seqs <- colnames(seqtab)
  if (verbose) cat(sprintf("IdTaxa: %d 条 ASV, 阈值 %d, strand=%s, %d 线程\n",
                           length(seqs), threshold, strand, threads))
  t0 <- Sys.time()
  res <- IdTaxa(test = DNAStringSet(seqs), trainingSet = ts,
                strand = strand, threshold = threshold, bootstraps = 100,
                processors = threads, verbose = FALSE)
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  gc()
  if (verbose) cat(sprintf("IdTaxa 完成: %.1f 分钟 (分类阶段与参考库大小基本无关)\n", el))
  m <- idtaxa_to_matrix(res, seqs, drop_species = drop_species, verbose = verbose)
  if (verbose) {
    for (k in seq_len(ncol(m)))
      cat(sprintf("  %-8s 有值 %6d / %6d (%.1f%%)\n", colnames(m)[k],
                  sum(!is.na(m[, k])), nrow(m), 100 * sum(!is.na(m[, k])) / nrow(m)))
  }
  m
}