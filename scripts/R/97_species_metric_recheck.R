#!/usr/bin/env Rscript
# 97_species_metric_recheck.R — 离线重算 96 号验证的**种级指标** (不重跑 assignTaxonomy)。
#
# 为什么需要这个:
#   96 号首跑报"种级属+种精确命中 0.0% (两组都是 0)", 这是**我自己的口径 bug**, 不是生物学结论。
#   真值侧 species_of() 只取**种加词** (p[7] 的第二个词, 如 "coli"),
#   预报侧 assignTaxonomy 返回的是**完整种级字段** (如 "Escherichia coli")。
#   而 canon_name() 把两边直接拼接比较 -> 真值 "corynebacteriumrenale"
#   vs 预报 "corynebacteriumcorynebacteriumrenale", **永远不可能相等**。
#   另外 "uncultured organism" 里的 "organism" 不在占位串表里, 真值侧被当成了有效种名。
#
# 本脚本只做一件事: 从 96 号已产出的逐条明细 tsv 重算, 两侧**走同一个种加词归一化函数**。
# 不碰参考库、不碰 assignTaxonomy, 秒级完成。
#
# 用法: Rscript --vanilla 97_species_metric_recheck.R <truth.tsv> [out_suffix]

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) { cat("用法: Rscript --vanilla 97_species_metric_recheck.R <truth.tsv>\n"); quit(status = 2) }
TSV <- args[1]
OUT <- if (length(args) >= 2) args[2] else sub("\\.tsv$", "_species_fixed", TSV)

# 与 96 号同源的占位串表, **补上 organism** (96 号里漏了, 于是 "uncultured organism" 被当成有效种)
PLACE <- c("uncultured", "unidentified", "bacterium", "bacteria", "sp", "spp", "metagenome",
           "environmental", "unknown", "cf", "aff", "symbiont", "organism", "endosymbiont")

#' 种级字段 -> 种加词 (唯一归一化口子; 真值与预报**必须**都走这里)
#' SILVA 的种级字段写法很杂: "coli" / "Escherichia coli" / "Nostoc sp. MGCY297" /
#' "uncultured organism"。一律取末位词, 并剔掉占位串与株号 ("MGCY297" 因含数字被正则挡掉)。
epithet_of <- function(field) {
  if (is.na(field) || !nzchar(trimws(field))) return(NA_character_)
  t <- strsplit(trimws(field), "[[:space:]]+")[[1]]
  if (!length(t)) return(NA_character_)
  w <- tolower(sub("\\.$", "", t[length(t)]))
  w <- gsub("^\\[|\\]$", "", w)
  if (w %in% PLACE || !grepl("^[a-z][a-z-]{2,}$", w)) return(NA_character_)
  w
}
canon <- function(g, sp) gsub("[^a-z0-9]", "", tolower(paste(g, sp)))

df <- read.delim(TSV, stringsAsFactors = FALSE, check.names = FALSE,
                 quote = "", na.strings = character(0))
say <- function(...) cat(paste0(...), "\n", sep = "")

say("=== 97_species_metric_recheck ===")
say("明细: ", TSV, "  (", nrow(df), " 条查询)", sep = "")
say("")
say("★ 先看格式差异本身 —— 这是 0.0% 的直接原因:")
say(sprintf("  真值 truth_species 例: %s", paste(head(unique(df$truth_species[nzchar(df$truth_species)]), 6), collapse = " / ")))
say(sprintf("  预报 A_species    例: %s", paste(head(unique(df$A_species[nzchar(df$A_species) & df$A_species != "NA"]), 6), collapse = " / ")))
say("")

truth_g  <- canon(df$truth_genus, "")
e_truth  <- vapply(df$truth_species, epithet_of, character(1))
truth_gs <- ifelse(is.na(e_truth), NA_character_, canon(df$truth_genus, e_truth))

arm <- function(sp_col, tag) {
  raw <- df[[sp_col]]
  e   <- vapply(raw, epithet_of, character(1))          # 预报侧也走同一归一化
  cs_c <- ifelse(is.na(e), NA_character_, canon(df$truth_genus, e))
  ok_s <- !is.na(e)                                      # "报了有效种名" (占位串不算)
  has  <- !is.na(e_truth)                                # 该查询有 L2 真种名
  n    <- sum(has)
  hit  <- has & ok_s & !is.na(truth_gs) & cs_c == truth_gs
  # 属对但种错 (最危险的: 自信地报了一个错的种)
  gcol <- df[[sub("_species$", "_genus", sp_col)]]
  cg_c <- canon(gcol, "")
  genus_ok <- has & !is.na(cg_c) & cg_c == truth_g
  say(sprintf("  [%s] 有 L2 真种名 %d 条 | 报了有效种名 %.1f%% | **属+种精确命中 %.1f%%** | 属对种错 %.1f%% | 未给种 %.1f%%",
              tag, n, 100 * sum(has & ok_s) / n, 100 * sum(hit) / n,
              100 * sum(has & genus_ok & is.na(truth_gs) == FALSE & !hit) / n,
              100 * sum(has & !ok_s) / n))
  list(hit = hit, has = has, ok = ok_s & has)
}

say("===== 重算结果 (分母 = 有 L2 真种名的查询) =====")
a <- arm("A_species", "规则A")
r <- NULL
if ("R_species" %in% names(df)) r <- arm("R_species", "随机对照")

n <- sum(a$has)
say("")
say("===== 关键判定 (种级) =====")
if (!is.null(r)) {
  say(sprintf("  属+种精确命中: 规则A %.1f%%  vs  随机对照 %.1f%%  (差 %+.1f 个百分点)",
              100 * sum(a$hit) / n, 100 * sum(r$hit) / n, 100 * (sum(a$hit) - sum(r$hit)) / n))
} else {
  say(sprintf("  规则A 属+种精确命中: %.1f%%", 100 * sum(a$hit) / n))
}
say("")
say("  逐条对照 (真值 vs 两组预报, 只列真值有 L2 的前 20 条):")
idx <- which(a$has)[seq_len(min(20, sum(a$has)))]
for (i in idx) {
  say(sprintf("    %-5s 真: %-28s %-18s | A: %-30s %-30s %s",
              df$query[i], df$truth_genus[i], df$truth_species[i],
              df$A_genus[i], df$A_species[i], if (a$hit[i]) "<- 命中" else ""))
}

df$truth_epithet  <- e_truth
df$A_epithet      <- vapply(df$A_species, epithet_of, character(1))
if ("R_species" %in% names(df)) df$R_epithet <- vapply(df$R_species, epithet_of, character(1))
df$A_hit_species_fixed <- a$hit
if (!is.null(r)) df$R_hit_species_fixed <- r$hit
write.table(df, paste0(OUT, ".tsv"), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
say("")
say("已写出: ", paste0(OUT, ".tsv"))