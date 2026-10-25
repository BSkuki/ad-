# 00_install_R_packages.R — 安装本项目所需的 R 包 (用户库, 无需管理员)
# 用法: "C:/Program Files/R/R-4.3.3/bin/Rscript.exe" scripts/R/00_install_R_packages.R
# 日志: results/logs/00_R_install.log

options(repos = c(CRAN = "https://cloud.r-project.org"),
        Ncpus = max(1, parallel::detectCores() - 1))

lib <- "C:/Users/Redmi/AppData/Local/R/win-library/4.3"
dir.create(lib, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib, .libPaths()))

need_cran <- c("metafor", "remotes", "ggpubr", "car", "psych", "glmnet",
               "randomForest", "vegan", "ape", "compositions", "zCompositions")
need_bioc <- c("phyloseq", "ANCOMBC", "Maaslin2", "dada2", "Biostrings",
               "microbiome", "curatedMetagenomicData", "ExperimentHub",
               "MMUPHin", "SummarizedExperiment")

missing <- function(pkgs) pkgs[!vapply(pkgs, requireNamespace, logical(1),
                                       quietly = TRUE)]

cran_missing <- missing(need_cran)
if (length(cran_missing)) {
  message("installing CRAN: ", paste(cran_missing, collapse = ", "))
  install.packages(cran_missing, lib = lib, quiet = FALSE)
}

bioc_missing <- missing(need_bioc)
if (length(bioc_missing)) {
  message("installing Bioconductor: ", paste(bioc_missing, collapse = ", "))
  BiocManager::install(bioc_missing, lib = lib, ask = FALSE, update = FALSE)
}

message("--- final status ---")
for (p in c(need_cran, need_bioc)) {
  ok <- requireNamespace(p, quietly = TRUE)
  message(sprintf("%-28s %s", p, if (ok) "OK" else "MISSING"))
}