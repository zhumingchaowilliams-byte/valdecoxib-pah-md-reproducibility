#!/usr/bin/env Rscript
# 11_gse1909_timecourse.R —— GSE1909（BALB/c 全肺，缺氧 1–21 d + 恢复 22–35 d）时间趋势印证
# 设计真相：每个时间点 4 张阵列 = 缺氧 5 只池 vs 时相匹配对照 5 只池，属技术重复，不是生物学重复。
#           故本数据集只用于"方向与时间趋势"，不作统计推断，也不并入 06 的 Stouffer 合并。
# 双色方向：逐阵列用一组经典低氧诱导基因的平均 log2 比值定方向，为负则整列翻转，并记录翻转数。
suppressPackageStartupMessages({ library(data.table); library(fgsea) })
BASE <- Sys.getenv("HAPH_BASE", "/home/user/haph_nettox")
RAW <- file.path(BASE, "data/raw"); GS <- file.path(BASE, "genesets"); RES <- file.path(BASE, "results")
LOG <- file.path(BASE, "logs/ISSUES.md")
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
issue <- function(tag, msg) cat(sprintf("- **%s** %s: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"), tag, msg),
                                 file = LOG, append = TRUE)

f <- file.path(RAW, "GSE1909_series_matrix.txt.gz")
lines <- readLines(gzfile(f, "r"), warn = FALSE)
idx <- grep("^\"?ID_REF\"?\t", lines)[1]
meta <- lines[seq_len(idx - 1)]
dat <- as.data.frame(fread(text = paste(lines[idx:length(lines)], collapse = "\n"), sep = "\t",
                           header = TRUE, quote = "\"", na.strings = c("", "NA", "null")))
rownames(dat) <- as.character(dat[[1]])
expr <- as.matrix(dat[, -1, drop = FALSE])
tit <- gsub('"', "", strsplit(sub("^!Sample_title\t", "", grep("^!Sample_title", meta, value = TRUE)[1]), "\t")[[1]])
stopifnot(length(tit) == ncol(expr))
colnames(expr) <- tit
say("矩阵: ", nrow(expr), " 探针 × ", ncol(expr), " 阵列；值域 ", sprintf("%.2f 至 %.2f", min(expr, na.rm = TRUE), max(expr, na.rm = TRUE)))
say("缺失比例: ", sprintf("%.3f", mean(is.na(expr))))

## ---- 注释 ----
ah <- readLines(gzfile(file.path(RAW, "GPL1674.annot.gz"), "r"), n = 60, warn = FALSE)
ai <- grep("platform_table_begin", ah)[1]
ann <- fread(file.path(RAW, "GPL1674.annot.gz"), skip = ai, sep = "\t", header = TRUE, quote = "",
             fill = TRUE, select = c("ID", "Gene symbol"))
setnames(ann, c("id", "symbol"))
ann <- ann[!is.na(symbol) & symbol != ""]
ann[, symbol := tstrsplit(symbol, "///", fixed = TRUE)[[1]]]
ann[, symbol := toupper(trimws(symbol))]
ann <- ann[!is.na(symbol) & symbol != ""][!duplicated(id)]
map <- ann[match(rownames(expr), ann$id)]
say("探针映射率: ", sprintf("%.3f (%d/%d)", mean(!is.na(map$symbol)), sum(!is.na(map$symbol)), nrow(expr)))

ok <- !is.na(map$symbol)
E <- expr[ok, , drop = FALSE]; sym <- map$symbol[ok]
ord <- order(-rowMeans(E, na.rm = TRUE))
E <- E[ord, , drop = FALSE]; sym <- sym[ord]
keep <- !duplicated(sym)
E <- E[keep, , drop = FALSE]; rownames(E) <- sym[keep]
say("基因层: ", nrow(E))

## ---- 双色方向标定 ----
CANON <- c("PGK1","LDHA","VEGFA","BNIP3","ADM","SLC2A1","HK2","PDK1","EGLN3","NDRG1","PFKL","ALDOA")
cc <- intersect(CANON, rownames(E))
say("方向标定基因命中 ", length(cc), "/", length(CANON), "：", paste(cc, collapse = ","))
stopifnot(length(cc) >= 6)
orient <- colMeans(E[cc, , drop = FALSE], na.rm = TRUE)
flip <- orient < 0
say("需要翻转的阵列: ", sum(flip), "/", ncol(E))
E[, flip] <- -E[, flip]
say("翻转后标定基因均值范围 ", sprintf("%.2f 至 %.2f", min(orient), max(orient)))

tp <- as.integer(sub(".*day ([0-9]+).*", "\\1", colnames(E)))
phase <- ifelse(tp <= 21, "hypoxia", "recovery")
say("时间点: ", paste(sort(unique(tp)), collapse = ","))

## ---- 逐时间点均值 ----
tpmean <- sapply(sort(unique(tp)), function(d) rowMeans(E[, tp == d, drop = FALSE], na.rm = TRUE))
colnames(tpmean) <- paste0("d", sort(unique(tp)))
fwrite(data.table(symbol = rownames(tpmean), tpmean), file.path(RES, "gse1909_timecourse_matrix.tsv"), sep = "\t")

hs <- gmtPathways(file.path(RAW, "h.all.v2023.2.Hs.symbols.gmt"))$HALLMARK_HYPOXIA
hh <- intersect(hs, rownames(tpmean))
say("Hallmark HYPOXIA 命中 ", length(hh), " 基因")
hall <- colMeans(tpmean[hh, , drop = FALSE], na.rm = TRUE)
say("Hallmark HYPOXIA 各时间点平均 log2 比值：")
print(round(hall, 3))
issue("GSE1909", sprintf(paste0("BALB/c 全肺，缺氧 1–21 d 与恢复 22–35 d，每时间点 4 张双色阵列，但为 5 只池 vs 5 只池的技术重复，无生物学重复。",
      "逐阵列以 %d 个经典低氧基因定方向（翻转 %d 列）。Hallmark HYPOXIA 平均 log2 比值为 %s。本数据只作方向与时间趋势印证，不并入合并检验"),
      length(cc), sum(flip), paste(sprintf("d%s=%.2f", names(hall), hall), collapse = "，")))

## ---- 目标基因轨迹 ----
tg <- c("PTGS1","PTGS2","PTGES","PTGIS","PTGFR","TBXA2R","MAPK14","PDE5A","ADRA1A","EDN1",
        "VEGFA","HMOX1","NOS3","HIF1A","LDHA","CA9")
tg <- intersect(tg, rownames(tpmean))
say("目标基因轨迹：")
print(round(tpmean[tg, , drop = FALSE], 3))

## ---- 与两套大鼠数据的相关（day 21 为主）----
mt <- fread(file.path(RES, "hypoxia_meta_full.tsv"))
for (d in c("d1", "d7", "d21")) {
  com <- intersect(rownames(tpmean), mt$symbol)
  x <- tpmean[com, d]; y <- mt$Z[match(com, mt$symbol)]
  okk <- is.finite(x) & is.finite(y)
  say(sprintf("%s 与两套大鼠合并 Z 的 Spearman rho = %.4f（n=%d）",
              d, cor(x[okk], y[okk], method = "spearman"), sum(okk)))
}
issue("GSE1909 一致性", sprintf("GSE1909 第 21 天与两套大鼠合并 Z 的 Spearman rho = %.3f",
      { com <- intersect(rownames(tpmean), mt$symbol); x <- tpmean[com, "d21"]; y <- mt$Z[match(com, mt$symbol)]
        okk <- is.finite(x) & is.finite(y); cor(x[okk], y[okk], method = "spearman") }))
say("完成")
