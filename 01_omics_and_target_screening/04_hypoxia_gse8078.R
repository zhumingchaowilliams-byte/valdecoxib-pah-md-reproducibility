#!/usr/bin/env Rscript
# 04_hypoxia_gse8078.R (v2, 2026-12-07)
# 修正：废除 toupper() 映射，改 babelgene 直系同源表；limma 在大鼠符号层面完成后再映射。
# 映射规则：一鼠对多人 → support_n 最高；多鼠对一人 → AveExpr 最高。
suppressPackageStartupMessages({
  library(data.table); library(limma); library(babelgene)
})
BASE <- Sys.getenv("HAPH_BASE", "/home/user/haph_nettox")
RAW <- file.path(BASE, "data/raw"); GS <- file.path(BASE, "genesets"); RES <- file.path(BASE, "results")
LOG <- file.path(BASE, "logs/ISSUES.md")
dir.create(RES, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
issue <- function(tag, msg) cat(sprintf("- **%s** %s: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"), tag, msg),
                                 file = LOG, append = TRUE)

f <- file.path(RAW, "GSE8078_series_matrix.txt.gz")
lines <- readLines(gzfile(f, "r"), warn = FALSE)
idx <- grep("^\"?ID_REF\"?\t", lines)[1]
meta <- lines[seq_len(idx - 1)]
dat <- as.data.frame(fread(text = paste(lines[idx:length(lines)], collapse = "\n"), sep = "\t",
                           header = TRUE, quote = "\"", na.strings = c("", "NA", "null")))
rownames(dat) <- as.character(dat[[1]])
expr <- as.matrix(dat[, -1, drop = FALSE])
gsm <- gsub('"', "", strsplit(sub("^!Sample_geo_accession\t", "", grep("^!Sample_geo_accession", meta, value = TRUE)[1]), "\t")[[1]])
stopifnot(length(gsm) == ncol(expr))
colnames(expr) <- gsm
tl <- gsub('"', "", strsplit(sub("^!Sample_title\t", "", grep("^!Sample_title", meta, value = TRUE)[1]), "\t")[[1]])
say("样本数: ", ncol(expr))

grp <- ifelse(grepl("Control", tl), "Control",
       ifelse(grepl("Hypoxia alone", tl), "HypoxiaAlone", "Other"))
say("分组: ", paste(names(table(grp)), table(grp), sep = "=", collapse = ", "))
keep <- grp %in% c("Control", "HypoxiaAlone")
expr <- expr[, keep, drop = FALSE]; grp <- grp[keep]
say("纳入: Control ", sum(grp == "Control"), "，Hypoxia alone ", sum(grp == "HypoxiaAlone"))

## 注释到 大鼠符号
af <- file.path(RAW, "GPL1355.annot.gz")
ah <- readLines(gzfile(af, "r"), n = 40, warn = FALSE)
ai <- grep("platform_table_begin", ah)[1]
ann <- fread(af, skip = ai, sep = "\t", header = TRUE, quote = "", fill = TRUE)
setnames(ann, 1, "id")
symcol <- grep("^Gene symbol$", names(ann), value = TRUE)[1]
ann <- ann[, c("id", symcol), with = FALSE]; setnames(ann, c("id", "symbol"))
ann <- ann[!is.na(symbol) & symbol != ""]
ann[, symbol := tstrsplit(symbol, "///", fixed = TRUE)[[1]]]
ann[, symbol := trimws(symbol)]
ann <- ann[!is.na(symbol) & symbol != ""]
map <- ann[match(rownames(expr), ann$id)]
say(sprintf("探针映射到大鼠符号: %.3f (%d/%d)", mean(!is.na(map$symbol)), sum(!is.na(map$symbol)), nrow(expr)))

ok <- !is.na(map$symbol)
expr <- expr[ok, , drop = FALSE]; ratsym <- map$symbol[ok]
ord <- order(-rowMeans(expr)); expr <- expr[ord, , drop = FALSE]; ratsym <- ratsym[ord]
kg <- !duplicated(ratsym)
expr <- expr[kg, , drop = FALSE]; rownames(expr) <- ratsym[kg]
say("大鼠基因层: ", nrow(expr), "；值域 ", paste(signif(range(expr), 3), collapse = " 至 "))
mx <- max(expr, na.rm = TRUE)
say("最大值 ", signif(mx, 4), if (mx > 50) " → 原始强度，执行 log2" else " → 已是 log2 尺度")
if (mx > 50) { expr[expr < 1] <- 1; expr <- log2(expr) }

## 表达门槛取 3 而非 4：Car12（CA12）均值 3.68，属低丰度低氧诱导型，
## 门槛 4 会系统性排除这类基因，与靶点可及性分析的目的相悖。
keep2 <- rowMeans(expr) > 3
expr <- expr[keep2, , drop = FALSE]
say("表达过滤后（均值>3）: ", nrow(expr))

design <- model.matrix(~0 + factor(grp, levels = c("Control", "HypoxiaAlone")))
colnames(design) <- c("Control", "Hypoxia")
fit <- eBayes(contrasts.fit(lmFit(expr, design), makeContrasts(Hypoxia - Control, levels = design)), trend = TRUE)
tt <- topTable(fit, number = Inf, sort.by = "t")
tt$symbol_rat <- rownames(tt)
tt <- as.data.frame(tt)
say("大鼠基因层差异完成: ", nrow(tt))

## ---------- 同源映射 ----------
om <- as.data.table(orthologs(genes = tt$symbol_rat, species = "rat", human = FALSE))
om[, support_n := as.integer(support_n)]
setorder(om, symbol, -support_n, human_symbol)
one <- om[!duplicated(symbol)]
n_multi <- om[, .N, by = symbol][N > 1, .N]
say(sprintf("babelgene 覆盖 %d/%d 个大鼠符号；一对多 %d 个", uniqueN(one$symbol), nrow(tt), n_multi))
tt$symbol <- one$human_symbol[match(tt$symbol_rat, one$symbol)]
n_ok <- sum(!is.na(tt$symbol))
say(sprintf("并入人符号: %d/%d (%.3f)", n_ok, nrow(tt), n_ok / nrow(tt)))
issue("映射", sprintf("GSE8078 大鼠→人改用 babelgene 同源表；%d 个大鼠符号中 %d 个获得人符号（%.3f），一对多 %d 个取 support_n 最高者",
                      nrow(tt), n_ok, n_ok / nrow(tt), n_multi))

tt <- tt[!is.na(tt$symbol), ]
tt <- tt[order(-tt$AveExpr), ]      # 多鼠对一人：取 AveExpr 最高
tt <- tt[!duplicated(tt$symbol), ]
tt <- tt[order(-tt$t), ]
say("去重后人源基因数: ", nrow(tt))

for (g in c("CA1","CA2","CA4","CA5B","CA9","CA12","PTGS1","PTGS2")) {
  r <- tt[tt$symbol == g, ]
  if (nrow(r)) say(sprintf("  %s <- %s  t=%.2f P=%.3g", g, r$symbol_rat[1], r$t[1], r$P.Value[1]))
  else         say(sprintf("  %s 未获得", g))
}

say("FDR<0.05: ", sum(tt$adj.P.Val < 0.05), "；名义 P<0.05: ", sum(tt$P.Value < 0.05))
COLS <- c("symbol","symbol_rat","logFC","AveExpr","t","P.Value","adj.P.Val")
fwrite(tt[, COLS], file.path(RES, "gse8078_hypoxia_full.tsv"), sep = "\t")

N <- 200
up8 <- head(tt[tt$t > 0, ], N); dn8 <- head(tt[tt$t < 0, ], N)
fwrite(up8[, COLS], file.path(GS, "hypoxia_gse8078_up.tsv"), sep = "\t")
fwrite(dn8[, COLS], file.path(GS, "hypoxia_gse8078_down.tsv"), sep = "\t")
say("上调前 10: ", paste(up8$symbol[1:min(10,nrow(up8))], collapse = ","))
say("下调前 10: ", paste(dn8$symbol[1:min(10,nrow(dn8))], collapse = ","))
say("完成")
