#!/usr/bin/env Rscript
# 10_spatial_targets.R (v2, 2026-12-07)
# GSE256539（IPAH 肺 GeoMx DSP）靶点的血管分区定位
# v2 变更：靶点列表不再硬编码，改为动态读取 01 重跑后的亚微摩尔主集
#          （genesets/targets_primary_genes.tsv），并并入机制锚点与全部 CA 家族；
#          旧版漏列 CA2/CA4/CA5B/CA12，与"主集靶点全部进入空间定位"的要求不符。
# 边界：IPAH ≠ HAPH，本层只作结构参照，不写成高原病例证据。
suppressPackageStartupMessages({ library(data.table); library(limma) })
BASE <- Sys.getenv("HAPH_BASE", "/home/user/haph_nettox")
RAW <- file.path(BASE, "data/raw"); RES <- file.path(BASE, "results"); GS <- file.path(BASE, "genesets")
LOG <- file.path(BASE, "logs/ISSUES.md")
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
issue <- function(tag, msg) cat(sprintf("- **%s** %s: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"), tag, msg),
                                 file = LOG, append = TRUE)

f <- file.path(RAW, "GSE256539_series_matrix.txt.gz")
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
say("矩阵: ", nrow(expr), " 基因 × ", ncol(expr), " ROI；值域 ", sprintf("%.2f 至 %.2f", min(expr), max(expr)))

grab1 <- function(tag) {
  l <- grep(paste0("^", tag, "\t"), meta, value = TRUE)[1]
  if (is.na(l)) return(rep(NA_character_, length(gsm)))
  v <- gsub('"', "", strsplit(l, "\t")[[1]][-1])
  if (length(v) != length(gsm)) return(rep(NA_character_, length(gsm)))
  v
}
desc  <- grab1("!Sample_description")
src   <- grab1("!Sample_source_name_ch1")
donor <- grab1("!Sample_characteristics_ch1")
d2 <- grep("^!Sample_characteristics_ch1\t\"?individuial|^!Sample_characteristics_ch1\t\"?individual", meta, value = TRUE)[1]
if (!is.na(d2)) donor <- gsub('"', "", strsplit(d2, "\t")[[1]][-1])
tit   <- grab1("!Sample_title")

roi <- data.table(gsm = colnames(expr), donor = donor, disease = src, compartment = trimws(desc), title = tit)
roi[, disease := fifelse(grepl("IPAH", disease), "IPAH", fifelse(grepl("Control", disease), "Control", NA_character_))]
roi <- roi[!is.na(disease) & !is.na(compartment)]
say("ROI 总数 ", nrow(roi), "；分组："); print(roi[, .N, by = .(disease, compartment)][order(disease, -N)])
say("供体数：Control ", uniqueN(roi[disease == "Control"]$donor), "，IPAH ", uniqueN(roi[disease == "IPAH"]$donor))

## ---- 目标基因：主集动态纳入 ----
prim <- fread(file.path(GS, "targets_primary_genes.tsv"))
tg_primary <- prim$gene
## 机制锚点：前列腺素合成/受体、cGMP 通路、低氧效应轴。主集未覆盖但必须定位的基因
tg_mech <- c("PTGS1","PTGS2","PTGES","PTGES2","PTGIS","PTGDS","PTGFR","TBXA2R","TBXAS1","HPGDS",
             "PLA2G4A","PPARG","PDE5A","ADRA1A","ADRA1B","HMOX1","EDN1","VEGFA","NOS3","HIF1A","LDHA","CAV1")
## CA 家族全取（主集已含 CA2/4/5A/5B/6/9/12/13/14，此处兜住 CA1/CA3/CA7）
tg_ca <- c("CA1","CA2","CA3","CA4","CA5A","CA5B","CA6","CA7","CA9","CA12","CA13","CA14")
tg_all <- unique(c(tg_primary, tg_mech, tg_ca))
tg <- intersect(tg_all, rownames(expr))
miss_prim <- setdiff(tg_primary, rownames(expr))
miss_mech <- setdiff(tg_mech, rownames(expr))
say("主集 ", length(tg_primary), " 个：", paste(tg_primary, collapse = ","))
say("并入机制锚点与 CA 家族后共 ", length(tg_all), " 个，面板内可定位 ", length(tg), " 个")
say("主集缺失（面板未检出）：", if (length(miss_prim)) paste(miss_prim, collapse = ",") else "无")

long <- as.data.table(as.table(expr[tg, roi$gsm, drop = FALSE]))
setnames(long, c("gene", "gsm", "value"))
long <- merge(long, roi, by = "gsm")
sm <- long[, .(mean = mean(value), sd = sd(value), n = .N), by = .(gene, disease, compartment)]
fwrite(sm, file.path(RES, "spatial_target_summary.tsv"), sep = "\t")

## ---- 安全标签 ----
MAP <- c("Intima+Media" = "IM", "Adventitia" = "ADV", "Lymph" = "LYM",
         "Obliterative Lesion" = "OBL", "Plexiform lesion" = "LES", "Plexifirm lesion" = "LES")
roi[, lab := paste0(ifelse(disease == "Control", "C", "I"), "_", MAP[compartment])]
say("标签："); print(roi[, .N, by = lab][order(lab)])
issue("空间层面板", sprintf("GSE256539 的 WTA 面板（%d 个检出基因）不含主集中的 %s，也不含机制锚点中的 %s；数据集内 'Plexiform' 拼作 'Plexifirm'，已按同义处理",
                            nrow(expr),
                            if (length(miss_prim)) paste(miss_prim, collapse = "、") else "（无）",
                            if (length(miss_mech)) paste(miss_mech, collapse = "、") else "（无）"))
roi <- roi[!is.na(lab)]

E <- expr[, roi$gsm, drop = FALSE]
grp <- factor(roi$lab)
don <- factor(roi$donor)
design <- model.matrix(~0 + grp); colnames(design) <- levels(grp)
dc <- duplicateCorrelation(E, design, block = don)
say(sprintf("供体内相关 concordance = %.3f（%d 例供体）", dc$consensus.correlation, uniqueN(don)))

CON <- list(IM = c("I_IM", "C_IM"), ADV = c("I_ADV", "C_ADV"),
            LESvsIM = c("I_LES", "I_IM"), OBLvsIM = c("I_OBL", "I_IM"),
            LESvsADV = c("I_LES", "I_ADV"))
CON <- CON[vapply(CON, function(z) all(z %in% levels(grp)), logical(1))]
say("可估对比：", paste(names(CON), sapply(CON, function(z) paste(z, collapse = " - ")), sep = " = ", collapse = "；"))
exprs_list <- lapply(CON, function(z) sprintf("`%s` - `%s`", z[1], z[2]))
cm <- do.call(makeContrasts, c(exprs_list, list(levels = design)))
fit <- eBayes(contrasts.fit(lmFit(E, design, block = don, correlation = dc$consensus.correlation), cm),
              trend = TRUE, robust = TRUE)

for (cn in colnames(cm)) {
  tt <- topTable(fit, coef = cn, number = Inf, sort.by = "P")
  tt$gene <- rownames(tt)
  say(cn, " 前 8: ", paste(sprintf("%s(%.2f)", tt$gene[1:8], tt$logFC[1:8]), collapse = ", "))
  fwrite(tt, file.path(RES, paste0("spatial_de_", cn, ".tsv")), sep = "\t")
}

out <- rbindlist(lapply(colnames(cm), function(cn) {
  tt <- topTable(fit, coef = cn, number = Inf, sort.by = "none")
  tt$gene <- rownames(tt)
  as.data.table(tt)[gene %in% tg, .(gene, contrast = cn, logFC, t, P.Value, adj.P.Val)]
}))
out[, in_primary := gene %in% tg_primary]
fwrite(out, file.path(RES, "spatial_target_de.tsv"), sep = "\t")

## ---- CA / PTGS / PTGDS 专项面板 ----
KEY <- unique(c(tg_ca, "PTGS1","PTGS2","PTGES","PTGES2","PTGIS","PTGDS","PTGFR","TBXA2R","TBXAS1"))
KEY <- intersect(KEY, tg)
kp <- out[gene %in% KEY]
kw <- dcast(kp, gene ~ contrast, value.var = "logFC")
kw <- merge(kw, dcast(kp, gene ~ contrast, value.var = "adj.P.Val"), by = "gene",
            suffixes = c("_logFC", "_adjP"))
kw[, best_abs_logFC := apply(.SD, 1, function(z) max(abs(z), na.rm = TRUE)),
   .SDcols = intersect(paste0(names(CON), "_logFC"), names(kw))]
setorder(kw, -best_abs_logFC)
fwrite(kw, file.path(RES, "spatial_key_panel.tsv"), sep = "\t")
cat("\n=== CA / PTGS / PTGDS 空间定位（logFC 与 adjP）===\n")
print(kw)

cat("\n=== 主集靶点：logFC 矩阵 ===\n")
print(dcast(out[in_primary == TRUE], gene ~ contrast, value.var = "logFC")[order(gene)])
cat("\n=== 主集靶点：adj.P 矩阵 ===\n")
print(dcast(out[in_primary == TRUE], gene ~ contrast, value.var = "adj.P.Val")[order(gene)])

sig_n <- out[in_primary == TRUE & adj.P.Val < 0.05, uniqueN(gene)]
issue("空间层", sprintf(paste0("GSE256539 纳入 %d 个 ROI（Control %d、IPAH %d），供体 %d 例；按供体做 duplicateCorrelation（concordance=%.3f）。",
      "分区按 description 划分。靶点集改为动态读取主集（%d 个，面板内可定位 %d 个）并并入机制锚点与 CA 家族，合计 %d 个；",
      "主集靶点中任一对比 adjP<0.05 者 %d 个。IPAH 为特发性 PAH，与高原 HAPH 不同源，本层只作血管结构参照"),
      nrow(roi), sum(roi$disease == "Control"), sum(roi$disease == "IPAH"), uniqueN(don), dc$consensus.correlation,
      length(tg_primary), length(intersect(tg_primary, tg)), length(tg), sig_n))
say("完成")
