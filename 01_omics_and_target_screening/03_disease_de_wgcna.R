#!/usr/bin/env Rscript
# 03_disease_de_wgcna.R —— GSE117261 人 PAH 肺组织：差异表达 + WGCNA，产出疾病端基因集
# v2 2026-12-06 修正：①GSM 号 sub() 只去首个引号导致列名全 NA；②无截距设计下 topTable(coef)
# 取到的是组均值而非差值（曾致 13002 基因"全部显著、全部上调"）。改用 contrasts.fit。
suppressPackageStartupMessages({
  library(data.table); library(limma); library(WGCNA)
})
options(stringsAsFactors = FALSE)
BASE <- Sys.getenv("HAPH_BASE", "/home/user/haph_nettox")
RAW <- file.path(BASE, "data/raw"); GS <- file.path(BASE, "genesets"); RES <- file.path(BASE, "results")
LOG <- file.path(BASE, "logs/ISSUES.md")
dir.create(RES, showWarnings = FALSE, recursive = TRUE)
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
issue <- function(tag, msg) cat(sprintf("- **%s** %s: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"), tag, msg),
                                 file = LOG, append = TRUE)

## ---------- 读 series matrix ----------
f <- file.path(RAW, "GSE117261_series_matrix.txt.gz")
con <- gzfile(f, "r"); lines <- readLines(con, warn = FALSE); close(con)
idx <- grep("^\"?ID_REF\"?\t", lines)[1]
if (is.na(idx)) stop("ID_REF 未找到")
meta <- lines[seq_len(idx - 1)]
dat <- as.data.frame(fread(text = paste(lines[idx:length(lines)], collapse = "\n"), sep = "\t",
                           header = TRUE, quote = "\"", na.strings = c("", "NA", "null")))
rownames(dat) <- as.character(dat[[1]])
expr <- as.matrix(dat[, -1, drop = FALSE])
say("矩阵: ", nrow(expr), " 探针簇 × ", ncol(expr), " 样本")

## 关键修正：gsub 而非 sub，去掉全部引号
gsm <- gsub('"', "", strsplit(sub("^!Sample_geo_accession\t", "", grep("^!Sample_geo_accession", meta, value = TRUE)[1]), "\t")[[1]])
mm <- match(colnames(expr), gsm)
stopifnot(!any(is.na(mm)), length(mm) == ncol(expr))
colnames(expr) <- gsm[mm]

get_field <- function(key) {
  hit <- grep("^!Sample_characteristics_ch1\t", meta, value = TRUE)
  for (l in hit) {
    v <- gsub('"', "", strsplit(sub("^!Sample_characteristics_ch1\t", "", l), "\t")[[1]])
    if (length(v) && grepl(paste0("^", key, ":\\s*"), v[1])) return(trimws(sub(paste0("^", key, ":\\s*"), "", v)))
  }
  rep(NA_character_, length(gsm))
}
grp  <- get_field("clinical_group")
sexv <- get_field("Sex")
sub_t<- get_field("pah_subtype")
say("分组: ", paste(names(table(grp)), table(grp), sep = "=", collapse = ", "))
say("性别: ", paste(names(table(sexv)), table(sexv), sep = "=", collapse = ", "))

status <- ifelse(grp == "all PAH", "PAH", ifelse(grp == "FD", "Control", NA))
keep_s <- !is.na(status)
expr <- expr[, keep_s, drop = FALSE]; status <- status[keep_s]; sexv <- sexv[keep_s]
say("纳入样本: ", length(status), " (PAH ", sum(status == "PAH"), ", Control ", sum(status == "Control"), ")")
say("性别×组: Female PAH ", sum(sexv == "Female" & status == "PAH"), "/ Control ", sum(sexv == "Female" & status == "Control"),
    "；Male PAH ", sum(sexv == "Male" & status == "PAH"), "/ Control ", sum(sexv == "Male" & status == "Control"))
issue("分组", sprintf("GSE117261 纳入 %d 例（PAH %d，Failed Donor %d）。控制组为脑死亡供体肺，非健康活体；女性占 PAH 组 %d/%d、对照组 %d/%d，性别与病组强相关，主分析校正性别，另做不校正的敏感性分析",
                      length(status), sum(status == "PAH"), sum(status == "Control"),
                      sum(sexv == "Female" & status == "PAH"), sum(status == "PAH"),
                      sum(sexv == "Female" & status == "Control"), sum(status == "Control")))

## ---------- 注释 ----------
af <- file.path(RAW, "GPL6244.annot.gz")
ah <- readLines(gzfile(af, "r"), n = 40, warn = FALSE)
ai <- grep("platform_table_begin", ah)[1]
ann <- fread(af, skip = ai, sep = "\t", header = TRUE, quote = "", fill = TRUE,
             select = c("ID", "Gene symbol"))
setnames(ann, c("id", "symbol"))
ann <- ann[!is.na(symbol) & symbol != ""]
ann[, symbol := tstrsplit(symbol, "///", fixed = TRUE)[[1]]]
ann[, symbol := trimws(symbol)]
ann <- ann[!is.na(symbol) & symbol != ""]
say("注释表: ", nrow(ann), " 条有符号映射")
map <- ann[match(rownames(expr), ann$id)]
n_map <- sum(!is.na(map$symbol))
say(sprintf("探针簇映射率: %.3f (%d/%d)", n_map / nrow(expr), n_map, nrow(expr)))
issue("映射", sprintf("GSE117261 用 GPL6244 注释映射，探针簇到基因符号映射率 %.3f（%d/%d）；一符号多探针取平均表达最高者",
                      n_map / nrow(expr), n_map, nrow(expr)))

ok <- !is.na(map$symbol)
expr <- expr[ok, , drop = FALSE]; sym <- map$symbol[ok]
ord <- order(-rowMeans(expr))
expr <- expr[ord, , drop = FALSE]; sym <- sym[ord]
keep_g <- !duplicated(sym)
expr <- expr[keep_g, , drop = FALSE]; rownames(expr) <- sym[keep_g]
say("基因层: ", nrow(expr))

## ---------- 表达过滤 + 差异 ----------
keep <- rowMeans(expr) > 4 & rowSums(expr > 3) >= ncol(expr) * 0.5
expr <- expr[keep, , drop = FALSE]
say("表达过滤后: ", nrow(expr))

sex_f <- factor(sexv, levels = c("Female", "Male"))
st_f  <- factor(status, levels = c("Control", "PAH"))
design <- model.matrix(~0 + st_f + sex_f)
colnames(design) <- c("Control", "PAH", "sexMale")
cm <- makeContrasts(PAHvsControl = PAH - Control, levels = design)
fit <- eBayes(contrasts.fit(lmFit(expr, design), cm), trend = TRUE)
tt <- topTable(fit, coef = "PAHvsControl", number = Inf, sort.by = "t")
tt$symbol <- rownames(tt)
say("logFC 值域: ", paste(signif(range(tt$logFC), 3), collapse = " 至 "),
    "；正值 ", sum(tt$logFC > 0), "，负值 ", sum(tt$logFC < 0))
say("FDR<0.05: ", sum(tt$adj.P.Val < 0.05),
    "；FDR<0.05 且 |logFC|>0.585: ", sum(tt$adj.P.Val < 0.05 & abs(tt$logFC) > 0.585))
fwrite(tt, file.path(RES, "pah_de_full.tsv"), sep = "\t")

FCL <- 0.585
deg <- tt[tt$adj.P.Val < 0.05 & abs(tt$logFC) > FCL, ]
say("DEG 数量: ", nrow(deg), "（上调 ", sum(deg$logFC > 0), "，下调 ", sum(deg$logFC < 0), "）")
say("上调前 10: ", paste(head(deg$symbol[deg$logFC > 0], 10), collapse = ","))
say("下调前 10: ", paste(head(deg$symbol[deg$logFC < 0], 10), collapse = ","))
issue("DEG", sprintf("GSE117261 PAH vs Failed Donor：FDR<0.05 且 |logFC|>%.3f 得 %d 个（上 %d、下 %d），校正性别；limma trend=TRUE",
                     FCL, nrow(deg), sum(deg$logFC > 0), sum(deg$logFC < 0)))

## 敏感性：不校正性别
design2 <- model.matrix(~0 + st_f); colnames(design2) <- c("Control", "PAH")
fit2 <- eBayes(contrasts.fit(lmFit(expr, design2),
              makeContrasts(PAHvsControl = PAH - Control, levels = design2)), trend = TRUE)
tt2 <- topTable(fit2, coef = "PAHvsControl", number = Inf, sort.by = "t"); tt2$symbol <- rownames(tt2)
deg2 <- tt2[tt2$adj.P.Val < 0.05 & abs(tt2$logFC) > FCL, ]
ovl <- sum(deg$symbol %in% deg2$symbol)
say("敏感性（不校正性别）DEG ", nrow(deg2), "，与主分析重叠 ", ovl, " (",
    sprintf("%.3f", ovl / nrow(deg)), ")")
issue("敏感性", sprintf("GSE117261 不校正性别时 DEG %d 个，与主分析重叠 %d（%.3f）；方向一致率（重叠基因 logFC 同号）%s",
                        nrow(deg2), ovl, ovl / nrow(deg),
                        {
                          ci <- match(intersect(deg$symbol, deg2$symbol), deg$symbol)
                          cj <- match(intersect(deg$symbol, deg2$symbol), deg2$symbol)
                          sprintf("%.3f", mean(sign(deg$logFC[ci]) == sign(deg2$logFC[cj])))
                        }))

## ---------- WGCNA ----------
wgc <- tryCatch({
  v <- apply(expr, 1, var)
  sel <- names(sort(v, decreasing = TRUE))[1:min(8000, length(v))]
  datExpr <- t(expr[sel, , drop = FALSE])
  stopifnot(!any(is.na(rownames(datExpr))), !any(duplicated(rownames(datExpr))))
  gsg <- goodSamplesGenes(datExpr, verbose = 0)
  if (!gsg$allOK) { datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]; say("WGCNA 剔除不合格基因 ", sum(!gsg$goodGenes)) }
  st <- pickSoftThreshold(datExpr, powerVector = c(1:10, 12, 14, 16), networkType = "signed", verbose = 0)
  pw <- st$powerEstimate
  if (is.na(pw)) { pw <- 12; say("软阈值未达 0.8，改用 12 并记录"); issue("WGCNA", "软阈值未达 0.8，改用 12") }
  say("WGCNA 软阈值: ", pw, "；样本 ", nrow(datExpr), "，基因 ", ncol(datExpr))
  net <- blockwiseModules(datExpr, power = pw, networkType = "signed", TOMType = "signed",
                          minModuleSize = 30, mergeCutHeight = 0.25, numericLabels = TRUE,
                          pamRespectsDendro = FALSE, maxBlockSize = 10000, verbose = 0)
  me <- moduleEigengenes(datExpr, net$colors)$eigengenes
  tr <- ifelse(status == "PAH", 1, 0)
  out <- data.frame()
  for (m in colnames(me)) {
    r <- cor(me[[m]], tr, use = "p")
    p <- corPvalueStudent(r, nrow(datExpr))
    out <- rbind(out, data.frame(module = m, n = sum(net$colors == as.integer(sub("ME", "", m))),
                                 cor = r, p = p))
  }
  out <- out[order(-abs(out$cor)), ]
  say("模块与疾病相关性前 5:"); print(head(out, 5))
  fwrite(out, file.path(RES, "pah_wgcna_module_trait.tsv"), sep = "\t")
  ## ME0 是 grey 模块，即未能归入任何模块的基因集合，不是共表达模块，必须排除
  grey_n <- if (any(out$module == "ME0")) out$n[out$module == "ME0"] else 0L
  grey_r <- if (any(out$module == "ME0")) out$cor[out$module == "ME0"] else NA_real_
  out2 <- out[out$module != "ME0", , drop = FALSE]
  sig <- out2[abs(out2$cor) > 0.3 & out2$p < 0.05, , drop = FALSE]
  say("排除 ME0（grey，", grey_n, " 基因）后，候选模块 ", nrow(out2),
      "，显著模块 ", nrow(sig), "，涉及基因 ", sum(sig$n))
  issue("WGCNA", sprintf("模块-性状表中原含 ME0（grey 未聚类集合，%d 基因，r=%.3f），已从显著模块与 hub 提取中排除；排除后显著模块 %d 个",
                         grey_n, grey_r, nrow(sig)))
  if (nrow(sig) == 0) return(NULL)
  kme <- signedKME(datExpr, me)   # 列名为 kME<编号>，不是 ME<编号>
  mod_all <- data.frame(symbol = colnames(datExpr),
                        module = paste0("ME", net$colors),
                        kME_signed = NA_real_)
  hub_df <- data.frame()
  for (m in sig$module) {
    k <- kme[[paste0("kME", sub("^ME", "", m))]]
    if (is.null(k)) { say("模块 ", m, " 的 kME 列缺失，跳过"); next }
    names(k) <- colnames(datExpr)
    mod_all$kME_signed[match(names(k), mod_all$symbol)] <- as.numeric(k)
    take <- names(sort(abs(k), decreasing = TRUE))[1:min(200, length(k))]
    hub_df <- rbind(hub_df, data.frame(symbol = take, module = m, kME = as.numeric(k[take])))
  }
  hub_df <- hub_df[!duplicated(hub_df$symbol), ]
  fwrite(hub_df, file.path(RES, "pah_wgcna_hubs.tsv"), sep = "\t")
  fwrite(mod_all, file.path(RES, "pah_wgcna_modules_all.tsv"), sep = "\t")
  say("hub 基因数: ", nrow(hub_df), "；模块归属表 ", nrow(mod_all), " 行")
  list(hub = hub_df$symbol, hub_df = hub_df, modules = sig, power = pw, nmod = nrow(out))
}, error = function(e) { say("WGCNA 失败: ", conditionMessage(e)); issue("WGCNA", paste("GSE117261 WGCNA 失败:", conditionMessage(e))); NULL })

## ---------- 合并 ----------
deg_sym <- deg$symbol
hub_sym <- if (is.null(wgc)) character(0) else wgc$hub
all_sym <- unique(c(deg_sym, hub_sym))
out <- data.frame(symbol = all_sym,
                  in_deg = all_sym %in% deg_sym,
                  in_wgcna = all_sym %in% hub_sym)
out$logFC <- tt$logFC[match(out$symbol, tt$symbol)]
out$adj.P.Val <- tt$adj.P.Val[match(out$symbol, tt$symbol)]
out$module <- if (is.null(wgc)) NA_character_ else wgc$hub_df$module[match(out$symbol, wgc$hub_df$symbol)]
out$kME <- if (is.null(wgc)) NA_real_ else wgc$hub_df$kME[match(out$symbol, wgc$hub_df$symbol)]
out$source <- ifelse(out$in_deg & out$in_wgcna, "both",
              ifelse(out$in_deg, "DEG", "WGCNA"))
fwrite(out, file.path(GS, "pah_disease_genes.tsv"), sep = "\t")
say("疾病端基因集: ", nrow(out), " 个（DEG ", sum(out$in_deg), "，WGCNA ", sum(out$in_wgcna),
    "，交集 ", sum(out$in_deg & out$in_wgcna), "）")
say("完成")
