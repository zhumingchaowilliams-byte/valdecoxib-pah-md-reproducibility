#!/usr/bin/env Rscript
# 06_meta_hypoxia.R (v2) —— 两套独立大鼠低氧肺数据的 Stouffer 合并
# v2 修正：原按两数据集交集（6067）合并，被 GSE159668 的注释规模（6791）截断，
#          导致 176 个化合物靶点中 130 个"未测及"——这是覆盖度假象而非生物学结论。
#          改为并集口径，k=1 时 Z 等于该数据集 z，并记录 k。
suppressPackageStartupMessages({ library(data.table) })
BASE <- Sys.getenv("HAPH_BASE", "/home/user/haph_nettox")
GS <- file.path(BASE, "genesets"); RES <- file.path(BASE, "results")
LOG <- file.path(BASE, "logs/ISSUES.md")
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
issue <- function(tag, msg) cat(sprintf("- **%s** %s: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"), tag, msg),
                                 file = LOG, append = TRUE)

a <- fread(file.path(GS, "hypoxia_lung_full.tsv"))       # GSE159668，6791
b <- fread(file.path(RES, "gse8078_hypoxia_full.tsv"))  # GSE8078，12157
say("GSE159668 ", nrow(a), " 个基因；GSE8078 ", nrow(b), " 个；并集 ", length(union(a$symbol, b$symbol)),
    "；交集 ", length(intersect(a$symbol, b$symbol)))

res <- merge(a[, .(symbol, logFC_159668 = logFC, t_159668 = t, P_159668 = P.Value)],
             b[, .(symbol, logFC_8078 = logFC, t_8078 = t, P_8078 = P.Value)],
             by = "symbol", all = TRUE)
res[, k := (!is.na(P_159668)) + (!is.na(P_8078))]
zA <- sign(res$logFC_159668) * qnorm(1 - res$P_159668 / 2)
zB <- sign(res$logFC_8078)   * qnorm(1 - res$P_8078 / 2)
zA[is.na(zA)] <- 0; zB[is.na(zB)] <- 0
res[, Z := (zA + zB) / sqrt(k)]
res[, P := 2 * pnorm(-abs(Z))]
res[, FDR := p.adjust(P, "BH")]
res[, dir := fifelse(Z > 0, "up", "down")]
res[, agree := fifelse(k == 2, sign(logFC_159668) == sign(logFC_8078), NA)]
res <- res[order(-abs(Z))]
fwrite(res, file.path(RES, "hypoxia_meta_full.tsv"), sep = "\t")

say("k=2（两套均测）", sum(res$k == 2), "；k=1 ", sum(res$k == 1))
say("合并 FDR<0.05: ", sum(res$FDR < 0.05), "；FDR<0.10: ", sum(res$FDR < 0.10),
    "；名义 P<0.05: ", sum(res$P < 0.05), sprintf("（%.3f）", mean(res$P < 0.05)))
say("k=2 且两套同向: ", sum(res$agree %in% TRUE), sprintf("（%.3f）", mean(res$agree, na.rm = TRUE)))
say("名义 P<0.05 的 733 类信号中，k=2 同向占: ",
    sprintf("%.3f", mean(res$agree[res$P < 0.05] %in% TRUE)))

cat("\n关键标记：\n")
chk <- c("HIF1A","LDHA","SLC2A1","BNIP3","PGK1","VEGFA","EDN1","EPAS1","ADM",
         "PTGS1","PTGS2","PTGES","PTGIS","PTGFR","TBXA2R","HMOX1","NOS3")
print(res[symbol %in% chk, .(symbol, k, logFC_159668, logFC_8078, Z, P, FDR, dir, agree)])

issue("低氧合并", sprintf(paste0("GSE159668 与 GSE8078 按 Stouffer 并集合并（并集 %d，交集 %d，k=2 者 %d）。",
      "合并 FDR<0.05 得 %d 个，FDR<0.10 得 %d 个，名义 P<0.05 得 %d 个（%.3f）；k=2 者两套同向占 %.3f。",
      "结论：两套各 3–4 例的大鼠整体肺组织不足以支撑逐基因 FDR，低氧响应只能按集合水平（07 的 GSEA）与逐靶点方向描述"),
      length(union(a$symbol, b$symbol)), length(intersect(a$symbol, b$symbol)), sum(res$k == 2),
      sum(res$FDR < 0.05), sum(res$FDR < 0.10), sum(res$P < 0.05), mean(res$P < 0.05),
      mean(res$agree, na.rm = TRUE)))
say("完成")
