#!/usr/bin/env Rscript
# 07_gsea_hypoxia.R —— 用 Hallmark 集合验证低氧模型是否成立（GSEA，而非逐基因 FDR）
# 背景：两套大鼠低氧肺数据逐基因均无 FDR<0.05（06 已证实），只能以集合水平检验模型有效性。
suppressPackageStartupMessages({ library(data.table); library(fgsea) })
BASE <- Sys.getenv("HAPH_BASE", "/home/user/haph_nettox")
GS <- file.path(BASE, "genesets"); RES <- file.path(BASE, "results"); RAW <- file.path(BASE, "data/raw")
LOG <- file.path(BASE, "logs/ISSUES.md")
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
issue <- function(tag, msg) cat(sprintf("- **%s** %s: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"), tag, msg),
                                 file = LOG, append = TRUE)

gmt <- gmtPathways(file.path(RAW, "h.all.v2023.2.Hs.symbols.gmt"))
say("Hallmark 集合 ", length(gmt), " 个；HYPOXIA ", length(gmt$HALLMARK_HYPOXIA), " 基因")

run_gsea <- function(tab, tcol, name) {
  tab <- as.data.frame(tab)
  st <- setNames(tab[[tcol]], tab$symbol)
  st <- st[is.finite(st)]
  st <- st[!duplicated(names(st))]
  st <- sort(st, decreasing = TRUE)
  say(name, "：排序基因 ", length(st), "，t 范围 ", sprintf("%.2f 至 %.2f", min(st), max(st)))
  set.seed(20260901)
  g <- fgsea(pathways = gmt, stats = st, minSize = 15, maxSize = 500, nPermSimple = 10000)
  g <- g[order(g$padj), ]
  g$leadingEdge <- vapply(g$leadingEdge, function(x) paste(head(x, 30), collapse = ","), character(1))
  fwrite(g, file.path(RES, paste0("gsea_hallmark_", name, ".tsv")), sep = "\t")
  h <- g[g$pathway == "HALLMARK_HYPOXIA", ]
  say(sprintf("HALLMARK_HYPOXIA: NES=%.3f，padj=%.3g，size=%d，leadingEdge 前 10: %s",
              h$NES, h$padj, h$size, paste(head(strsplit(h$leadingEdge, ",")[[1]], 10), collapse = ",")))
  say("前 6 条通路: ", paste(head(g$pathway, 6), collapse = " | "))
  g[, .(pathway, size, ES, NES, pval, padj)]
}

say("=== GSE159668（大鼠 HPH 肺，3v3）===")
a <- fread(file.path(GS, "hypoxia_lung_full.tsv"))
ra <- run_gsea(a, "t", "GSE159668")

say("=== GSE8078（大鼠低氧肺，4v4）===")
b <- fread(file.path(RES, "gse8078_hypoxia_full.tsv"))
rb <- run_gsea(b, "t", "GSE8078")

say("=== GSE117261（人 PAH 肺，58v25）===")
d <- fread(file.path(RES, "pah_de_full.tsv"))
rd <- run_gsea(d, "t", "GSE117261")

## 三数据集的 HALLMARK_HYPOXIA 汇总
summ <- rbind(
  data.frame(dataset = "GSE159668", ra[ra$pathway == "HALLMARK_HYPOXIA", .(NES, padj, size)]),
  data.frame(dataset = "GSE8078",   rb[rb$pathway == "HALLMARK_HYPOXIA", .(NES, padj, size)]),
  data.frame(dataset = "GSE117261", rd[rd$pathway == "HALLMARK_HYPOXIA", .(NES, padj, size)])
)
print(summ)
fwrite(summ, file.path(RES, "gsea_hypoxia_summary.tsv"), sep = "\t")
issue("GSEA", sprintf("Hallmark 2023.2.Hs（50 集，HYPOXIA 200 基因），fgsea nPermSimple=1e4。HALLMARK_HYPOXIA 在 GSE159668 NES=%.2f padj=%.2g；GSE8078 NES=%.2f padj=%.2g；GSE117261 NES=%.2f padj=%.2g。集合水平富集用于证明低氧模型成立，逐基因不作显著性声称",
                      summ$NES[1], summ$padj[1], summ$NES[2], summ$padj[2], summ$NES[3], summ$padj[3]))

## 低氧核心基因：Hallmark HYPOXIA 中在两套大鼠数据均同向且该方向与集合 NES 一致者
hs <- gmt$HALLMARK_HYPOXIA
mm <- merge(a[, .(symbol, logFC, t, P.Value)], b[, .(symbol, t8078 = t, logFC8078 = logFC, P8078 = P.Value)],
            by = "symbol")
mm <- mm[symbol %in% hs]
mm$agree <- sign(mm$logFC) == sign(mm$logFC8078)
say("Hallmark HYPOXIA 中在两套大鼠数据均测到的基因: ", nrow(mm), "，同向 ", sum(mm$agree),
    sprintf("（%.3f）", mean(mm$agree)))
fwrite(mm[order(-(abs(mm$t) + abs(mm$t8078)))], file.path(GS, "hypoxia_hallmark_measured.tsv"), sep = "\t")
say("完成")
