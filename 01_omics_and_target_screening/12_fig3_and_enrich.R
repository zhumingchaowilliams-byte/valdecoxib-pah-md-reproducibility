#!/usr/bin/env Rscript
# 12_fig3_and_enrich.R —— 主图 F3 数据（靶点二维可及性图）+ 可及靶点的 Hallmark 富集 + 基因集锁定
suppressPackageStartupMessages({ library(data.table); library(fgsea) })
BASE <- Sys.getenv("HAPH_BASE", "/home/user/haph_nettox")
GS <- file.path(BASE, "genesets"); RES <- file.path(BASE, "results"); RAW <- file.path(BASE, "data/raw")
LOG <- file.path(BASE, "logs/ISSUES.md")
say <- function(...) cat(sprintf("[%s] ", format(Sys.time(), "%H:%M:%S")), ..., "\n", sep = "")
issue <- function(tag, msg) cat(sprintf("- **%s** %s: %s\n", format(Sys.time(), "%Y-%m-%d %H:%M"), tag, msg),
                                 file = LOG, append = TRUE)

m <- fread(file.path(RES, "target_availability.tsv"))
say("靶点主表 ", nrow(m), " 行")

## ---- F3 绘图数据：仅保留可判定者 ----
## v2：08 的输出列由 tier 改为 hypoxia_call，且低氧主判定阈值统一为 |Z|>=1.96，
##     1.28–1.96 单列"探索性"，不再并入上调/下调
f3 <- m[hypoxia_call != "无法判定" & !is.na(logFC_pah),
        .(gene, Z_hyp, P_hyp, logFC_pah, adjP_pah, hypoxia_call, evidence, n_comp,
          best_nM, in_hallmark, module, three_way_measured)]
f3[, quadrant := fifelse(Z_hyp >= 1.96 & logFC_pah > 0, "低氧上调且疾病上调",
                 fifelse(Z_hyp >= 1.96 & logFC_pah < 0, "低氧上调且疾病下调",
                 fifelse(Z_hyp <= -1.96 & logFC_pah > 0, "低氧下调且疾病上调",
                 fifelse(Z_hyp <= -1.96 & logFC_pah < 0, "低氧下调且疾病下调", "低氧不变"))))]
say("F3 可用靶点 ", nrow(f3), "；象限分布："); print(f3[, .N, by = quadrant][order(-N)])
fwrite(f3, file.path(RES, "fig3_target_map.tsv"), sep = "\t")

## 关键标注点
KEY <- c("CA12","CA2","CA4","CA5B","CA9","PTGS1","PTGS2","PTGES","PTGDS","PDE5A",
         "MAPK14","ALOX15","HDAC6","CYP2D6","ADRA2B")
say("关键标注点：")
print(f3[gene %in% KEY][order(-abs(Z_hyp)), .(gene, Z_hyp, P_hyp, logFC_pah, adjP_pah,
                                              hypoxia_call, evidence, quadrant)])

## ---- 富集：可及靶点（低氧改变）在 Hallmark 中的超几何富集 ----
gmt <- gmtPathways(file.path(RAW, "h.all.v2023.2.Hs.symbols.gmt"))
bg  <- unique(m$gene)                                  # 背景 = 全部化合物靶点
hit <- unique(m[hypoxia_call %in% c("低氧上调", "低氧下调")]$gene)  # 命中 = 低氧可及的靶点
say("背景 ", length(bg), " 个靶点；命中 ", length(hit), " 个低氧可及靶点")
res <- rbindlist(lapply(names(gmt), function(s) {
  g <- intersect(gmt[[s]], bg)
  k <- length(intersect(hit, g))
  if (length(g) < 3 || k < 2) return(NULL)
  data.table(set = s, size_bg = length(g), hit = k,
             expected = length(hit) * length(g) / length(bg),
             P = phyper(k - 1, length(g), length(bg) - length(g), length(hit), lower.tail = FALSE))
}))
if (nrow(res)) {
  res[, FDR := p.adjust(P, "BH")]
  setorder(res, P)
  say("Hallmark 富集（命中 ≥2）：", nrow(res), " 条，FDR<0.05 ", sum(res$FDR < 0.05), " 条")
  print(head(res, 10))
  fwrite(res, file.path(RES, "enrich_targets_hallmark.tsv"), sep = "\t")
} else say("无可报告富集条目")

## ---- 疾病集在 Hallmark 中的富集（作对照，说明疾病端不是纯低氧）----
ds <- fread(file.path(GS, "pah_disease_genes.tsv"))
deg <- unique(ds[in_deg == TRUE]$symbol)
allg <- fread(file.path(RES, "pah_de_full.tsv"))$symbol
res2 <- rbindlist(lapply(names(gmt), function(s) {
  g <- intersect(gmt[[s]], allg); k <- length(intersect(deg, g))
  if (length(g) < 5 || k < 3) return(NULL)
  data.table(set = s, size_bg = length(g), hit = k,
             expected = length(deg) * length(g) / length(allg),
             P = phyper(k - 1, length(g), length(allg) - length(g), length(deg), lower.tail = FALSE))
}))
if (nrow(res2)) {
  res2[, FDR := p.adjust(P, "BH")]; setorder(res2, P)
  say("PAH DEG 的 Hallmark 富集前 8："); print(head(res2, 8))
  fwrite(res2, file.path(RES, "enrich_pah_deg_hallmark.tsv"), sep = "\t")
}

## ---- 基因集清单 ----
gl <- list.files(GS, pattern = "\\.tsv$", full.names = TRUE)
gl <- gl[!grepl("^MANIFEST", basename(gl))]   # 清单不把自身算进去，否则每次重跑都会变
info <- data.table(file = basename(gl), rows = sapply(gl, function(x) length(readLines(x)) - 1),
                   md5 = tools::md5sum(gl))
setorder(info, file)
print(info)
fwrite(info, file.path(GS, "MANIFEST.tsv"), sep = "\t")
writeLines(sprintf("%s  %s", info$md5, info$file), file.path(GS, "MANIFEST.md5"))
say("已锁定基因集清单 ", nrow(info), " 个文件")
say("完成")
